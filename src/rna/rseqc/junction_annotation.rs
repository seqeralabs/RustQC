//! Splice junction annotation and classification.
//!
//! Reimplementation of RSeQC's `junction_annotation.py`: extracts splice junctions
//! from BAM files (CIGAR N-operations) and classifies them as known (annotated),
//! partial novel, or complete novel by comparing against a reference gene model
//! derived from GTF annotation.

use std::io::Write;
use std::path::Path;

use anyhow::{Context, Result};
use indexmap::IndexMap;

// ===================================================================
// Data types
// ===================================================================

/// Classification of a splice junction.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum JunctionClass {
    /// Both splice sites match known annotation positions.
    Annotated,
    /// Exactly one splice site matches a known position.
    PartialNovel,
    /// Neither splice site matches any known position.
    CompleteNovel,
}

impl JunctionClass {
    /// Label string matching RSeQC output.
    pub fn label(self) -> &'static str {
        match self {
            JunctionClass::Annotated => "annotated",
            JunctionClass::PartialNovel => "partial_novel",
            JunctionClass::CompleteNovel => "complete_novel",
        }
    }

    /// RGB color for BED12 output.
    pub fn color(self) -> &'static str {
        match self {
            JunctionClass::Annotated => "205,0,0",
            JunctionClass::PartialNovel => "0,205,0",
            JunctionClass::CompleteNovel => "0,0,205",
        }
    }
}

/// A unique splice junction identified by chromosome and intron coordinates.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Junction {
    /// Chromosome name (uppercased internally).
    pub chrom: String,
    /// 0-based intron start (first intronic base).
    pub intron_start: u64,
    /// 0-based intron end (exclusive — first base after intron).
    pub intron_end: u64,
}

/// Aggregated results from junction annotation.
#[derive(Debug)]
pub struct JunctionResults {
    /// Per-junction read counts and classification, in BAM encounter order.
    ///
    /// Uses `IndexMap` to preserve insertion order, matching the output of
    /// upstream RSeQC's Python `defaultdict` (which preserves insertion order
    /// in Python 3.7+).
    pub junctions: IndexMap<Junction, (u64, JunctionClass)>,
    /// Total splicing events (per-read N-operations, includes short introns).
    pub total_events: u64,
    /// Events classified as known.
    pub known_events: u64,
    /// Events classified as partial novel.
    pub partial_novel_events: u64,
    /// Events classified as complete novel.
    pub complete_novel_events: u64,
    /// Events filtered by min_intron threshold.
    pub filtered_events: u64,
}

/// Counts of unique junctions by classification.
#[derive(Debug)]
pub struct JunctionCounts {
    /// Number of distinct known (annotated) junctions.
    pub known: u64,
    /// Number of distinct partial-novel junctions.
    pub partial_novel: u64,
    /// Number of distinct complete-novel junctions.
    pub novel: u64,
    /// Total distinct junctions (known + partial_novel + novel).
    pub total: u64,
}

impl JunctionResults {
    /// Count distinct junctions by classification.
    pub fn junction_counts(&self) -> JunctionCounts {
        let mut known: u64 = 0;
        let mut partial_novel: u64 = 0;
        let mut novel: u64 = 0;
        for (_, class) in self.junctions.values() {
            match class {
                JunctionClass::Annotated => known += 1,
                JunctionClass::PartialNovel => partial_novel += 1,
                JunctionClass::CompleteNovel => novel += 1,
            }
        }
        JunctionCounts {
            known,
            partial_novel,
            novel,
            total: known + partial_novel + novel,
        }
    }
}

// ===================================================================
// Output formatting
// ===================================================================

/// Convert an uppercased chromosome name back to lowercase for output.
///
/// Matches RSeQC's `chrom.replace("CHR","chr")` behavior.
fn format_chrom(chrom: &str) -> String {
    chrom.replace("CHR", "chr")
}

/// Write the junction annotation XLS (TSV) file.
///
/// Format matches RSeQC's `.junction.xls` output.
pub fn write_junction_xls(results: &JunctionResults, path: &Path) -> Result<()> {
    let f = crate::fs::File::create(path)
        .with_context(|| format!("Failed to create file: {}", path.display()))?;
    let mut f = std::io::BufWriter::new(f);

    writeln!(
        f,
        "chrom\tintron_st(0-based)\tintron_end(1-based)\tread_count\tannotation"
    )?;

    // Output junctions in BAM encounter order (IndexMap preserves insertion order,
    // matching upstream RSeQC's Python defaultdict behaviour).
    for (junction, (count, class)) in &results.junctions {
        // RSeQC output has a tab then space before the annotation label
        writeln!(
            f,
            "{}\t{}\t{}\t{}\t {}",
            format_chrom(&junction.chrom),
            junction.intron_start,
            junction.intron_end,
            count,
            class.label()
        )?;
    }

    f.flush()?;
    Ok(())
}

/// Write the junction BED12 file.
///
/// Each junction is represented with 1bp exon blocks flanking the intron,
/// matching the reference output format.
pub fn write_junction_bed(results: &JunctionResults, path: &Path) -> Result<()> {
    let f = crate::fs::File::create(path)
        .with_context(|| format!("Failed to create file: {}", path.display()))?;
    let mut f = std::io::BufWriter::new(f);

    // Output junctions in BAM encounter order (IndexMap preserves insertion order)
    for (junction, (count, class)) in &results.junctions {
        let chrom = format_chrom(&junction.chrom);
        // BED coordinates: 1bp block before intron and 1bp block after
        let bed_start = junction.intron_start.saturating_sub(1); // 1bp before intron
        let bed_end = junction.intron_end + 1; // 1bp after intron
        let span = bed_end - bed_start;

        writeln!(
            f,
            "{}\t{}\t{}\t{}\t{}\t.\t{}\t{}\t{}\t2\t1,1\t0,{}",
            chrom,
            bed_start,
            bed_end,
            class.label(),
            count,
            bed_start,
            bed_end,
            class.color(),
            span - 1
        )?;
    }

    f.flush()?;
    Ok(())
}

/// Write the UCSC Interact format BED file.
///
/// Produces a file matching RSeQC's `.junction.Interact.bed` output: a UCSC
/// Interact track with 1bp source/target blocks flanking each splice junction.
pub fn write_junction_interact_bed(
    results: &JunctionResults,
    bam_file: &str,
    path: &Path,
) -> Result<()> {
    let f = crate::fs::File::create(path)
        .with_context(|| format!("Failed to create file: {}", path.display()))?;
    let mut f = std::io::BufWriter::new(f);

    // Track header
    writeln!(
        f,
        "track type=interact name=\"Splice junctions\" \
         description=\"Splice junctions detected from {}\" \
         maxHeightPixels=200:200:50 visibility=full",
        bam_file
    )?;

    // Output junctions in the same order as the other output files
    for (junction, (count, class)) in &results.junctions {
        let chrom = format_chrom(&junction.chrom);
        // Coordinates match the BED12 output: 1bp before intron, 1bp after
        let chrom_start = junction.intron_start.saturating_sub(1);
        let chrom_end = junction.intron_end + 1;

        let name = format!("{}:{}-{}_{}", chrom, chrom_start, chrom_end, class.label());

        // Source block: 1bp at the start of the junction
        let source_start = chrom_start;
        let source_end = chrom_start + 1;
        let source_name = format!("{}:{}-{}", chrom, source_start, source_end);

        // Target block: 1bp at the end of the junction
        let target_start = chrom_end - 1;
        let target_end = chrom_end;
        let target_name = format!("{}:{}-{}", chrom, target_start, target_end);

        let color = class.color();
        writeln!(
            f,
            "{chrom}\t{chrom_start}\t{chrom_end}\t{name}\t{count}\t{count}.0\t\
             RNAseq_junction\t{color}\t\
             {chrom}\t{source_start}\t{source_end}\t{source_name}\t.\t\
             {chrom}\t{target_start}\t{target_end}\t{target_name}\t.",
        )?;
    }

    f.flush()?;
    Ok(())
}

/// Write the R script for junction pie charts.
///
/// Generates two pie charts: splice events and splice junctions.
pub fn write_junction_plot_r(results: &JunctionResults, prefix: &str, path: &Path) -> Result<()> {
    let f = crate::fs::File::create(path)
        .with_context(|| format!("Failed to create file: {}", path.display()))?;
    let mut f = std::io::BufWriter::new(f);

    // Event-level percentages — denominator includes filtered events to match RSeQC
    let (e_known_pct, e_partial_pct, e_novel_pct) = if results.total_events > 0 {
        (
            results.known_events as f64 * 100.0 / results.total_events as f64,
            results.partial_novel_events as f64 * 100.0 / results.total_events as f64,
            results.complete_novel_events as f64 * 100.0 / results.total_events as f64,
        )
    } else {
        (0.0, 0.0, 0.0)
    };

    // Junction-level counts
    let jc = results.junction_counts();
    let (j_known_pct, j_partial_pct, j_novel_pct) = if jc.total > 0 {
        (
            jc.known as f64 * 100.0 / jc.total as f64,
            jc.partial_novel as f64 * 100.0 / jc.total as f64,
            jc.novel as f64 * 100.0 / jc.total as f64,
        )
    } else {
        (0.0, 0.0, 0.0)
    };

    // Events pie chart
    let r_prefix = super::common::r_string(prefix);
    writeln!(f, "pdf(\"{}.splice_events.pdf\")", r_prefix)?;
    writeln!(
        f,
        "events=c({},{},{})",
        e_partial_pct, e_novel_pct, e_known_pct
    )?;
    writeln!(
        f,
        "pie(events,col=c(2,3,4),init.angle=30,angle=c(60,120,150),density=c(70,70,70),main=\"splicing events\",labels=c(\"partial_novel {}%\",\"complete_novel {}%\",\"known {}%\"))",
        e_partial_pct.round() as u64,
        e_novel_pct.round() as u64,
        e_known_pct.round() as u64
    )?;
    writeln!(f, "dev.off()")?;

    // Junctions pie chart
    writeln!(f, "pdf(\"{}.splice_junction.pdf\")", r_prefix)?;
    writeln!(
        f,
        "junction=c({},{},{})",
        j_partial_pct, j_novel_pct, j_known_pct
    )?;
    writeln!(
        f,
        "pie(junction,col=c(2,3,4),init.angle=30,angle=c(60,120,150),density=c(70,70,70),main=\"splicing junctions\",labels=c(\"partial_novel {}%\",\"complete_novel {}%\",\"known {}%\"))",
        j_partial_pct.round() as u64,
        j_novel_pct.round() as u64,
        j_known_pct.round() as u64
    )?;
    writeln!(f, "dev.off()")?;

    f.flush()?;
    Ok(())
}

/// Write the summary statistics to a file.
///
/// Format matches RSeQC's `junction_annotation.log` output, including the
/// header lines ("Reading reference gene model …", "Load BAM file …") and
/// footer lines ("Create BED file …", "Create Interact file …").
pub fn write_summary(results: &JunctionResults, path: &Path, gtf_path: &str) -> Result<()> {
    let f = crate::fs::File::create(path)
        .with_context(|| format!("Failed to create file: {}", path.display()))?;
    let mut f = std::io::BufWriter::new(f);

    // Header lines matching RSeQC's junction_annotation.py log output
    let gtf_filename = Path::new(gtf_path)
        .file_name()
        .unwrap_or_default()
        .to_string_lossy();
    writeln!(
        f,
        "Reading reference gene model:  {}  ...  Done",
        gtf_filename
    )?;
    writeln!(f, "Load BAM file ...  Done")?;

    // Blank line before the stats block
    writeln!(f)?;

    write_summary_to(results, &mut f)?;

    // Footer lines matching RSeQC's junction_annotation.py log output
    writeln!(f, "Create BED file ...")?;
    writeln!(f, "Create Interact file ...")?;

    f.flush()?;
    Ok(())
}

/// Print the summary to stderr (matching RSeQC behavior).
pub fn print_summary(results: &JunctionResults) {
    let mut stderr = std::io::stderr();
    // Ignore write errors to stderr
    let _ = write_summary_to(results, &mut stderr);
}

/// Write the junction annotation summary to any writer.
fn write_summary_to<W: std::io::Write>(results: &JunctionResults, f: &mut W) -> Result<()> {
    let jc = results.junction_counts();

    writeln!(
        f,
        "==================================================================="
    )?;
    writeln!(f, "Total splicing  Events:\t{}", results.total_events)?;
    writeln!(f, "Known Splicing Events:\t{}", results.known_events)?;
    writeln!(
        f,
        "Partial Novel Splicing Events:\t{}",
        results.partial_novel_events
    )?;
    writeln!(
        f,
        "Novel Splicing Events:\t{}",
        results.complete_novel_events
    )?;
    writeln!(f, "Filtered Splicing Events:\t{}", results.filtered_events)?;
    writeln!(f)?;
    writeln!(f, "Total splicing  Junctions:\t{}", jc.total)?;
    writeln!(f, "Known Splicing Junctions:\t{}", jc.known)?;
    writeln!(f, "Partial Novel Splicing Junctions:\t{}", jc.partial_novel)?;
    writeln!(f, "Novel Splicing Junctions:\t{}", jc.novel)?;
    writeln!(f)?;
    writeln!(
        f,
        "==================================================================="
    )?;

    Ok(())
}

// ===================================================================
// Unit tests
// ===================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rna::rseqc::common::ReferenceJunctions;
    use rustc_hash::{FxHashMap, FxHashSet};

    use crate::rna::rseqc::common::classify_junction;

    #[test]
    fn test_classify_junction_annotated() {
        let mut starts = FxHashMap::default();
        let mut ends = FxHashMap::default();
        starts.insert("CHR1".to_string(), FxHashSet::from_iter([100, 500]));
        ends.insert("CHR1".to_string(), FxHashSet::from_iter([400, 900]));
        let reference = ReferenceJunctions {
            intron_starts: starts,
            intron_ends: ends,
        };

        assert_eq!(
            classify_junction("CHR1", 100, 400, &reference),
            JunctionClass::Annotated
        );
    }

    #[test]
    fn test_classify_junction_partial_novel() {
        let mut starts = FxHashMap::default();
        let mut ends = FxHashMap::default();
        starts.insert("CHR1".to_string(), FxHashSet::from_iter([100]));
        ends.insert("CHR1".to_string(), FxHashSet::from_iter([400]));
        let reference = ReferenceJunctions {
            intron_starts: starts,
            intron_ends: ends,
        };

        // Start known, end unknown
        assert_eq!(
            classify_junction("CHR1", 100, 999, &reference),
            JunctionClass::PartialNovel
        );
        // Start unknown, end known
        assert_eq!(
            classify_junction("CHR1", 999, 400, &reference),
            JunctionClass::PartialNovel
        );
    }

    #[test]
    fn test_classify_junction_complete_novel() {
        let mut starts = FxHashMap::default();
        let mut ends = FxHashMap::default();
        starts.insert("CHR1".to_string(), FxHashSet::from_iter([100]));
        ends.insert("CHR1".to_string(), FxHashSet::from_iter([400]));
        let reference = ReferenceJunctions {
            intron_starts: starts,
            intron_ends: ends,
        };

        assert_eq!(
            classify_junction("CHR1", 999, 888, &reference),
            JunctionClass::CompleteNovel
        );
    }

    #[test]
    fn test_classify_junction_unknown_chrom() {
        let reference = ReferenceJunctions {
            intron_starts: FxHashMap::default(),
            intron_ends: FxHashMap::default(),
        };

        assert_eq!(
            classify_junction("CHRX", 100, 400, &reference),
            JunctionClass::CompleteNovel
        );
    }

    #[test]
    fn test_junction_class_labels() {
        assert_eq!(JunctionClass::Annotated.label(), "annotated");
        assert_eq!(JunctionClass::PartialNovel.label(), "partial_novel");
        assert_eq!(JunctionClass::CompleteNovel.label(), "complete_novel");
    }

    #[test]
    fn test_junction_class_colors() {
        assert_eq!(JunctionClass::Annotated.color(), "205,0,0");
        assert_eq!(JunctionClass::PartialNovel.color(), "0,205,0");
        assert_eq!(JunctionClass::CompleteNovel.color(), "0,0,205");
    }

    #[test]
    fn test_format_chrom() {
        assert_eq!(format_chrom("CHR1"), "chr1");
        assert_eq!(format_chrom("CHRX"), "chrX");
        assert_eq!(format_chrom("6"), "6"); // numeric chroms unchanged
    }
}
