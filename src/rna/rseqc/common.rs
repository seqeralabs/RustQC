//! Shared utilities for RSeQC tool reimplementations.
//!
//! Common functions used by multiple RSeQC tools, including CIGAR-based intron
//! extraction and GTF-based junction building.

use std::collections::HashSet;

use indexmap::IndexMap;
use log::debug;
use rustc_hash::{FxHashMap, FxHashSet};

use crate::gtf::Gene;

// ===================================================================
// CIGAR intron extraction
// ===================================================================

/// Extract intron intervals from a CIGAR string.
///
/// Matches RSeQC's `fetch_intron()` behavior: only CIGAR `N` operations produce
/// intron intervals. Soft clips do NOT advance position (unlike `fetch_exon()`).
/// `=` and `X` operations are ignored (do not advance position) — matching the
/// original Python bug.
///
/// # Arguments
/// * `start_pos` - Alignment start position (0-based, from BAM record).
/// * `cigar` - CIGAR operations from the BAM record.
///
/// # Returns
/// Vector of `(intron_start, intron_end)` tuples (0-based coordinates).
pub fn fetch_introns(start_pos: u64, cigar: &[crate::rna::bam::record::Cigar]) -> Vec<(u64, u64)> {
    use crate::rna::bam::record::Cigar::*;

    let mut pos = start_pos;
    let mut introns = Vec::new();

    for op in cigar {
        match op {
            Match(len) => pos += *len as u64, // M: advance position
            Ins(_) => {}                      // I: no position change
            Del(len) => pos += *len as u64,   // D: advance position
            RefSkip(len) => {
                // N: intron!
                let intron_start = pos;
                let intron_end = pos + *len as u64;
                introns.push((intron_start, intron_end));
                pos = intron_end;
            }
            SoftClip(_) => {} // S: no position change (unlike fetch_exon)
            HardClip(_) | Pad(_) | Equal(_) | Diff(_) => {} // ignored entirely
        }
    }

    introns
}

// ===================================================================
// Reference junction data structures
// ===================================================================

/// Reference annotation: sets of known intron start and end positions per chromosome.
///
/// Used by `junction_annotation` for classifying junctions as annotated,
/// partial novel, or complete novel.
#[derive(Debug, Default)]
pub struct ReferenceJunctions {
    /// Known intron start positions per chromosome (uppercased).
    pub intron_starts: FxHashMap<String, FxHashSet<u64>>,
    /// Known intron end positions per chromosome (uppercased).
    pub intron_ends: FxHashMap<String, FxHashSet<u64>>,
}

/// Classify a junction as annotated, partial novel, or complete novel
/// based on whether its start and end positions appear in the reference.
pub fn classify_junction(
    chrom: &str,
    intron_start: u64,
    intron_end: u64,
    reference: &ReferenceJunctions,
) -> super::junction_annotation::JunctionClass {
    let start_known = reference
        .intron_starts
        .get(chrom)
        .is_some_and(|s| s.contains(&intron_start));
    let end_known = reference
        .intron_ends
        .get(chrom)
        .is_some_and(|s| s.contains(&intron_end));

    use super::junction_annotation::JunctionClass;
    match (start_known, end_known) {
        (true, true) => JunctionClass::Annotated,
        (false, false) => JunctionClass::CompleteNovel,
        _ => JunctionClass::PartialNovel,
    }
}

/// Set of known junction keys in `"CHROM:start-end"` format.
///
/// Used by `junction_saturation` for classifying junctions.
#[derive(Debug, Default)]
pub struct KnownJunctionSet {
    /// Junction keys in `"CHROM:start-end"` format (uppercased chromosome).
    pub junctions: HashSet<String>,
    /// Uppercased names of chromosomes with at least one annotated transcript.
    ///
    /// RSeQC's junction_saturation ignores reads on chromosomes that are not in
    /// its BED gene model, which has one line per transcript.
    pub chroms: HashSet<String>,
}

// ===================================================================
// GTF-based junction extraction
// ===================================================================

/// Build reference junctions from GTF gene annotations.
///
/// Extracts intron boundaries from transcript-level exon structures. For each
/// transcript, introns are the gaps between sorted exon blocks. Exon coordinates
/// are converted from GTF 1-based inclusive to 0-based half-open.
///
/// # Arguments
/// * `genes` - Parsed GTF gene annotations with transcript-level data.
///
/// # Returns
/// A `ReferenceJunctions` with intron start and end position sets per chromosome.
pub fn build_reference_junctions_from_genes(genes: &IndexMap<String, Gene>) -> ReferenceJunctions {
    let mut result = ReferenceJunctions::default();
    let mut transcript_count = 0u64;

    for gene in genes.values() {
        for tx in &gene.transcripts {
            if tx.exons.len() <= 1 {
                continue;
            }

            let chrom = tx.chrom.to_uppercase();
            let starts_set = result.intron_starts.entry(chrom.clone()).or_default();
            let ends_set = result.intron_ends.entry(chrom).or_default();

            // Exons are already sorted by start in the Transcript struct (GTF 1-based inclusive).
            // Convert to 0-based half-open: start_0based = start - 1, end_0based = end
            // Introns are gaps between consecutive exons.
            for i in 0..tx.exons.len() - 1 {
                let intron_start = tx.exons[i].1; // exon end in GTF is inclusive, so 0-based exclusive = end
                let intron_end = tx.exons[i + 1].0 - 1; // next exon start in GTF is 1-based, so 0-based = start - 1
                starts_set.insert(intron_start);
                ends_set.insert(intron_end);
            }

            transcript_count += 1;
        }
    }

    debug!(
        "Extracted reference junctions from {} multi-exon transcripts (GTF)",
        transcript_count
    );

    result
}

/// Build known junction set from GTF gene annotations.
///
/// Returns junction keys in `"CHROM:start-end"` format, matching the BED-based
/// format for compatibility with junction saturation analysis.
///
/// # Arguments
/// * `genes` - Parsed GTF gene annotations with transcript-level data.
pub fn build_known_junctions_from_genes(genes: &IndexMap<String, Gene>) -> KnownJunctionSet {
    let mut result = KnownJunctionSet::default();

    for gene in genes.values() {
        for tx in &gene.transcripts {
            if tx.exons.is_empty() {
                continue;
            }

            let chrom = tx.chrom.to_uppercase();
            result.chroms.insert(chrom.clone());

            // Same coordinate conversion as build_reference_junctions_from_genes
            for i in 0..tx.exons.len() - 1 {
                let intron_start = tx.exons[i].1;
                let intron_end = tx.exons[i + 1].0 - 1;
                let key = format!("{chrom}:{intron_start}-{intron_end}");
                result.junctions.insert(key);
            }
        }
    }

    debug!(
        "Extracted {} known splice junctions from GTF",
        result.junctions.len()
    );

    result
}

// ===================================================================
// Generated R scripts
// ===================================================================

/// Escape `s` for use inside an R string literal, in either quote style.
///
/// Only `\`, `'` and `"` are escaped, so names without them are written
/// unchanged and the scripts stay byte-identical to RSeQC's.
pub(crate) fn r_string(s: &str) -> std::borrow::Cow<'_, str> {
    if !s.contains(['\\', '\'', '"']) {
        return s.into();
    }
    let mut out = String::with_capacity(s.len() + 2);
    for c in s.chars() {
        if matches!(c, '\\' | '\'' | '"') {
            out.push('\\');
        }
        out.push(c);
    }
    out.into()
}

/// Write `name` as an R variable name.
///
/// RSeQC writes the sample name as is. A name with a quote, backslash or
/// backtick would break the script (or run code), so such a name is
/// backtick-quoted instead; any other name is written unchanged.
pub(crate) fn r_symbol(name: &str) -> std::borrow::Cow<'_, str> {
    if !name.contains(['\\', '\'', '"', '`']) {
        return name.into();
    }
    let mut out = String::with_capacity(name.len() + 4);
    out.push('`');
    for c in name.chars() {
        if matches!(c, '\\' | '`') {
            out.push('\\');
        }
        out.push(c);
    }
    out.push('`');
    out.into()
}

// ===================================================================
// Unit tests
// ===================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gtf::{Exon, Transcript};
    use std::collections::HashMap;

    #[test]
    fn test_fetch_introns_simple() {
        use crate::rna::bam::record::Cigar::*;
        // 50M500N50M — one intron at position 100+50=150 to 150+500=650
        let cigar = vec![Match(50), RefSkip(500), Match(50)];
        let introns = fetch_introns(100, &cigar);
        assert_eq!(introns.len(), 1);
        assert_eq!(introns[0], (150, 650));
    }

    #[test]
    fn test_fetch_introns_multiple() {
        use crate::rna::bam::record::Cigar::*;
        // 10M500N20M300N10M — two introns
        let cigar = vec![Match(10), RefSkip(500), Match(20), RefSkip(300), Match(10)];
        let introns = fetch_introns(100, &cigar);
        assert_eq!(introns.len(), 2);
        assert_eq!(introns[0], (110, 610));
        assert_eq!(introns[1], (630, 930));
    }

    #[test]
    fn test_fetch_introns_with_deletions() {
        use crate::rna::bam::record::Cigar::*;
        // 10M5D10M500N10M
        let cigar = vec![Match(10), Del(5), Match(10), RefSkip(500), Match(10)];
        let introns = fetch_introns(100, &cigar);
        assert_eq!(introns.len(), 1);
        assert_eq!(introns[0], (125, 625)); // 100+10+5+10=125
    }

    #[test]
    fn test_fetch_introns_no_introns() {
        use crate::rna::bam::record::Cigar::*;
        let cigar = vec![Match(100)];
        let introns = fetch_introns(100, &cigar);
        assert!(introns.is_empty());
    }

    #[test]
    fn test_fetch_introns_soft_clip_no_advance() {
        use crate::rna::bam::record::Cigar::*;
        // 5S50M500N50M — soft clip should NOT advance position
        let cigar = vec![SoftClip(5), Match(50), RefSkip(500), Match(50)];
        let introns = fetch_introns(100, &cigar);
        assert_eq!(introns.len(), 1);
        assert_eq!(introns[0], (150, 650));
    }

    /// Helper to create a Gene with transcripts for testing.
    fn make_gene_with_transcripts(
        gene_id: &str,
        chrom: &str,
        transcripts: Vec<Transcript>,
    ) -> Gene {
        let exons: Vec<Exon> = transcripts
            .iter()
            .flat_map(|tx| {
                tx.exons.iter().map(|&(start, end)| Exon {
                    chrom: chrom.to_string(),
                    start,
                    end,
                    strand: '+',
                })
            })
            .collect();

        let start = exons.iter().map(|e| e.start).min().unwrap_or(0);
        let end = exons.iter().map(|e| e.end).max().unwrap_or(0);

        Gene {
            gene_id: gene_id.to_string(),
            chrom: chrom.to_string(),
            start,
            end,
            strand: '+',
            exons,
            effective_length: 0,
            attributes: HashMap::new(),
            transcripts,
        }
    }

    #[test]
    fn test_build_reference_junctions_from_genes() {
        // Gene with one transcript: 3 exons -> 2 introns
        // GTF coords (1-based inclusive): exon1=[101,200], exon2=[301,400], exon3=[501,600]
        // 0-based half-open: exon1=[100,200), exon2=[300,400), exon3=[500,600)
        // Introns: [200, 300) and [400, 500)
        let tx = Transcript {
            transcript_id: "TX1".to_string(),
            has_transcript_id: true,

            chrom: "chr1".to_string(),
            start: 101,
            end: 600,
            strand: '+',
            exons: vec![(101, 200), (301, 400), (501, 600)],
            first_exon_start: 101,
            cds_start: None,
            cds_end: None,
        };

        let gene = make_gene_with_transcripts("G1", "chr1", vec![tx]);
        let mut genes = IndexMap::new();
        genes.insert("G1".to_string(), gene);

        let ref_junctions = build_reference_junctions_from_genes(&genes);

        let chr1_starts = ref_junctions.intron_starts.get("CHR1").unwrap();
        let chr1_ends = ref_junctions.intron_ends.get("CHR1").unwrap();

        assert_eq!(chr1_starts.len(), 2);
        assert!(chr1_starts.contains(&200)); // exon1 end (GTF inclusive) = 0-based exclusive
        assert!(chr1_starts.contains(&400)); // exon2 end

        assert_eq!(chr1_ends.len(), 2);
        assert!(chr1_ends.contains(&300)); // exon2 start (GTF 1-based) - 1 = 300
        assert!(chr1_ends.contains(&500)); // exon3 start - 1
    }

    #[test]
    fn test_build_known_junctions_from_genes() {
        let tx = Transcript {
            transcript_id: "TX1".to_string(),
            has_transcript_id: true,

            chrom: "chr1".to_string(),
            start: 101,
            end: 600,
            strand: '+',
            exons: vec![(101, 200), (301, 400), (501, 600)],
            first_exon_start: 101,
            cds_start: None,
            cds_end: None,
        };

        let gene = make_gene_with_transcripts("G1", "chr1", vec![tx]);
        let mut genes = IndexMap::new();
        genes.insert("G1".to_string(), gene);

        let known = build_known_junctions_from_genes(&genes);

        assert_eq!(known.junctions.len(), 2);
        assert!(known.junctions.contains("CHR1:200-300"));
        assert!(known.junctions.contains("CHR1:400-500"));
    }

    #[test]
    fn test_build_junctions_skips_single_exon() {
        let tx = Transcript {
            transcript_id: "TX1".to_string(),
            has_transcript_id: true,

            chrom: "chr1".to_string(),
            start: 101,
            end: 200,
            strand: '+',
            exons: vec![(101, 200)],
            first_exon_start: 101,
            cds_start: None,
            cds_end: None,
        };

        let gene = make_gene_with_transcripts("G1", "chr1", vec![tx]);
        let mut genes = IndexMap::new();
        genes.insert("G1".to_string(), gene);

        let ref_junctions = build_reference_junctions_from_genes(&genes);
        assert!(ref_junctions.intron_starts.is_empty());

        let known = build_known_junctions_from_genes(&genes);
        assert!(known.junctions.is_empty());
        // The chromosome still counts as annotated (RSeQC's BED has the transcript).
        assert!(known.chroms.contains("CHR1"));
    }

    #[test]
    fn test_build_junctions_multiple_transcripts() {
        // Two transcripts with different splicing patterns
        let tx1 = Transcript {
            transcript_id: "TX1".to_string(),
            has_transcript_id: true,

            chrom: "chr1".to_string(),
            start: 101,
            end: 600,
            strand: '+',
            exons: vec![(101, 200), (301, 600)],
            first_exon_start: 101,
            cds_start: None,
            cds_end: None,
        };

        let tx2 = Transcript {
            transcript_id: "TX2".to_string(),
            has_transcript_id: true,

            chrom: "chr1".to_string(),
            start: 101,
            end: 600,
            strand: '+',
            exons: vec![(101, 250), (401, 600)],
            first_exon_start: 101,
            cds_start: None,
            cds_end: None,
        };

        let gene = make_gene_with_transcripts("G1", "chr1", vec![tx1, tx2]);
        let mut genes = IndexMap::new();
        genes.insert("G1".to_string(), gene);

        let ref_junctions = build_reference_junctions_from_genes(&genes);
        let chr1_starts = ref_junctions.intron_starts.get("CHR1").unwrap();

        // TX1 intron: start=200, TX2 intron: start=250
        assert!(chr1_starts.contains(&200));
        assert!(chr1_starts.contains(&250));
    }

    #[test]
    fn test_r_string_and_symbol_escape_only_quotes_and_backslashes() {
        use std::borrow::Cow;
        // Typical names and paths come back unchanged (and unallocated), so
        // the generated scripts stay byte-identical.
        for name in [
            "sample",
            "WT_REP1",
            "SRR123-1.sorted.markdup",
            "/data/out dir/rseqc/inner_distance/sample-1",
        ] {
            assert!(matches!(r_string(name), Cow::Borrowed(n) if n == name));
            assert!(matches!(r_symbol(name), Cow::Borrowed(n) if n == name));
        }
        assert_eq!(r_string(r#"O'Brien"\x"#), r#"O\'Brien\"\\x"#);
        assert_eq!(r_string("x');system('id');('"), r"x\');system(\'id\');(\'");
        assert_eq!(r_symbol("O'Brien"), "`O'Brien`");
        assert_eq!(r_symbol(r"a`b\c"), r"`a\`b\\c`");
    }
}
