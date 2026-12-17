//! Infer library strandedness from RNA-Seq alignments.
//!
//! Reimplementation of RSeQC's `infer_experiment.py`. Samples reads that overlap
//! gene models (from GTF annotation) and determines the fraction consistent with
//! each strand protocol.

use crate::gtf::Gene;
use crate::Strandedness;
use anyhow::{Context, Result};
use indexmap::IndexMap;
use log::debug;
use rustc_hash::FxHashMap;
use std::io::Write;
use std::path::Path;

// ============================================================================
// Gene model
// ============================================================================

/// A genomic interval with strand information, derived from GTF annotation.
#[derive(Debug, Clone)]
struct TranscriptInterval {
    /// 0-based start position (BED start)
    start: u64,
    /// 0-based exclusive end position (BED end)
    end: u64,
    /// Strand: `b'+'` or `b'-'`
    strand: u8,
    /// Largest `end` of this and every earlier interval in the sorted list.
    /// Lets `find_strands` stop scanning back once nothing earlier can overlap.
    max_end: u64,
}

impl TranscriptInterval {
    fn new(start: u64, end: u64, strand: u8) -> Self {
        Self {
            start,
            end,
            strand,
            max_end: 0,
        }
    }
}

/// Sort one chromosome's intervals by start and fill in `max_end`.
/// The sort is stable, so intervals with equal starts keep their GTF order.
fn index_intervals(intervals: &mut [TranscriptInterval]) {
    intervals.sort_by_key(|iv| iv.start);
    let mut max_end = 0;
    for iv in intervals.iter_mut() {
        max_end = max_end.max(iv.end);
        iv.max_end = max_end;
    }
}

/// Per-chromosome collection of transcript intervals, sorted by start position.
#[derive(Debug, Default)]
pub struct GeneModel {
    /// Map from chromosome name to sorted list of transcript intervals.
    intervals: FxHashMap<String, Vec<TranscriptInterval>>,
}

impl GeneModel {
    /// Build a gene model from parsed GTF gene annotations.
    ///
    /// Creates one interval per **transcript** (not per gene) to match
    /// upstream RSeQC's BED12-based model. Using gene-level spans would
    /// include introns and inter-transcript gaps, causing reads in
    /// non-transcript regions to dilute the strand signal.
    ///
    /// GTF coordinates are 1-based inclusive; BED coordinates are 0-based
    /// half-open. Conversion: BED start = GTF start - 1, BED end = GTF end
    /// (since GTF end is inclusive and BED end is exclusive, the numeric value
    /// is the same).
    pub fn from_genes(genes: &IndexMap<String, Gene>) -> Self {
        let mut model = GeneModel::default();
        let mut count: u64 = 0;

        for gene in genes.values() {
            // Use transcript-level intervals to match RSeQC's BED12 approach
            if gene.transcripts.is_empty() {
                // Fallback: use gene span if no transcripts were parsed
                let strand = match gene.strand {
                    '+' => b'+',
                    '-' => b'-',
                    _ => continue,
                };
                let start = gene.start.saturating_sub(1);
                let end = gene.end;
                model
                    .intervals
                    .entry(gene.chrom.clone())
                    .or_default()
                    .push(TranscriptInterval::new(start, end, strand));
                count += 1;
            } else {
                for tx in &gene.transcripts {
                    let strand = match tx.strand {
                        '+' => b'+',
                        '-' => b'-',
                        _ => continue,
                    };
                    // Convert 1-based inclusive GTF to 0-based half-open BED
                    let start = tx.start.saturating_sub(1);
                    let end = tx.end;
                    model
                        .intervals
                        .entry(tx.chrom.clone())
                        .or_default()
                        .push(TranscriptInterval::new(start, end, strand));
                    count += 1;
                }
            }
        }

        for intervals in model.intervals.values_mut() {
            index_intervals(intervals);
        }

        debug!("Loaded {} transcript intervals from GTF annotation", count);
        model
    }

    /// Find all strands of transcripts overlapping the query interval [qstart, qend).
    ///
    /// Returns each strand found among overlapping transcripts once, in the
    /// order of the first (lowest-start) transcript with that strand.
    pub fn find_strands(&self, chrom: &str, qstart: u64, qend: u64) -> Vec<u8> {
        let Some(intervals) = self.intervals.get(chrom) else {
            return Vec::new();
        };
        // An interval overlaps if start < qend && end > qstart. Intervals from
        // idx on start too late. Scan back from idx and stop once `max_end`
        // shows that no earlier interval reaches past qstart, instead of
        // checking every earlier interval on the chromosome.
        let idx = intervals.partition_point(|iv| iv.start < qend);
        let mut first_plus = None;
        let mut first_minus = None;
        for (i, iv) in intervals[..idx].iter().enumerate().rev() {
            if iv.max_end <= qstart {
                break;
            }
            if iv.end > qstart {
                if iv.strand == b'+' {
                    first_plus = Some(i);
                } else {
                    first_minus = Some(i);
                }
            }
        }
        match (first_plus, first_minus) {
            (Some(p), Some(m)) if p < m => vec![b'+', b'-'],
            (Some(_), Some(_)) => vec![b'-', b'+'],
            (Some(_), None) => vec![b'+'],
            (None, Some(_)) => vec![b'-'],
            (None, None) => Vec::new(),
        }
    }
}

// ============================================================================
// Strandedness inference
// ============================================================================

/// Result of strandedness inference.
#[derive(Debug)]
pub struct InferExperimentResult {
    /// Number of usable reads sampled.
    pub total_sampled: u64,
    /// Library type: "PairEnd", "SingleEnd", or "Mixture".
    pub library_type: String,
    /// Fraction of reads that failed to determine strandedness.
    pub frac_failed: f64,
    /// Fraction explained by protocol 1 (PE: 1++,1--,2+-,2-+; SE: ++,--)
    pub frac_protocol1: f64,
    /// Fraction explained by protocol 2 (PE: 1+-,1-+,2++,2--; SE: +-,-+)
    pub frac_protocol2: f64,
}

// ============================================================================
// Output
// ============================================================================

/// Write infer_experiment results to a file in RSeQC-compatible format.
///
/// # Arguments
///
/// * `result` - The inference result.
/// * `output_path` - Path to write the output file.
pub fn write_infer_experiment<P: AsRef<Path>>(
    result: &InferExperimentResult,
    output_path: P,
) -> Result<()> {
    let output_path = output_path.as_ref();
    let writer = crate::fs::File::create(output_path)
        .with_context(|| format!("Failed to create output file: {}", output_path.display()))?;
    let mut writer = std::io::BufWriter::new(writer);

    match result.library_type.as_str() {
        "PairEnd" => {
            writeln!(writer)?;
            writeln!(writer)?;
            writeln!(writer, "This is PairEnd Data")?;
            writeln!(
                writer,
                "Fraction of reads failed to determine: {:.4}",
                result.frac_failed
            )?;
            writeln!(
                writer,
                "Fraction of reads explained by \"1++,1--,2+-,2-+\": {:.4}",
                result.frac_protocol1
            )?;
            writeln!(
                writer,
                "Fraction of reads explained by \"1+-,1-+,2++,2--\": {:.4}",
                result.frac_protocol2
            )?;
        }
        "SingleEnd" => {
            writeln!(writer)?;
            writeln!(writer)?;
            writeln!(writer, "This is SingleEnd Data")?;
            writeln!(
                writer,
                "Fraction of reads failed to determine: {:.4}",
                result.frac_failed
            )?;
            writeln!(
                writer,
                "Fraction of reads explained by \"++,--\": {:.4}",
                result.frac_protocol1
            )?;
            writeln!(
                writer,
                "Fraction of reads explained by \"+-,-+\": {:.4}",
                result.frac_protocol2
            )?;
        }
        _ => {
            writeln!(writer, "Unknown Data type")?;
        }
    }

    writer.flush()?;
    Ok(())
}

// ============================================================================
// Strandedness mismatch check
// ============================================================================

/// Threshold above which a strand fraction is considered dominant.
const STRAND_DOMINANT_THRESHOLD: f64 = 0.75;

/// Threshold below which both fractions indicate unstranded data.
///
/// If both `frac_protocol1` and `frac_protocol2` are between
/// `1.0 - STRAND_DOMINANT_THRESHOLD` and `STRAND_DOMINANT_THRESHOLD`,
/// the library is considered unstranded.
const STRAND_UNSTRANDED_UPPER: f64 = 0.75;

/// Strandedness inferred from `infer_experiment` fractions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InferredStrandedness {
    /// Protocol 1 dominant (PE: 1++,1--,2+-,2-+ / SE: ++,--) — forward stranded.
    Forward,
    /// Protocol 2 dominant (PE: 1+-,1-+,2++,2-- / SE: +-,-+) — reverse stranded.
    Reverse,
    /// Neither protocol dominant — unstranded.
    Unstranded,
    /// Not enough data to determine strandedness.
    Undetermined,
}

impl std::fmt::Display for InferredStrandedness {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            InferredStrandedness::Forward => write!(f, "forward"),
            InferredStrandedness::Reverse => write!(f, "reverse"),
            InferredStrandedness::Unstranded => write!(f, "unstranded"),
            InferredStrandedness::Undetermined => write!(f, "undetermined"),
        }
    }
}

/// Infer the dominant strandedness from `infer_experiment` fractions.
///
/// # Returns
///
/// The inferred strandedness based on protocol fraction thresholds.
pub fn infer_strandedness(result: &InferExperimentResult) -> InferredStrandedness {
    if result.total_sampled == 0 {
        return InferredStrandedness::Undetermined;
    }
    if result.frac_protocol1 > STRAND_DOMINANT_THRESHOLD {
        InferredStrandedness::Forward
    } else if result.frac_protocol2 > STRAND_DOMINANT_THRESHOLD {
        InferredStrandedness::Reverse
    } else if result.frac_protocol1 < STRAND_UNSTRANDED_UPPER
        && result.frac_protocol2 < STRAND_UNSTRANDED_UPPER
    {
        InferredStrandedness::Unstranded
    } else {
        InferredStrandedness::Undetermined
    }
}

/// Check whether the user-specified strandedness matches the inferred strandedness.
///
/// Returns `Some((inferred, suggestion))` when a mismatch is detected, where
/// `inferred` is the strandedness determined from `infer_experiment` fractions and
/// `suggestion` is the `--stranded` value the user should consider. Returns `None`
/// if the strandedness matches or if inference is undetermined.
pub fn check_strandedness_mismatch(
    result: &InferExperimentResult,
    specified: Strandedness,
) -> Option<(InferredStrandedness, Strandedness)> {
    let inferred = infer_strandedness(result);

    if inferred == InferredStrandedness::Undetermined {
        return None;
    }

    if matches!(
        (specified, inferred),
        (Strandedness::Forward, InferredStrandedness::Forward)
            | (Strandedness::Reverse, InferredStrandedness::Reverse)
            | (Strandedness::Unstranded, InferredStrandedness::Unstranded)
    ) {
        return None;
    }

    // Map inferred strandedness to the suggested CLI value
    let suggestion = match inferred {
        InferredStrandedness::Forward => Strandedness::Forward,
        InferredStrandedness::Reverse => Strandedness::Reverse,
        InferredStrandedness::Unstranded => Strandedness::Unstranded,
        InferredStrandedness::Undetermined => unreachable!(),
    };

    Some((inferred, suggestion))
}

// ============================================================================
// Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gtf::{Exon, Gene};
    use indexmap::IndexMap;

    #[test]
    fn test_write_unknown_reports_match_native_bytes() {
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let root = std::env::temp_dir().join(format!(
            "rustqc-infer-unknown-{}-{nonce}",
            std::process::id()
        ));
        std::fs::create_dir(&root).unwrap();
        for (library_type, total_sampled) in [("Undetermined", 0), ("Mixture", 2)] {
            let result = InferExperimentResult {
                total_sampled,
                library_type: library_type.to_owned(),
                frac_failed: 0.0,
                frac_protocol1: 0.5,
                frac_protocol2: 0.5,
            };
            let path = root.join(format!("{library_type}.txt"));
            write_infer_experiment(&result, &path).unwrap();
            assert_eq!(
                std::fs::read(path).unwrap(),
                b"Unknown Data type\n".to_vec()
            );
        }
        std::fs::remove_dir_all(root).unwrap();
    }

    /// Helper to create a simple Gene for testing.
    fn make_gene(gene_id: &str, chrom: &str, start: u64, end: u64, strand: char) -> Gene {
        Gene {
            gene_id: gene_id.to_string(),
            chrom: chrom.to_string(),
            start,
            end,
            strand,
            exons: vec![Exon {
                chrom: chrom.to_string(),
                start,
                end,
                strand,
            }],
            effective_length: end - start + 1,
            attributes: std::collections::HashMap::new(),
            transcripts: Vec::new(),
        }
    }

    #[test]
    fn test_from_genes_basic() {
        let mut genes = IndexMap::new();
        genes.insert(
            "GENE1".to_string(),
            make_gene("GENE1", "chr1", 100, 500, '+'),
        );
        genes.insert(
            "GENE2".to_string(),
            make_gene("GENE2", "chr1", 1000, 2000, '-'),
        );

        let model = GeneModel::from_genes(&genes);

        // Should have chr1 with 2 intervals
        assert_eq!(model.intervals.len(), 1);
        let chr1 = model.intervals.get("chr1").unwrap();
        assert_eq!(chr1.len(), 2);

        // First interval: GTF 100-500 -> BED 99-500
        assert_eq!(chr1[0].start, 99);
        assert_eq!(chr1[0].end, 500);
        assert_eq!(chr1[0].strand, b'+');

        // Second interval: GTF 1000-2000 -> BED 999-2000
        assert_eq!(chr1[1].start, 999);
        assert_eq!(chr1[1].end, 2000);
        assert_eq!(chr1[1].strand, b'-');
    }

    #[test]
    fn test_from_genes_skips_unknown_strand() {
        let mut genes = IndexMap::new();
        genes.insert(
            "GENE1".to_string(),
            make_gene("GENE1", "chr1", 100, 500, '.'),
        );
        genes.insert(
            "GENE2".to_string(),
            make_gene("GENE2", "chr1", 600, 800, '+'),
        );

        let model = GeneModel::from_genes(&genes);
        let chr1 = model.intervals.get("chr1").unwrap();
        assert_eq!(chr1.len(), 1); // Only GENE2, GENE1 skipped
        assert_eq!(chr1[0].strand, b'+');
    }

    #[test]
    fn test_from_genes_find_strands() {
        let mut genes = IndexMap::new();
        genes.insert(
            "GENE1".to_string(),
            make_gene("GENE1", "chr1", 100, 500, '+'),
        );
        genes.insert(
            "GENE2".to_string(),
            make_gene("GENE2", "chr1", 300, 800, '-'),
        );

        let model = GeneModel::from_genes(&genes);

        // Query overlapping both genes (BED coords: 350-400)
        let strands = model.find_strands("chr1", 350, 400);
        assert_eq!(strands.len(), 2);
        assert!(strands.contains(&b'+'));
        assert!(strands.contains(&b'-'));

        // Query overlapping only GENE2 (BED coords: 550-600)
        let strands = model.find_strands("chr1", 550, 600);
        assert_eq!(strands, vec![b'-']);
    }

    #[test]
    fn test_find_strands_no_overlap() {
        let model = GeneModel::default();
        let strands = model.find_strands("chr1", 100, 200);
        assert!(strands.is_empty());
    }

    #[test]
    fn test_find_strands_single_overlap() {
        let mut model = GeneModel::default();
        let mut ivs = vec![TranscriptInterval::new(100, 500, b'+')];
        index_intervals(&mut ivs);
        model.intervals.insert("chr1".to_string(), ivs);
        let strands = model.find_strands("chr1", 200, 300);
        assert_eq!(strands, vec![b'+']);
    }

    #[test]
    fn test_find_strands_both_strands() {
        let mut model = GeneModel::default();
        let mut ivs = vec![
            TranscriptInterval::new(100, 500, b'+'),
            TranscriptInterval::new(200, 600, b'-'),
        ];
        index_intervals(&mut ivs);
        model.intervals.insert("chr1".to_string(), ivs);
        let strands = model.find_strands("chr1", 250, 350);
        assert_eq!(strands.len(), 2);
        assert!(strands.contains(&b'+'));
        assert!(strands.contains(&b'-'));
    }

    /// The early-stopping scan must give the same strands, in the same order,
    /// as checking every interval that starts before the query end.
    #[test]
    fn test_find_strands_matches_full_scan() {
        // Small LCG so the test is deterministic without a dev-dependency.
        let mut seed: u64 = 0x2545_f491_4f6c_dd1d;
        let mut next = |n: u64| {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (seed >> 33) % n
        };
        let mut ivs = Vec::new();
        for _ in 0..2000 {
            let start = next(1_000_000);
            // Mostly short transcripts, some very long ones spanning many others.
            let len = if next(50) == 0 {
                50_000 + next(300_000)
            } else {
                1 + next(5_000)
            };
            let strand = if next(2) == 0 { b'+' } else { b'-' };
            ivs.push(TranscriptInterval::new(start, start + len, strand));
        }
        index_intervals(&mut ivs);
        let mut model = GeneModel::default();
        model.intervals.insert("chr1".to_string(), ivs.clone());

        for _ in 0..20_000 {
            let qstart = next(1_400_000);
            let qend = qstart + 1 + next(300);
            let mut expected = Vec::new();
            for iv in ivs.iter().take_while(|iv| iv.start < qend) {
                if iv.end > qstart && !expected.contains(&iv.strand) {
                    expected.push(iv.strand);
                }
            }
            assert_eq!(
                model.find_strands("chr1", qstart, qend),
                expected,
                "query {qstart}-{qend}"
            );
        }
    }

    // === Strandedness inference tests ===

    /// Helper to build an InferExperimentResult with given fractions.
    fn make_result(total: u64, frac_p1: f64, frac_p2: f64) -> InferExperimentResult {
        InferExperimentResult {
            total_sampled: total,
            library_type: "PairEnd".to_string(),
            frac_failed: 1.0 - frac_p1 - frac_p2,
            frac_protocol1: frac_p1,
            frac_protocol2: frac_p2,
        }
    }

    #[test]
    fn test_infer_strandedness_forward() {
        let result = make_result(10000, 0.95, 0.03);
        assert_eq!(infer_strandedness(&result), InferredStrandedness::Forward);
    }

    #[test]
    fn test_infer_strandedness_reverse() {
        let result = make_result(10000, 0.03, 0.95);
        assert_eq!(infer_strandedness(&result), InferredStrandedness::Reverse);
    }

    #[test]
    fn test_infer_strandedness_unstranded() {
        let result = make_result(10000, 0.48, 0.48);
        assert_eq!(
            infer_strandedness(&result),
            InferredStrandedness::Unstranded
        );
    }

    #[test]
    fn test_infer_strandedness_undetermined_no_reads() {
        let result = make_result(0, 0.0, 0.0);
        assert_eq!(
            infer_strandedness(&result),
            InferredStrandedness::Undetermined
        );
    }

    #[test]
    fn test_check_mismatch_forward_vs_reverse() {
        let result = make_result(10000, 0.95, 0.03);
        let mismatch = check_strandedness_mismatch(&result, Strandedness::Reverse);
        assert!(mismatch.is_some());
        let (inferred, suggestion) = mismatch.unwrap();
        assert_eq!(inferred, InferredStrandedness::Forward);
        assert_eq!(suggestion, Strandedness::Forward);
    }

    #[test]
    fn test_check_mismatch_reverse_vs_forward() {
        let result = make_result(10000, 0.03, 0.95);
        let mismatch = check_strandedness_mismatch(&result, Strandedness::Forward);
        assert!(mismatch.is_some());
        let (inferred, suggestion) = mismatch.unwrap();
        assert_eq!(inferred, InferredStrandedness::Reverse);
        assert_eq!(suggestion, Strandedness::Reverse);
    }

    #[test]
    fn test_check_mismatch_unstranded_vs_stranded() {
        let result = make_result(10000, 0.48, 0.48);
        let mismatch = check_strandedness_mismatch(&result, Strandedness::Reverse);
        assert!(mismatch.is_some());
        let (inferred, suggestion) = mismatch.unwrap();
        assert_eq!(inferred, InferredStrandedness::Unstranded);
        assert_eq!(suggestion, Strandedness::Unstranded);
    }

    #[test]
    fn test_check_no_mismatch_when_matching() {
        let result = make_result(10000, 0.95, 0.03);
        assert!(check_strandedness_mismatch(&result, Strandedness::Forward).is_none());

        let result = make_result(10000, 0.03, 0.95);
        assert!(check_strandedness_mismatch(&result, Strandedness::Reverse).is_none());

        let result = make_result(10000, 0.48, 0.48);
        assert!(check_strandedness_mismatch(&result, Strandedness::Unstranded).is_none());
    }

    #[test]
    fn test_check_no_mismatch_when_undetermined() {
        let result = make_result(0, 0.0, 0.0);
        assert!(check_strandedness_mismatch(&result, Strandedness::Forward).is_none());
    }
}
