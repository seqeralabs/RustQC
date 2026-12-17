//! TIN (Transcript Integrity Number) analysis.
//!
//! Measures transcript integrity via Shannon entropy of read coverage
//! uniformity across sampled exonic positions. Reimplementation of
//! RSeQC's `tin.py` tool.

use crate::rna::bam;
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasher, Hasher};
use std::io::Write;
use std::path::Path;

use anyhow::{Context, Result};
use indexmap::IndexMap;
use log::debug;
use rand::Rng;

use super::gene_body_coverage::{GeneBodyCoverageAccum, GeneBodyIndex};
use super::pileup::{Coverage, Pileup, PileupRegions};
use crate::gtf::{Gene, Transcript};

// ===================================================================
// Deterministic hash state for reproducible TIN
// ===================================================================

/// A [`BuildHasher`] that produces deterministic hashes seeded from a `u64`.
///
/// When `--tin-seed` is provided, the seed is used directly, making the
/// [`HashSet`] layout identical across runs. Without a seed, a random value is
/// drawn. This never changes the output (only `len()` of the sets is used),
/// so the seed is a no-op kept for compatibility.
#[derive(Clone, Debug)]
pub(crate) struct TinHashState(u64);

impl BuildHasher for TinHashState {
    type Hasher = std::collections::hash_map::DefaultHasher;

    fn build_hasher(&self) -> Self::Hasher {
        let mut h = std::collections::hash_map::DefaultHasher::new();
        h.write_u64(self.0);
        h
    }
}

impl TinHashState {
    fn new(seed: Option<u64>) -> Self {
        TinHashState(seed.unwrap_or_else(|| rand::rng().next_u64()))
    }
}

// ===================================================================
// Data structures
// ===================================================================

/// A single transcript's sampling metadata.
#[derive(Debug, Clone)]
pub struct TranscriptSampling {
    /// Gene identifier (gene_id from GTF).
    pub gene_id: String,
    /// Chromosome name (original case, for output).
    pub chrom: String,
    /// Chromosome name uppercased (for lookup matching).
    pub chrom_upper: String,
    /// Transcript start position (0-based).
    pub tx_start: u64,
    /// Transcript end position (0-based, exclusive).
    pub tx_end: u64,
    /// Sorted exon blocks as (start, end) in 0-based half-open coords.
    #[allow(dead_code)] // stored for API completeness; values used during construction
    pub exon_regions: Vec<(u64, u64)>,
    /// Total exonic bases across all exon blocks.
    #[allow(dead_code)] // stored for API completeness; values used during construction
    pub exon_length: u64,
    /// Unique genomic positions sampled within exonic regions (sorted, deduped).
    /// Used for coverage counting — each position gets one coverage slot.
    pub sampled_positions: Vec<u64>,
    /// Total position count including duplicates from upstream's `chose_bases`.
    /// Used as the denominator `l` in the TIN formula to match upstream behavior.
    /// For the small mRNA case, upstream does NOT dedup chose_bases, so
    /// `total_position_count > len(sampled_positions)` when boundary positions
    /// overlap with exonic positions.
    pub total_position_count: usize,
}

/// Index for fast lookup of sampled positions during BAM processing.
///
/// Maps chromosome → sorted list of (genomic_pos, transcript_idx, slot_idx)
/// for binary search during per-read dispatch.
#[derive(Debug, Default)]
pub struct TinIndex {
    /// All transcripts with their sampling metadata.
    pub transcripts: Vec<TranscriptSampling>,
    /// Per-chromosome sorted position entries for binary search.
    /// Each entry: (genomic_position, transcript_index, slot_index).
    /// geneBody_coverage's entries follow when it shares TIN's pileup pass
    /// (see [`TinIndex::share_pileup_with`]).
    pub chrom_positions: HashMap<String, Vec<(u64, u32, u32)>>,
    /// Per-chromosome transcript spans for overlap pre-filtering.
    /// Each entry: (tx_start, tx_end, transcript_index), sorted by tx_start.
    pub chrom_spans: HashMap<String, Vec<(u64, u64, u32)>>,
    /// Starts of geneBody_coverage's pileup regions, numbered from
    /// `transcripts.len()` in the tables above. Empty unless shared.
    pub(crate) gene_body_starts: Vec<u64>,
}

/// Result of TIN computation for a single transcript.
#[derive(Debug)]
pub struct TinResult {
    /// Gene identifier.
    pub gene_id: String,
    /// Chromosome name.
    pub chrom: String,
    /// Transcript start (0-based).
    pub tx_start: u64,
    /// Transcript end (0-based, exclusive).
    pub tx_end: u64,
    /// Computed TIN score (0-100), or 0.0 if below coverage threshold.
    pub tin: f64,
    /// Whether the transcript passed the minimum coverage threshold.
    /// Only transcripts with `passed_threshold == true` contribute to
    /// summary statistics, matching upstream RSeQC's `sample_TINs` list.
    pub passed_threshold: bool,
}

/// Collection of all TIN results for a BAM file.
#[derive(Debug)]
pub struct TinResults {
    /// Per-transcript TIN scores.
    pub transcripts: Vec<TinResult>,
}

impl TinResults {
    /// Number of transcripts with computed TIN scores.
    pub fn len(&self) -> usize {
        self.transcripts.len()
    }

    /// Whether there are no transcripts with computed TIN scores.
    pub fn is_empty(&self) -> bool {
        self.transcripts.is_empty()
    }
}

// ===================================================================
// TIN index construction
// ===================================================================

impl TinIndex {
    /// Build TIN index from GTF gene annotations.
    ///
    /// Emits every transcript from every gene, matching RSeQC's
    /// per-transcript behaviour.
    ///
    /// tin.py writes one row per BED line, in BED order. nf-core/rnaseq
    /// (3.25.0 and later) builds that BED with the `eautils/gtf2bed` module,
    /// which sorts transcripts by chromosome name (string comparison), then by
    /// the start of each transcript's *first exon line* in the GTF (for
    /// minus-strand transcripts that is usually the highest exon, not the
    /// lowest), then by transcript ID (string comparison). The transcripts are
    /// indexed in that order so the output rows follow it. (Older pipelines
    /// used a `gtf2bed` that broke ties by Perl hash order, which is random.)
    ///
    /// `gtf2bed` skips exons without a `transcript_id` (and, being Perl, an
    /// ID or chromosome named `0`), so tin.py has no row for them; neither
    /// does RustQC.
    pub fn from_genes(genes: &IndexMap<String, Gene>, sample_size: usize) -> Self {
        let mut index = TinIndex::default();

        let mut bed_order: Vec<(&Gene, &Transcript)> = genes
            .values()
            .flat_map(|gene| gene.transcripts.iter().map(move |tx| (gene, tx)))
            .filter(|(_, tx)| in_gtf2bed(tx))
            .collect();
        bed_order.sort_by(|(_, a), (_, b)| {
            a.chrom
                .cmp(&b.chrom)
                .then(a.first_exon_start.cmp(&b.first_exon_start))
                .then(a.transcript_id.cmp(&b.transcript_id))
        });

        for (gene, tx) in bed_order {
            let exon_regions: Vec<(u64, u64)> = tx
                .exons
                .iter()
                .map(|&(s, e)| (s.saturating_sub(1), e)) // GTF 1-based to 0-based half-open
                .collect();
            let exon_length: u64 = exon_regions.iter().map(|(s, e)| e - s).sum();

            if exon_length == 0 {
                continue;
            }

            let chrom = gene.chrom.clone();
            let chrom_upper = chrom.to_uppercase();
            let tx_start = exon_regions.first().map(|r| r.0).unwrap_or(0);
            let tx_end = exon_regions.last().map(|r| r.1).unwrap_or(0);

            let (sampled, total_count) =
                sample_exonic_positions(&exon_regions, sample_size, tx_start, tx_end);
            if sampled.is_empty() {
                continue;
            }

            index.add_transcript(TranscriptSampling {
                gene_id: tx.transcript_id.clone(),
                chrom,
                chrom_upper,
                tx_start,
                tx_end,
                exon_regions,
                exon_length,
                sampled_positions: sampled,
                total_position_count: total_count,
            });
        }

        index.build();
        index
    }

    /// Add a transcript to the index (before calling `build()`).
    fn add_transcript(&mut self, tx: TranscriptSampling) {
        let tx_idx = self.transcripts.len() as u32;
        let chrom_upper = tx.chrom_upper.clone();
        let tx_start = tx.tx_start;
        let tx_end = tx.tx_end;

        // Add sampled positions to per-chromosome position list
        for (slot_idx, &pos) in tx.sampled_positions.iter().enumerate() {
            self.chrom_positions
                .entry(chrom_upper.clone())
                .or_default()
                .push((pos, tx_idx, slot_idx as u32));
        }

        // Add transcript span
        self.chrom_spans
            .entry(chrom_upper)
            .or_default()
            .push((tx_start, tx_end, tx_idx));

        self.transcripts.push(tx);
    }

    /// Sort per-chromosome data for binary search.
    fn build(&mut self) {
        for positions in self.chrom_positions.values_mut() {
            positions.sort_unstable();
        }
        for spans in self.chrom_spans.values_mut() {
            spans.sort_unstable();
        }
        debug!(
            "TIN index: {} transcripts, {} chromosomes",
            self.transcripts.len(),
            self.chrom_positions.len()
        );
    }
}

impl TinIndex {
    /// Move geneBody_coverage's pileup regions into this index, after the
    /// transcripts' own, so that one pileup pass counts for both tools.
    ///
    /// Each region keeps its own start, so its pileup (overlap hash, depth
    /// cap) is replayed exactly as before; only the per-read work is shared.
    /// Accumulators then route geneBody_coverage's counting through TIN.
    pub fn share_pileup_with(&mut self, gene_body: &mut GeneBodyIndex) {
        let regions = gene_body.take_pileup_regions();
        let offset = self.transcripts.len() as u32;
        for (chrom, entries) in regions.positions {
            let all = self.chrom_positions.entry(chrom).or_default();
            all.extend(entries.into_iter().map(|(p, r, s)| (p, r + offset, s)));
            all.sort_unstable();
        }
        for (chrom, spans) in regions.spans {
            let all = self.chrom_spans.entry(chrom).or_default();
            all.extend(spans.into_iter().map(|(s, e, r)| (s, e, r + offset)));
            all.sort_unstable();
        }
        self.gene_body_starts = regions.starts;
    }

    /// Whether geneBody_coverage's regions were added.
    pub(crate) fn shares_pileup(&self) -> bool {
        !self.gene_body_starts.is_empty()
    }
}

/// Each transcript is one pileup region: tin.py piles up from its first to its
/// last sampled position, which are the transcript's first and last bases.
impl PileupRegions for TinIndex {
    fn positions(&self, chrom_upper: &str) -> Option<&[(u64, u32, u32)]> {
        self.chrom_positions.get(chrom_upper).map(Vec::as_slice)
    }

    fn spans(&self, chrom_upper: &str) -> Option<&[(u64, u64, u32)]> {
        self.chrom_spans.get(chrom_upper).map(Vec::as_slice)
    }

    fn region_start(&self, region: u32) -> u64 {
        let n = self.transcripts.len();
        match self.transcripts.get(region as usize) {
            Some(tx) => tx.tx_start,
            None => self.gene_body_starts[region as usize - n],
        }
    }
}

/// Whether nf-core's `gtf2bed` writes a BED row for this transcript: its
/// `next unless $id && $f[0]` skips features without a `transcript_id`
/// attribute, and Perl also treats an empty string or `"0"` as false.
fn in_gtf2bed(tx: &Transcript) -> bool {
    let truthy = |s: &str| !s.is_empty() && s != "0";
    tx.has_transcript_id && truthy(&tx.transcript_id) && truthy(&tx.chrom)
}

/// Sample positions within exonic regions, matching upstream RSeQC `tin.py`'s
/// `genomic_positions()` algorithm.
///
/// Upstream uses 1-based genomic coordinates internally. All positions returned
/// here are 1-based to match pileup semantics (pysam's `pileupcolumn.pos + 1`).
///
/// When `mRNA_size <= sample_size`: returns ALL exonic bases (1-based) plus
/// `tx_start+1` and `tx_end` as boundary markers. The upstream does NOT dedup
/// these, so duplicates inflate `len(chose_bases)` which becomes the TIN
/// denominator `l`. We reproduce this by returning non-unique positions.
/// When `mRNA_size > sample_size`: returns every `step_size`-th exonic base
/// plus exon boundary positions (first and last base of each exon), deduplicated
/// and sorted.
/// Returns `(unique_positions, total_count)` where:
/// - `unique_positions`: sorted, deduplicated genomic positions for coverage counting
/// - `total_count`: length including duplicates, used as TIN denominator `l`
fn sample_exonic_positions(
    exon_regions: &[(u64, u64)],
    n: usize,
    tx_start: u64,
    tx_end: u64,
) -> (Vec<u64>, usize) {
    let mrna_size: u64 = exon_regions.iter().map(|(s, e)| e - s).sum();
    if mrna_size == 0 {
        return (Vec::new(), 0);
    }

    // Build 1-based list of all exonic positions (upstream: range(st+1, end+1))
    // exon_regions are 0-based half-open: (start, end) means bases start..end-1
    // 1-based equivalents: start+1 .. end (inclusive)
    if mrna_size <= n as u64 {
        // Small transcript: chose_bases = [tx_start+1, tx_end] + all exonic bases
        // Upstream does NOT deduplicate — duplicates inflate len(chose_bases)
        // which is used as the TIN denominator `l`.
        let mut positions: Vec<u64> = Vec::with_capacity(mrna_size as usize + 2);
        positions.push(tx_start + 1); // transcript boundary (1-based)
        positions.push(tx_end); // transcript boundary (1-based, 0-based exclusive = 1-based inclusive)
        for &(start, end) in exon_regions {
            for pos in (start + 1)..=end {
                positions.push(pos);
            }
        }
        positions.sort_unstable();
        let total_count = positions.len(); // includes duplicates

        // Dedup for coverage counting (pileup only returns unique positions)
        positions.dedup();
        (positions, total_count)
    } else {
        // Large transcript: strided sampling + exon boundaries
        // Build all 1-based exonic positions
        let mut gene_all_base: Vec<u64> = Vec::with_capacity(mrna_size as usize);
        let mut exon_bounds: Vec<u64> = Vec::new();
        for &(start, end) in exon_regions {
            for pos in (start + 1)..=end {
                gene_all_base.push(pos);
            }
            // Exon boundary positions (1-based)
            exon_bounds.push(start + 1); // first base of exon
            exon_bounds.push(end); // last base of exon
        }

        // Strided sampling: step_size = int(mRNA_size / sample_size)
        let step_size = (mrna_size as usize) / n;
        let step_size = step_size.max(1);

        let mut chose_bases: Vec<u64> = (0..gene_all_base.len())
            .step_by(step_size)
            .map(|i| gene_all_base[i])
            .collect();

        // Merge exon boundaries with sampled positions (upstream: uniqify(exon_bounds + chose_bases))
        // uniqify preserves first occurrence order and removes duplicates
        let mut all_positions = exon_bounds;
        all_positions.append(&mut chose_bases);

        let mut seen = HashSet::new();
        all_positions.retain(|x| seen.insert(*x));
        all_positions.sort_unstable();

        let total_count = all_positions.len(); // already deduped by uniqify
        (all_positions, total_count)
    }
}

// ===================================================================
// TIN accumulator
// ===================================================================

/// Per-read accumulator for TIN computation.
///
/// Tracks coverage at sampled positions and unique read start positions
/// per transcript during the BAM pass. Unique start tracking matches
/// RSeQC's `check_min_reads()`, which uses a `set()` of read start
/// positions.
///
/// Coverage reproduces what tin.py's `genebody_coverage()` gets from
/// `pysam.AlignmentFile.pileup(chrom, tx_start, tx_end, truncate=True)` with
/// its default settings, one pileup per transcript (see `rseqc::pileup`).
///
/// To reduce memory pressure, each transcript's `unique_starts` set is
/// capped at `min_cov + 1` entries. Once the threshold is exceeded the
/// set is cleared and `exceeded_threshold` is set, since only the
/// pass/fail decision matters for the TIN score.
#[derive(Debug)]
#[doc(hidden)]
pub struct TinAccum {
    /// Per-transcript per-slot coverage counts.
    /// Indexed as `coverage[tx_idx][slot_idx]`.
    pub coverage: Vec<Vec<u32>>,
    /// Per-transcript unique read start positions, capped at `min_cov + 1`.
    /// Once exceeded, the set is drained and `exceeded_threshold[tx_idx]`
    /// is set instead.
    pub(crate) unique_starts: Vec<HashSet<u64, TinHashState>>,
    /// Per-transcript flag: true once unique start count exceeded `min_cov`.
    /// Avoids further HashSet inserts for high-coverage transcripts.
    pub exceeded_threshold: Vec<bool>,
    /// Number of sampled slots per transcript.
    #[allow(dead_code)]
    pub n_samples: Vec<u32>,
    /// Minimum MAPQ threshold (kept for API compatibility but not used;
    /// upstream tin.py does not filter by MAPQ).
    #[allow(dead_code)]
    pub mapq_cut: u8,
    /// Minimum coverage threshold (unique read start positions).
    pub min_cov: u32,
    /// Hash state used for unique_starts sets (deterministic when seeded).
    hash_state: TinHashState,
    /// The transcripts' pileups. Its `has_column` flags say whether tin.py's
    /// coverage list is non-empty, even when every count is zero.
    pileup: Pileup,
}

impl TinAccum {
    /// Create a new TIN accumulator for the given index.
    ///
    /// When `seed` is `Some(n)`, the internal hash sets use a deterministic
    /// hash function seeded from `n`, making TIN results reproducible across
    /// runs. When `None`, the default random hash state is used.
    pub fn new(index: &TinIndex, mapq_cut: u8, min_cov: u32, seed: Option<u64>) -> Self {
        let n_transcripts = index.transcripts.len();
        let mut coverage = Vec::with_capacity(n_transcripts);
        let mut n_samples = Vec::with_capacity(n_transcripts);

        let hash_state = TinHashState::new(seed);

        for tx in &index.transcripts {
            let n = tx.sampled_positions.len();
            coverage.push(vec![0u32; n]);
            n_samples.push(n as u32);
        }

        let unique_starts = (0..n_transcripts)
            .map(|_| HashSet::with_hasher(hash_state.clone()))
            .collect();

        TinAccum {
            coverage,
            unique_starts,
            exceeded_threshold: vec![false; n_transcripts],
            n_samples,
            mapq_cut,
            min_cov,
            hash_state,
            pileup: Pileup::new(n_transcripts),
        }
    }

    /// Process a single BAM record for TIN accumulation.
    ///
    /// Updates coverage at sampled positions that overlap the read's
    /// aligned blocks, and tracks read start positions.
    ///
    /// Matches upstream RSeQC `tin.py` filtering:
    /// - `check_min_reads()`: skips qcfail, unmapped, secondary only
    /// - `genebody_coverage()` pileup: additionally skips duplicates and
    ///   orphans, de-duplicates overlapping mates, skips bases with quality
    ///   below 13 and caps the depth (pysam `pileup()` defaults); deleted and
    ///   skipped (`N`) bases are not counted
    /// - Neither function filters by MAPQ or supplementary flags
    pub fn process_read(&mut self, record: &bam::Record, chrom_upper: &str, index: &TinIndex) {
        self.count_read(record, chrom_upper, index, None);
    }

    /// [`Self::process_read`] when geneBody_coverage shares the pileup pass:
    /// the index holds its regions too, and their counts go to `gene_body`.
    pub(crate) fn process_read_with_gene_body(
        &mut self,
        record: &bam::Record,
        chrom_upper: &str,
        index: &TinIndex,
        gene_body: &mut GeneBodyCoverageAccum,
    ) {
        self.count_read(record, chrom_upper, index, Some(gene_body.counts_mut()));
    }

    fn count_read(
        &mut self,
        record: &bam::Record,
        chrom_upper: &str,
        index: &TinIndex,
        gene_body: Option<&mut [Vec<u32>]>,
    ) {
        let coverage = match gene_body {
            Some(counts) => Coverage::shared(&mut self.coverage, counts),
            None => Coverage::new(&mut self.coverage),
        };
        // check_min_reads() uses fetch(), so it also sees the duplicates and
        // orphans that the pileup skips.
        let read_start = record.pos().max(0) as u64;
        let unique_starts = &mut self.unique_starts;
        let exceeded_threshold = &mut self.exceeded_threshold;
        let (min_cov, hash_state) = (self.min_cov as usize, &self.hash_state);
        let track_start = |active: &[(u64, u32)]| {
            for &(_, tx_idx) in active {
                let idx = tx_idx as usize;
                if idx >= unique_starts.len() {
                    continue; // a geneBody_coverage region
                }
                // Skip HashSet insert if this transcript already exceeded the
                // min_cov threshold -- we only need the pass/fail decision.
                if !exceeded_threshold[idx] {
                    unique_starts[idx].insert(read_start);
                    if unique_starts[idx].len() > min_cov {
                        exceeded_threshold[idx] = true;
                        // Free the HashSet memory; the flag is sufficient.
                        unique_starts[idx] = HashSet::with_hasher(hash_state.clone());
                    }
                }
            }
        };
        self.pileup
            .process_read(record, chrom_upper, index, coverage, track_start);
    }

    /// Merge another accumulator into this one.
    pub fn merge(&mut self, other: TinAccum) {
        self.pileup.merge(&other.pileup);
        for (i, other_cov) in other.coverage.into_iter().enumerate() {
            for (j, count) in other_cov.into_iter().enumerate() {
                self.coverage[i][j] += count;
            }
            // If either side already exceeded the threshold, the merged
            // result also exceeds it -- no need to union the sets.
            if self.exceeded_threshold[i] || other.exceeded_threshold[i] {
                self.exceeded_threshold[i] = true;
                self.unique_starts[i] = HashSet::with_hasher(self.hash_state.clone());
            } else {
                self.unique_starts[i].extend(other.unique_starts[i].iter());
                if self.unique_starts[i].len() > self.min_cov as usize {
                    self.exceeded_threshold[i] = true;
                    self.unique_starts[i] = HashSet::with_hasher(self.hash_state.clone());
                }
            }
        }
    }

    /// Compute TIN scores for all transcripts.
    pub fn into_result(self, index: &TinIndex) -> TinResults {
        let mut transcripts = Vec::with_capacity(index.transcripts.len());

        for (i, tx) in index.transcripts.iter().enumerate() {
            // A transcript passes if the exceeded_threshold flag was set
            // (unique starts > min_cov during accumulation or merge), or
            // if the remaining set still exceeds the threshold.
            let passed =
                self.exceeded_threshold[i] || self.unique_starts[i].len() as u32 > self.min_cov;
            let coverage = &self.coverage[i];

            // Upstream: `if len(read_count) > cutoff` -- strictly greater
            if !passed {
                transcripts.push(TinResult {
                    gene_id: tx.gene_id.clone(),
                    chrom: tx.chrom.clone(),
                    tx_start: tx.tx_start,
                    tx_end: tx.tx_end,
                    tin: 0.0,
                    passed_threshold: false,
                });
                continue;
            }

            // Use total_position_count (which includes duplicates from upstream's
            // chose_bases list) as the denominator, matching upstream's l = len(pick_positions)
            let n_total = tx.total_position_count;
            let tin = if self.pileup.has_column[i] {
                compute_tin(coverage, n_total)
            } else {
                // No pileup column at any sampled position: tin.py's coverage
                // list is empty and tin_score() returns 0.
                0.0
            };

            transcripts.push(TinResult {
                gene_id: tx.gene_id.clone(),
                chrom: tx.chrom.clone(),
                tx_start: tx.tx_start,
                tx_end: tx.tx_end,
                tin,
                passed_threshold: true,
            });
        }

        TinResults { transcripts }
    }
}

/// Compute TIN score from coverage vector using Shannon entropy.
///
/// Matches upstream RSeQC's `tin_score()` for a non-empty coverage list:
///   cvg_eff = [c for c in cvg if c > 0]
///   entropy = shannon_entropy(cvg_eff)
///   tin = 100 * exp(entropy) / l
///
/// where `l` is the total number of sampled positions (including zeros),
/// NOT just the nonzero count. A transcript with many uncovered positions
/// gets a lower TIN because the denominator is larger. When no position has
/// coverage, the entropy is 0 and the TIN is `100 / l`, as upstream. (The
/// caller handles the empty-list case, where upstream returns 0.)
fn compute_tin(coverage: &[u32], n_total_positions: usize) -> f64 {
    if n_total_positions == 0 {
        return 0.0;
    }

    let nonzero: Vec<f64> = coverage
        .iter()
        .filter(|&&c| c > 0)
        .map(|&c| c as f64)
        .collect();

    let total: f64 = nonzero.iter().sum();

    // Shannon entropy over non-zero positions only (matching upstream)
    let entropy: f64 = if total == 0.0 {
        0.0
    } else {
        nonzero
            .iter()
            .map(|&c| {
                let p = c / total;
                -p * p.ln()
            })
            .sum()
    };

    // Upstream: tin = 100 * exp(entropy) / l
    // where l = total number of sampled positions (not just nonzero)
    100.0 * entropy.exp() / n_total_positions as f64
}

// ===================================================================
// Output writers
// ===================================================================

/// Format a finite TIN value as Python formats a float.
fn format_tin_float(value: f64) -> String {
    let mut text = format!("{value:?}");
    // Python pads a single-digit negative exponent, for example 1e-05.
    if text
        .split_once("e-")
        .is_some_and(|(_, exponent)| exponent.len() == 1)
    {
        text.insert(text.len() - 1, '0');
    }
    text
}

/// Write per-transcript TIN scores in RSeQC format.
///
/// Format: TSV with header geneID\tchrom\ttx_start\ttx_end\tTIN
pub fn write_tin(results: &TinResults, output_path: &Path) -> Result<()> {
    let f = crate::fs::File::create(output_path)
        .with_context(|| format!("Failed to create TIN output: {}", output_path.display()))?;
    let mut f = std::io::BufWriter::new(f);

    writeln!(f, "geneID\tchrom\ttx_start\ttx_end\tTIN")?;

    for r in &results.transcripts {
        // Match upstream formatting:
        // - Failed check_min_reads: explicitly writes "0.0" (Python float literal)
        // - Passed but tin_score returned int 0 (empty coverage): writes "0"
        // - Non-zero TIN: writes float value
        if !r.passed_threshold {
            // Below coverage threshold → upstream writes explicit 0.0
            writeln!(
                f,
                "{}\t{}\t{}\t{}\t0.0",
                r.gene_id, r.chrom, r.tx_start, r.tx_end
            )?;
        } else if r.tin == 0.0 {
            // Passed threshold but zero TIN → upstream tin_score returns int 0
            writeln!(
                f,
                "{}\t{}\t{}\t{}\t0",
                r.gene_id, r.chrom, r.tx_start, r.tx_end
            )?;
        } else {
            writeln!(
                f,
                "{}\t{}\t{}\t{}\t{}",
                r.gene_id,
                r.chrom,
                r.tx_start,
                r.tx_end,
                format_tin_float(r.tin)
            )?;
        }
    }

    f.flush()?;
    Ok(())
}

/// Sum `values` the way NumPy's `add.reduce` does for a contiguous float64
/// array (`pairwise_sum` in NumPy's `loops_utils.h.src`).
///
/// tin.py reports `numpy.mean` and `numpy.std` of its TIN list, so the
/// summary must use the same summation order to print the same digits:
/// blocks of up to 128 values are summed with eight interleaved accumulators,
/// and longer runs are split in two (at a multiple of 8) and summed recursively.
fn numpy_pairwise_sum(values: &[f64]) -> f64 {
    /// NumPy's `PW_BLOCKSIZE`.
    const BLOCK: usize = 128;
    let n = values.len();
    if n < 8 {
        values.iter().fold(-0.0, |acc, &v| acc + v)
    } else if n <= BLOCK {
        let mut r = [0.0f64; 8];
        r.copy_from_slice(&values[..8]);
        let unrolled_end = n - n % 8;
        let (chunks, _) = values[8..unrolled_end].as_chunks::<8>();
        for chunk in chunks {
            for (acc, &v) in r.iter_mut().zip(chunk) {
                *acc += v;
            }
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        for &v in &values[unrolled_end..] {
            res += v;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        numpy_pairwise_sum(&values[..n2]) + numpy_pairwise_sum(&values[n2..])
    }
}

/// Write TIN summary statistics.
///
/// Format: Bam_file\tTIN(mean)\tTIN(median)\tTIN(stdev)
///
/// Matches tin.py: the BAM is reported by its file name, and the mean and
/// (population) standard deviation are NumPy's, over the TINs of the
/// transcripts that passed the read check, in output row order.
pub fn write_tin_summary(results: &TinResults, bam_path: &str, output_path: &Path) -> Result<()> {
    let f = crate::fs::File::create(output_path)
        .with_context(|| format!("Failed to create TIN summary: {}", output_path.display()))?;
    let mut f = std::io::BufWriter::new(f);

    let scores: Vec<f64> = results
        .transcripts
        .iter()
        .filter(|r| r.passed_threshold)
        .map(|r| r.tin)
        .collect();

    // tin.py prints os.path.basename() of the BAM path.
    let bam_name = Path::new(bam_path).file_name().map_or_else(
        || bam_path.to_string(),
        |n| n.to_string_lossy().into_owned(),
    );

    writeln!(f, "Bam_file\tTIN(mean)\tTIN(median)\tTIN(stdev)")?;
    // NumPy reports nan when no transcript passed the read check.
    if scores.is_empty() {
        writeln!(f, "{bam_name}\tnan\tnan\tnan")?;
        f.flush()?;
        return Ok(());
    }

    let n = scores.len() as f64;
    // numpy.mean: add.reduce (initial 0.0) divided by the count.
    let mean = (0.0 + numpy_pairwise_sum(&scores)) / n;
    let median = crate::io::median(&scores);

    // numpy.std: sqrt of the mean squared deviation from numpy.mean.
    let squared: Vec<f64> = scores.iter().map(|x| (x - mean) * (x - mean)).collect();
    let stdev = ((0.0 + numpy_pairwise_sum(&squared)) / n).sqrt();

    writeln!(
        f,
        "{}\t{}\t{}\t{}",
        bam_name,
        format_tin_float(mean),
        format_tin_float(median),
        format_tin_float(stdev)
    )?;

    f.flush()?;
    Ok(())
}

// ===================================================================
// Unit tests
// ===================================================================

#[cfg(test)]
mod tests {
    use super::*;

    /// `(transcript id, exons, first exon start)` for [`gene_with`].
    type TxSpec<'a> = (&'a str, Vec<(u64, u64)>, u64);

    fn gene_with(gene_id: &str, chrom: &str, txs: Vec<TxSpec>) -> Gene {
        let transcripts: Vec<Transcript> = txs
            .into_iter()
            .map(|(id, exons, first_exon_start)| Transcript {
                transcript_id: id.to_string(),
                has_transcript_id: true,
                chrom: chrom.to_string(),
                start: exons[0].0,
                end: exons[exons.len() - 1].1,
                strand: '-',
                exons,
                first_exon_start,
                cds_start: None,
                cds_end: None,
            })
            .collect();
        Gene {
            gene_id: gene_id.to_string(),
            chrom: chrom.to_string(),
            start: transcripts.iter().map(|t| t.start).min().unwrap(),
            end: transcripts.iter().map(|t| t.end).max().unwrap(),
            strand: '-',
            exons: Vec::new(),
            effective_length: 0,
            attributes: HashMap::new(),
            transcripts,
        }
    }

    #[test]
    fn test_tin_summary_with_no_passing_transcripts() {
        let results = TinResults {
            transcripts: vec![TinResult {
                gene_id: "tx".to_owned(),
                chrom: "chr1".to_owned(),
                tx_start: 0,
                tx_end: 100,
                tin: 0.0,
                passed_threshold: false,
            }],
        };
        let file =
            std::env::temp_dir().join(format!("rustqc-tin-summary-{}.txt", std::process::id()));
        write_tin_summary(&results, "staged/test.bam", &file).unwrap();
        let summary = std::fs::read_to_string(&file).unwrap();
        std::fs::remove_file(file).unwrap();
        assert_eq!(
            summary,
            "Bam_file\tTIN(mean)\tTIN(median)\tTIN(stdev)\ntest.bam\tnan\tnan\tnan\n"
        );
    }

    #[test]
    fn test_tin_float_formatting() {
        assert_eq!(format_tin_float(20.0), "20.0");
        assert_eq!(format_tin_float(0.0), "0.0");
        assert_eq!(format_tin_float(1e-5), "1e-05");
    }

    #[test]
    fn test_numpy_pairwise_sum() {
        // Short inputs are summed left to right.
        assert_eq!(numpy_pairwise_sum(&[]), -0.0);
        assert_eq!(numpy_pairwise_sum(&[1.0, 2.0, 3.0]), 6.0);
        // The pairwise order shows in the last bits. Reference values are
        // numpy.add.reduce (NumPy 2.5.5) of 1/k.
        let v: Vec<f64> = (1..=300).map(|k| 1.0 / k as f64).collect();
        assert_eq!(numpy_pairwise_sum(&v[..20]), 3.597739657143682);
        assert_eq!(numpy_pairwise_sum(&v), 6.282663880299504);
        assert_eq!(v.iter().sum::<f64>(), 6.282663880299502);
    }

    #[test]
    fn test_index_follows_gtf2bed_order() {
        // gtf2bed sorts by chromosome name, then by the first exon line's
        // start, then by transcript ID.
        let mut genes = IndexMap::new();
        genes.insert(
            "G1".to_string(),
            gene_with(
                "G1",
                "chr2",
                vec![
                    ("Z", vec![(100, 200), (900, 1000)], 900),
                    ("B", vec![(300, 400)], 300),
                ],
            ),
        );
        genes.insert(
            "G2".to_string(),
            gene_with(
                "G2",
                "chr10",
                vec![
                    ("C", vec![(5000, 5100)], 5000),
                    ("D", vec![(500, 600)], 500),
                ],
            ),
        );
        genes.insert(
            "G3".to_string(),
            gene_with("G3", "chr2", vec![("E", vec![(900, 950)], 900)]),
        );
        // No transcript_id: gtf2bed writes no BED row, so tin.py has no row.
        let mut no_tx = gene_with("G4", "chr2", vec![("G4__no_tx", vec![(50, 60)], 50)]);
        no_tx.transcripts[0].has_transcript_id = false;
        genes.insert("G4".to_string(), no_tx);
        let index = TinIndex::from_genes(&genes, 100);
        let order: Vec<&str> = index
            .transcripts
            .iter()
            .map(|t| t.gene_id.as_str())
            .collect();
        assert_eq!(order, vec!["D", "C", "B", "E", "Z"]);
    }

    #[test]
    fn test_sample_exonic_positions() {
        // Single exon of 10 bases: 0-based [100, 110)
        // tx_start=100, tx_end=110 (matching BED format)
        // mRNA_size = 10, sample_size = 5, so mRNA_size > sample_size
        // step_size = 10 / 5 = 2
        // gene_all_base (1-based) = [101, 102, ..., 110]
        // exon_bounds = [101, 110]
        // strided: indices 0,2,4,6,8 -> [101, 103, 105, 107, 109]
        // merged with bounds [101, 110] -> [101, 103, 105, 107, 109, 110]
        // Large mRNA case: deduped by uniqify, total_count = unique count
        let exons = vec![(100, 110)];
        let (positions, total_count) = sample_exonic_positions(&exons, 5, 100, 110);
        assert_eq!(positions.len(), 6); // 5 strided + exon end boundary 110
        assert_eq!(total_count, 6); // no duplicates in large mRNA case
                                    // Positions should be 1-based
        assert_eq!(positions[0], 101);
        assert_eq!(positions[5], 110);
    }

    #[test]
    fn test_sample_multi_exon() {
        // Two exons: 0-based [100,105) and [200,205) → 10 bases total
        // tx_start=100, tx_end=205
        // mRNA_size = 10, sample_size = 10, so mRNA_size <= sample_size
        // chose_bases = [tx_start+1, tx_end] + all exonic = [101, 205, 101..=105, 201..=205]
        // Sorted with dupes: [101, 101, 102, 103, 104, 105, 201, 202, 203, 204, 205, 205]
        // total_count = 12 (with duplicates), unique positions = 10
        let exons = vec![(100, 105), (200, 205)];
        let (positions, total_count) = sample_exonic_positions(&exons, 10, 100, 205);
        assert_eq!(positions.len(), 10); // 10 unique positions
        assert_eq!(total_count, 12); // 10 + 2 boundary duplicates
        assert_eq!(positions[0], 101);
        assert_eq!(positions[9], 205);
    }

    #[test]
    fn test_sample_tiny_exon() {
        // Exon smaller than sample size: 0-based [100, 103) → 3 bases
        // tx_start=100, tx_end=103
        // mRNA_size = 3 <= sample_size = 100
        // chose_bases = [101, 103, 101, 102, 103] -> sorted: [101, 101, 102, 103, 103]
        // total_count = 5 (with duplicates), unique positions = 3
        let exons = vec![(100, 103)];
        let (positions, total_count) = sample_exonic_positions(&exons, 100, 100, 103);
        assert_eq!(positions.len(), 3); // 3 unique exonic positions
        assert_eq!(total_count, 5); // 3 + 2 boundary duplicates
        assert_eq!(positions[0], 101);
        assert_eq!(positions[2], 103);
    }

    #[test]
    fn test_compute_tin_uniform() {
        // Uniform coverage → max TIN
        let cov = vec![10, 10, 10, 10, 10, 10, 10, 10, 10, 10];
        let tin = compute_tin(&cov, cov.len());
        assert!(
            (tin - 100.0).abs() < 0.01,
            "Uniform coverage TIN should be ~100: {tin}"
        );
    }

    #[test]
    fn test_compute_tin_uniform_with_zeros() {
        // Uniform coverage but only 5 of 10 positions covered
        // TIN = 100 * exp(H) / 10; H entropy over 5 equal values -> exp(H)=5
        // TIN = 100 * 5 / 10 = 50
        let cov = vec![10, 10, 10, 10, 10, 0, 0, 0, 0, 0];
        let tin = compute_tin(&cov, cov.len());
        assert!(
            (tin - 50.0).abs() < 0.01,
            "Half-covered uniform TIN should be ~50: {tin}"
        );
    }

    #[test]
    fn test_compute_tin_degraded() {
        // 5' degradation: high at start, low at end
        let cov = vec![100, 80, 60, 40, 20, 10, 5, 2, 1, 1];
        let tin = compute_tin(&cov, cov.len());
        assert!(
            tin > 0.0 && tin < 100.0,
            "Degraded TIN should be between 0 and 100: {tin}"
        );
    }

    #[test]
    fn test_compute_tin_all_zero() {
        // tin.py: a non-empty coverage list with no positive value has entropy 0,
        // so TIN = 100 * exp(0) / l = 100 / 5
        let cov = vec![0, 0, 0, 0, 0];
        let tin = compute_tin(&cov, cov.len());
        assert!((tin - 20.0).abs() < 1e-12, "All-zero coverage TIN: {tin}");
    }

    #[test]
    fn test_compute_tin_single_nonzero() {
        // Only one position covered out of 5 -> entropy=0 -> exp(0)=1
        // TIN = 100 * 1 / 5 = 20
        let cov = vec![0, 0, 100, 0, 0];
        let tin = compute_tin(&cov, cov.len());
        assert!(
            (tin - 20.0).abs() < 0.01,
            "Single position coverage should give TIN=20: {tin}"
        );
    }
}
