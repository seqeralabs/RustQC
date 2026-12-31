//! Read counting engine for alignment files (SAM/BAM/CRAM).
//!
//! Assigns reads from an alignment file to genes based on GTF annotation,
//! producing four count vectors matching the dupRadar approach:
//! 1. All reads including multimappers (with duplicates)
//! 2. All reads including multimappers (without duplicates)
//! 3. Uniquely mapped reads only (with duplicates)
//! 4. Uniquely mapped reads only (without duplicates)
//!
//! This implements a simplified featureCounts-compatible counting strategy.

use crate::gtf::Gene;
use crate::io::format_count;
use crate::rna::bam::{self, FetchDefinition, Read as BamRead};
use crate::rna::bigwig::GenomeCovAccum;
use crate::rna::qualimap::QualimapAccum;
use crate::rna::rseqc::accumulators::{
    InferExpAccum, RseqcAccumulators, RseqcAnnotations, RseqcConfig,
};
use crate::rna::rseqc::infer_experiment::GeneModel;
use crate::Strandedness;
use anyhow::{Context, Result};
use coitrees::{COITree, Interval, IntervalTree};
use indexmap::IndexMap;
use indicatif::ProgressBar;
use log::{debug, warn};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::HashMap;
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};

// ===================================================================
// Gene ID interning
// ===================================================================

/// Interned gene ID index. Avoids cloning gene ID strings in the hot loop.
type GeneIdx = u32;

/// Maps gene ID strings to compact integer indices for fast, allocation-free
/// lookups in the counting hot path.
#[derive(Debug)]
struct GeneIdInterner {
    /// Maps gene ID string to its index
    id_to_idx: HashMap<String, GeneIdx>,
    /// Maps index back to gene ID string (for output)
    idx_to_id: Vec<String>,
}

impl GeneIdInterner {
    /// Build an interner from the gene map, preserving insertion order.
    fn from_genes(genes: &IndexMap<String, Gene>) -> Self {
        let mut id_to_idx = HashMap::with_capacity(genes.len());
        let mut idx_to_id = Vec::with_capacity(genes.len());
        for (i, gene_id) in genes.keys().enumerate() {
            id_to_idx.insert(gene_id.clone(), i as GeneIdx);
            idx_to_id.push(gene_id.clone());
        }
        GeneIdInterner {
            id_to_idx,
            idx_to_id,
        }
    }

    /// Look up the index for a gene ID. Returns None if the gene is unknown.
    fn get(&self, gene_id: &str) -> Option<GeneIdx> {
        self.id_to_idx.get(gene_id).copied()
    }

    /// Get the gene ID string for an index.
    fn name(&self, idx: GeneIdx) -> &str {
        &self.idx_to_id[idx as usize]
    }

    /// Number of interned gene IDs.
    fn len(&self) -> usize {
        self.idx_to_id.len()
    }
}

// ===================================================================
// Duplicate-marking validation
// ===================================================================

/// Build the error message shown when no duplicate-flagged reads are found.
fn no_duplicates_error(mapped_count: u64, bam_path: &str) -> anyhow::Error {
    anyhow::anyhow!(
        "No duplicate-flagged reads found among {} mapped reads in '{}'.\n\
         \n\
         RustQC requires that BAM files have duplicates marked (SAM flag 0x400)\n\
         but NOT removed. None of the reads examined so far have the duplicate\n\
         flag set.\n\
         \n\
         Please run a duplicate-marking tool before using RustQC, for example:\n\
         \n\
           - Picard MarkDuplicates: picard MarkDuplicates I=input.bam O=marked.bam M=metrics.txt\n\
           - samblaster:            samtools view -h input.bam | samblaster | samtools view -bS - > marked.bam\n\
           - sambamba markdup:      sambamba markdup input.bam marked.bam\n\
         \n\
         If you are certain that duplicates are already marked, use --skip-dup-check to bypass this check.",
        mapped_count,
        bam_path
    )
}

/// Checks that an alignment file has duplicate-flagged reads (SAM flag 0x400).
///
/// A sequential scan meant to run before GTF parsing, so a file without
/// duplicate flags fails in seconds rather than after the whole counting pass.
/// It stops at the first duplicate-flagged read, which in a marked file is
/// usually among the first few hundred records; an unmarked file is read to
/// the end, because a marked file may have its first duplicate late. Reads
/// count only if `count_reads` would add them to `total_mapped`: mapped, not
/// supplementary, not QC-failed and, for paired-end libraries, paired. Files
/// with no such reads pass, as in `count_reads`.
///
/// # Arguments
///
/// * `bam_path` - Path to the alignment file (SAM/BAM/CRAM)
/// * `reference` - Optional reference FASTA (required for CRAM)
/// * `paired` - Whether the library is paired-end
/// * `threads` - Total threads; all but one decompress BGZF blocks
pub fn verify_duplicates_marked(
    bam_path: &str,
    reference: Option<&str>,
    paired: bool,
    threads: usize,
) -> Result<()> {
    let mut bam = bam::Reader::from_path(bam_path)
        .with_context(|| format!("Failed to open alignment file: {}", bam_path))?;
    if let Some(ref_path) = reference {
        bam.set_reference(ref_path)
            .with_context(|| format!("Failed to set reference FASTA: {}", ref_path))?;
    }
    bam.set_cram_tags(crate::rna::bam::CramTags::NONE);
    if threads > 1 {
        bam.set_threads(threads - 1)
            .context("Failed to set decompression threads")?;
    }
    let mut record = bam::Record::new();
    let mut mapped: u64 = 0;
    while let Some(result) = bam.read(&mut record) {
        result.with_context(|| format!("Error reading alignment record from '{}'", bam_path))?;
        let flags = record.flags();
        if flags & (BAM_FUNMAP | BAM_FSUPPLEMENTARY | BAM_FQCFAIL) != 0 {
            continue;
        }
        if paired && flags & BAM_FPAIRED == 0 {
            continue;
        }
        if flags & BAM_FDUP != 0 {
            return Ok(());
        }
        mapped += 1;
    }
    if mapped == 0 {
        return Ok(());
    }
    Err(no_duplicates_error(mapped, bam_path))
}

// ===================================================================
// BAM flag constants
// ===================================================================

use crate::rna::bam_flags::*;

/// Counts for a single gene across the four counting modes.
#[derive(Debug, Clone, Default)]
pub struct GeneCounts {
    /// Count with multimappers, with duplicates
    pub all_multi: u64,
    /// Count with multimappers, without duplicates (dups excluded)
    pub nodup_multi: u64,
    /// Count without multimappers, with duplicates
    pub all_unique: u64,
    /// Count without multimappers, without duplicates (dups excluded)
    pub nodup_unique: u64,

    // --- featureCounts per-read counting ---
    // featureCounts with `-p` (no `--countReadPairs`) processes each read
    // independently in single-end mode. These counters track per-read
    // assignments for featureCounts-compatible output.
    /// Per-read count: uniquely-mapped reads assigned to this gene (all reads
    /// including duplicates). Matches featureCounts' `-p` behaviour where each
    /// read is independently assigned.
    pub fc_reads: u64,
}

impl GeneCounts {
    /// Increment the appropriate counters for a fragment assigned to this gene.
    fn count_fragment(&mut self, is_dup: bool, is_multi: bool) {
        self.all_multi += 1;
        if !is_dup {
            self.nodup_multi += 1;
        }
        if !is_multi {
            self.all_unique += 1;
            if !is_dup {
                self.nodup_unique += 1;
            }
        }
    }
}

/// Merge gene hits from two mates into a combined list of best-scoring genes.
///
/// Each input is a sorted, deduplicated slice of gene indices that a read
/// overlaps. Each gene gets +1 per mate that overlaps it. Genes present in
/// both mates get score 2, genes in only one get score 1. Returns the gene(s)
/// with the highest combined score. This replaces a per-fragment `HashMap`
/// with a sorted-merge algorithm optimized for the common case of 0-2 gene
/// hits per mate.
fn merge_gene_hits(a: &[GeneIdx], b: &[GeneIdx]) -> Vec<GeneIdx> {
    // Fast paths for the common cases
    if a.is_empty() {
        return b.to_vec();
    }
    if b.is_empty() {
        return a.to_vec();
    }

    // Both non-empty: sorted merge to find genes in both mates (score 2)
    // vs genes in only one mate (score 1). Prefer genes in both.
    let mut both = Vec::new();
    let mut ai = 0;
    let mut bi = 0;
    while ai < a.len() && bi < b.len() {
        match a[ai].cmp(&b[bi]) {
            std::cmp::Ordering::Equal => {
                both.push(a[ai]);
                ai += 1;
                bi += 1;
            }
            std::cmp::Ordering::Less => ai += 1,
            std::cmp::Ordering::Greater => bi += 1,
        }
    }

    // If any gene was hit by both mates, return only those (score 2 > score 1)
    if !both.is_empty() {
        return both;
    }

    // No overlap: all genes have score 1, return the union
    let mut union = Vec::with_capacity(a.len() + b.len());
    ai = 0;
    bi = 0;
    while ai < a.len() && bi < b.len() {
        match a[ai].cmp(&b[bi]) {
            std::cmp::Ordering::Less => {
                union.push(a[ai]);
                ai += 1;
            }
            std::cmp::Ordering::Greater => {
                union.push(b[bi]);
                bi += 1;
            }
            std::cmp::Ordering::Equal => {
                // Should not happen (handled above), but be safe
                union.push(a[ai]);
                ai += 1;
                bi += 1;
            }
        }
    }
    union.extend_from_slice(&a[ai..]);
    union.extend_from_slice(&b[bi..]);
    union
}

/// Assign a fragment to a gene if exactly one gene was hit.
/// Returns true if the fragment was assigned to a gene.
fn assign_fragment_to_gene(
    gene_hits: &[GeneIdx],
    gene_counts: &mut [GeneCounts],
    is_dup: bool,
    is_multi: bool,
) -> bool {
    if gene_hits.len() == 1 {
        let idx = gene_hits[0] as usize;
        if idx < gene_counts.len() {
            gene_counts[idx].count_fragment(is_dup, is_multi);
            return true;
        }
    }
    false
}

/// Result of the counting step, including per-gene counts and assignment statistics.
///
/// Contains everything needed to produce both dupRadar outputs and
/// featureCounts-compatible output files, plus optional RSeQC accumulator results
/// collected during the same BAM pass.
#[derive(Debug)]
pub struct CountResult {
    /// Per-gene counts indexed by gene_id
    pub gene_counts: IndexMap<String, GeneCounts>,

    // --- dupRadar fragment-level assignment statistics ---
    /// Total reads/records seen in the BAM file
    pub stat_total_reads: u64,
    /// Fragments successfully assigned to exactly one gene
    pub stat_assigned: u64,
    /// Fragments overlapping multiple genes (ambiguous)
    pub stat_ambiguous: u64,
    /// Fragments overlapping no annotated gene
    pub stat_no_features: u64,
    /// Total fragments (single-end reads or paired-end pairs)
    pub stat_total_fragments: u64,
    /// Total mapped reads
    pub stat_total_mapped: u64,
    /// Total duplicate-flagged reads
    pub stat_total_dup: u64,
    /// Total multi-mapping (NH > 1) reads seen by the counting filters,
    /// independent of whether `-M` counted them.
    pub stat_total_multi: u64,
    /// Unmapped reads whose mate is mapped.
    ///
    /// RSubread's paired-end SAM pairer includes these singleton unmapped mates as
    /// extra orphan fragments because their HI tag (typically 0) does not match the
    /// mapped mate's HI tag (>=1). Those extra orphan fragments contribute to
    /// dupRadar's `N = sum(stat) - Unassigned_Unmapped` denominator.
    ///
    /// To match upstream dupRadar exactly, RustQC adds this count to the mapped
    /// fragment total when constructing the dupMatrix RPKM denominator.
    pub stat_singleton_unmapped_mates: u64,
    /// Records skipped in paired-end mode because they lack FLAG 0x1.
    ///
    /// They count in no featureCounts or dupRadar category, so a non-zero value
    /// usually means `--paired` was given for single-end data.
    pub stat_unpaired_skipped: u64,

    // --- featureCounts per-read statistics ---
    // featureCounts with `-p` (no `--countReadPairs`) counts each read
    // independently. These stats match that behaviour for compatible output.
    /// Per-read: reads assigned to exactly one gene (non-multimapped)
    pub fc_assigned: u64,
    /// Per-read: reads overlapping multiple genes (non-multimapped)
    pub fc_ambiguous: u64,
    /// Per-read: reads overlapping no gene (non-multimapped)
    pub fc_no_features: u64,
    /// Per-read: multimapping reads (NH > 1)
    pub fc_multimapping: u64,
    /// Per-read: unmapped reads
    pub fc_unmapped: u64,

    // --- featureCounts biotype-level per-read counts ---
    // Matches `featureCounts -g gene_biotype` behaviour where exons are grouped
    // by biotype. Indexed by biotype_idx; names stored separately.
    /// Per-biotype read counts (indexed by biotype_idx)
    pub biotype_reads: Vec<u64>,
    /// Biotype names corresponding to biotype_idx values
    pub biotype_names: Vec<String>,
    /// Total reads assigned at the biotype level
    pub fc_biotype_assigned: u64,
    /// Reads overlapping genes of multiple different biotypes
    pub fc_biotype_ambiguous: u64,
    /// Reads with no biotype hit (no gene overlap, or genes lack biotype attribute)
    pub fc_biotype_no_features: u64,

    // --- RSeQC results (collected during the same BAM pass) ---
    /// Accumulated RSeQC tool results, if RSeQC tools were enabled
    pub rseqc: Option<RseqcAccumulators>,
    /// Qualimap RNA-Seq QC results (if enabled).
    pub qualimap: Option<crate::rna::qualimap::QualimapResult>,
    /// Genome coverage for bigWig tracks (if enabled).
    pub genomecov: Option<crate::rna::bigwig::GenomeCovResult>,
}

/// featureCounts counting-mode options (`-M` / `-O`).
///
/// Only the featureCounts-compatible gene and biotype counts are affected;
/// dupRadar's duplication matrix keeps its own multimapper handling.
#[derive(Debug, Clone, Copy, Default)]
pub struct FeatureCountsOptions {
    /// `-M`: count every alignment of multi-mapping reads (NH > 1) instead of
    /// reporting them as `Unassigned_MultiMapping`.
    pub count_multi_mapping: bool,
    /// `-O`: assign a read to every meta-feature it overlaps instead of
    /// reporting it as `Unassigned_Ambiguity`.
    pub count_multi_overlapping: bool,
}

/// Metadata stored with each interval in the cache-oblivious interval tree.
#[derive(Debug, Clone, Copy, Default)]
struct IvMeta {
    /// Interned gene ID index (avoids String cloning in hot path)
    gene_idx: GeneIdx,
    /// Strand of the exon ('+', '-', or '.')
    strand: char,
}

/// Per-chromosome interval index backed by a cache-oblivious interval tree
/// (coitrees). Provides very fast overlap queries on sorted genomic intervals.
type ChromIndex = COITree<IvMeta, u32>;

/// Build a spatial index from gene annotations for fast overlap queries.
///
/// Constructs a `COITree` per chromosome from exon intervals. Uses the
/// interner to store compact gene ID indices as interval metadata,
/// avoiding per-exon String cloning.
fn build_index(
    genes: &IndexMap<String, Gene>,
    interner: &GeneIdInterner,
) -> FxHashMap<String, ChromIndex> {
    let mut chrom_intervals: HashMap<String, Vec<Interval<IvMeta>>> = HashMap::new();

    for gene in genes.values() {
        // Look up the interned gene index once per gene
        let gene_idx = interner
            .get(&gene.gene_id)
            .expect("gene must be in interner"); // safe: interner built from same gene map

        // Add each exon as an interval (featureCounts assigns reads at exon level)
        for exon in &gene.exons {
            // Convert from 1-based inclusive GTF to 0-based half-open, then
            // to coitrees' end-inclusive coordinates: [start-1, end-1].
            let iv = Interval::new(
                (exon.start - 1) as i32,
                (exon.end - 1) as i32,
                IvMeta {
                    gene_idx,
                    strand: exon.strand,
                },
            );
            chrom_intervals
                .entry(exon.chrom.clone())
                .or_default()
                .push(iv);
        }
    }

    chrom_intervals
        .into_iter()
        .map(|(chrom, intervals)| (chrom, COITree::new(&intervals)))
        .collect()
}

/// Determine if a read's strand matches the expected gene strand,
/// given the library strandedness.
///
/// # Arguments
/// * `read_reverse` - Whether the read is mapped to the reverse strand
/// * `is_read1` - Whether this is the first read in a pair (for paired-end)
/// * `paired` - Whether the library is paired-end
/// * `gene_strand` - The strand of the gene ('+' or '-')
/// * `stranded` - Library strandedness
fn strand_matches(
    read_reverse: bool,
    is_read1: bool,
    paired: bool,
    gene_strand: char,
    stranded: Strandedness,
) -> bool {
    if stranded == Strandedness::Unstranded || gene_strand == '.' {
        return true; // Unstranded: everything matches
    }

    // Determine the "effective" strand of the read
    // For paired-end: read1 maps to the transcript strand, read2 maps to the opposite
    // For single-end: the read maps directly
    let read_on_plus = !read_reverse;

    let effective_plus = if paired {
        if is_read1 {
            read_on_plus
        } else {
            !read_on_plus // Read2 is the complement
        }
    } else {
        read_on_plus
    };

    match stranded {
        Strandedness::Forward => {
            // Forward stranded: read (or read1) aligns to the same strand as the gene
            (effective_plus && gene_strand == '+') || (!effective_plus && gene_strand == '-')
        }
        Strandedness::Reverse => {
            // Reverse stranded: read (or read1) aligns to the opposite strand of the gene
            (!effective_plus && gene_strand == '+') || (effective_plus && gene_strand == '-')
        }
        Strandedness::Unstranded => true,
    }
}

/// Extract aligned (match) blocks from a CIGAR string into a reusable buffer.
///
/// Walks the CIGAR operations and appends genomic intervals for each
/// M/=/X operation to the provided buffer (which is cleared first).
/// N (intron skip) and D (deletion) operations advance the reference
/// position without producing an aligned block.
/// This ensures spliced reads don't falsely overlap with genes in introns.
///
/// # Arguments
/// * `start` - The reference start position of the read
/// * `cigar` - The CIGAR string view from the alignment record
/// * `blocks` - Reusable buffer for aligned blocks (cleared before use)
fn cigar_to_aligned_blocks(
    start: u64,
    cigar: &crate::rna::bam::record::CigarStringView,
    blocks: &mut Vec<(u64, u64)>,
) {
    use crate::rna::bam::record::Cigar;
    blocks.clear();
    let mut ref_pos = start;

    for op in cigar.iter() {
        match op {
            // Alignment match (M), sequence match (=), sequence mismatch (X):
            // These consume both reference and query bases. They represent
            // actual aligned segments.
            // A zero-length block (`0M`) covers no base: skip it.
            Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) => {
                let len = *len as u64;
                if len > 0 {
                    blocks.push((ref_pos, ref_pos + len));
                }
                ref_pos += len;
            }
            // Reference skip (N): intron in RNA-seq. Advances reference only.
            // Deletion (D): deletion from reference. Advances reference only.
            Cigar::RefSkip(len) | Cigar::Del(len) => {
                ref_pos += *len as u64;
            }
            // Insertion (I), soft clip (S), hard clip (H), padding (P):
            // These do not advance the reference position.
            Cigar::Ins(_) | Cigar::SoftClip(_) | Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
}

/// Metadata collected per read for paired-end mate buffering.
/// When counting paired-end fragments, we need to see both mates to
/// properly determine gene overlap (featureCounts checks both mates
/// independently). This struct stores the information we need from each mate.
#[derive(Debug)]
struct MateInfo {
    /// Interned gene ID indices this mate overlaps (after strand filtering, deduplicated)
    gene_hits: Vec<GeneIdx>,
    /// Whether this read is a PCR/optical duplicate
    is_dup: bool,
    /// Whether this read is a multimapper (NH > 1; never set for unmapped reads)
    is_multi: bool,
    /// Whether this read is unmapped (FLAG 0x4)
    is_unmapped: bool,
    /// Whether its mate is unmapped (FLAG 0x8)
    mate_unmapped: bool,
}

/// Key for the mate buffer, matching featureCounts' `SAM_pairer_get_read_full_name()`.
///
/// featureCounts pairs mates using: (read_name, r1_refID, r1_pos, r2_refID, r2_pos, HI_tag).
/// R1/R2 roles are determined by the FLAG 0x40 bit (BAM_FREAD1), so both mates of the
/// same alignment pair always compute an identical key. The HI (Hit Index) tag disambiguates
/// multiple alignment pairs of the same multi-mapped read. The name stops at its first
/// `/`, an unmapped read's own position is (-1, 0) and so is its mate's when FLAG 0x8 is
/// set. Any two records with the same key are paired, whatever their direction
/// (`SAM_pairer_do_read_test`: one orphan slot per key).
///
/// We use a u64 hash of the read name instead of the full `Vec<u8>` to avoid per-read
/// heap allocations. Collisions are astronomically unlikely given the compound key
/// includes tid, pos, and hi_tag alongside the hash.
type MateBufferKey = (u64, i32, i64, i32, i64, i32);

/// Hash a read name (byte slice) into a u64 using FNV-1a.
/// This avoids allocating a `Vec<u8>` for every read in paired-end mode.
#[inline(always)]
fn hash_qname(qname: &[u8]) -> u64 {
    crate::io::fnv1a(qname)
}

/// Detects input that is not coordinate-sorted: a mapped read starting
/// before the previous one on its reference, or a reference coming back after
/// another one. TIN, geneBody_coverage and bigWig give wrong numbers then.
#[derive(Debug, Default)]
struct SortCheck {
    tid: Option<i32>,
    pos: i64,
    done_tids: FxHashSet<i32>,
    unsorted: bool,
}

impl SortCheck {
    /// Check `record`, which comes before any accumulator sees it, and on the
    /// first one out of order tell the accumulators that need sorted input.
    #[inline]
    fn check(
        &mut self,
        record: &bam::Record,
        genomecov: Option<&mut GenomeCovAccum>,
        rseqc: Option<&mut RseqcAccumulators>,
    ) {
        if self.unsorted || record.is_unmapped() || record.tid() < 0 {
            return;
        }
        let (tid, pos) = (record.tid(), record.pos());
        if self.tid != Some(tid) {
            if let Some(prev) = self.tid.replace(tid) {
                self.done_tids.insert(prev);
            }
            self.unsorted = self.done_tids.contains(&tid);
        } else {
            self.unsorted = pos < self.pos;
        }
        self.pos = pos;
        if self.unsorted {
            if let Some(gc) = genomecov {
                gc.mark_unsorted();
            }
            if let Some(rseqc) = rseqc {
                rseqc.unsorted = true;
            }
        }
    }
}

/// Accumulated results from processing a batch of chromosomes.
/// Each parallel worker produces one of these, which are then merged.
#[derive(Debug)]
struct ChromResult {
    /// Per-gene counts (flat vec indexed by GeneIdx)
    gene_counts: Vec<GeneCounts>,
    /// Unmatched mates left over from this chromosome batch
    unmatched_mates: FxHashMap<MateBufferKey, MateInfo>,
    /// Records whose mate key can occur in more than one chromosome batch.
    cross_chromosome_mates: Vec<(i32, MateBufferKey, MateInfo)>,
    /// Total reads seen (all reads, including skipped)
    total_reads: u64,
    /// Total mapped reads (after filtering)
    total_mapped: u64,
    /// Total duplicate reads
    total_dup: u64,
    /// Unmapped reads whose mate is mapped (singleton unmapped mates).
    singleton_unmapped_mates: u64,
    /// Records skipped in paired-end mode because they lack FLAG 0x1.
    unpaired_skipped: u64,
    /// Total multimapping reads
    total_multi: u64,
    /// Total fragments (single-end reads or paired-end pairs)
    total_fragments: u64,
    /// Fragments assigned to exactly one gene
    stat_assigned: u64,
    /// Fragments overlapping multiple genes
    stat_ambiguous: u64,
    /// Fragments overlapping no annotated gene
    stat_no_features: u64,
    /// Mapped reads/fragments per counting mode (for N calculation)
    n_multi_dup: u64,
    n_multi_nodup: u64,
    n_unique_dup: u64,
    n_unique_nodup: u64,

    // --- featureCounts per-read statistics ---
    // Each read is independently assessed (no mate-pair merging),
    // matching featureCounts' behaviour with `-p` (no `--countReadPairs`).
    fc_assigned: u64,
    fc_ambiguous: u64,
    fc_no_features: u64,
    fc_multimapping: u64,
    fc_unmapped: u64,

    // --- featureCounts biotype-level per-read statistics ---
    // Matches `featureCounts -g gene_biotype` behaviour: exons are grouped
    // by their biotype, so reads overlapping multiple genes of the SAME
    // biotype are assigned (not ambiguous). Indexed by biotype_idx.
    biotype_reads: Vec<u64>,
    /// Total reads assigned at the biotype level (biotype-level fc_assigned)
    fc_biotype_assigned: u64,
    /// Reads overlapping genes of multiple different biotypes
    fc_biotype_ambiguous: u64,
    /// Reads with no biotype hit (no gene overlap, or genes lack biotype attribute)
    fc_biotype_no_features: u64,

    /// Qualimap RNA-Seq QC accumulator (if enabled).
    qualimap: Option<QualimapAccum>,

    /// Genome coverage accumulator for bigWig tracks (if enabled).
    genomecov: Option<GenomeCovAccum>,
}

impl ChromResult {
    /// Create a new empty result with the given number of genes and biotypes.
    fn new(num_genes: usize, num_biotypes: usize) -> Self {
        ChromResult {
            gene_counts: vec![GeneCounts::default(); num_genes],
            unmatched_mates: FxHashMap::default(),
            cross_chromosome_mates: Vec::new(),
            total_reads: 0,
            total_mapped: 0,
            total_dup: 0,
            singleton_unmapped_mates: 0,
            unpaired_skipped: 0,
            total_multi: 0,
            total_fragments: 0,
            stat_assigned: 0,
            stat_ambiguous: 0,
            stat_no_features: 0,
            n_multi_dup: 0,
            n_multi_nodup: 0,
            n_unique_dup: 0,
            n_unique_nodup: 0,
            fc_assigned: 0,
            fc_ambiguous: 0,
            fc_no_features: 0,
            fc_multimapping: 0,
            fc_unmapped: 0,
            biotype_reads: vec![0u64; num_biotypes],
            fc_biotype_assigned: 0,
            fc_biotype_ambiguous: 0,
            fc_biotype_no_features: 0,
            qualimap: None,
            genomecov: None,
        }
    }

    /// Pair by key, keeping one waiting record per key. Known gap with Rsubread's pairing order: see
    /// "Output equivalence" in docs/src/content/docs/rna/featurecounts.mdx.
    fn pair_or_buffer(&mut self, key: MateBufferKey, info: MateInfo) {
        if let Some(earlier) = self.unmatched_mates.remove(&key) {
            self.count_pair(&earlier, &info);
        } else {
            self.unmatched_mates.insert(key, info);
        }
    }

    /// Count cross-chromosome records in the order of a sequential BAM read.
    fn finish_cross_chromosome_pairs(&mut self) {
        let mut records = std::mem::take(&mut self.cross_chromosome_mates);
        // Stable sort preserves the original record order within each chromosome.
        records.sort_by_key(|(tid, _, _)| *tid);
        for (_, key, info) in records {
            self.pair_or_buffer(key, info);
        }
    }

    /// Pair the cross-chromosome records, then count each record that found no mate
    /// as a fragment of its own.
    fn finish_pairing(&mut self) {
        self.finish_cross_chromosome_pairs();
        for orphan in std::mem::take(&mut self.unmatched_mates).into_values() {
            self.count_orphan(&orphan);
        }
    }

    /// Count a paired-end fragment whose two records have been matched: the
    /// buffered `earlier` one and the `later` one that found it.
    ///
    /// Rsubread's `process_line_buffer` gets the later record first. The
    /// fragment is `Unassigned_Unmapped` (left out of dupRadar's N) only if
    /// that record is unmapped with an unmapped mate. Otherwise it skips the
    /// whole fragment as a duplicate (`ignoreDup`) or a multi-mapper (no
    /// `countMultiMappingReads`) if *either* record has the 0x400 flag (even
    /// an unmapped one) or, mapped, NH > 1. So the fragment flags are the OR
    /// of the two records.
    fn count_pair(&mut self, earlier: &MateInfo, later: &MateInfo) {
        if later.is_unmapped && later.mate_unmapped {
            return;
        }
        let frag_is_dup = earlier.is_dup || later.is_dup;
        let frag_is_multi = earlier.is_multi || later.is_multi;

        self.total_fragments += 1;
        self.n_multi_dup += 1;
        self.n_unique_dup += 1;
        if !frag_is_dup {
            self.n_multi_nodup += 1;
            self.n_unique_nodup += 1;
        }

        // featureCounts union-with-both-end-preference voting: each gene
        // gets +1 per mate that overlaps it (max 2).  Genes hit by both
        // mates (score 2) beat genes hit by only one (score 1).  If
        // multiple genes tie at the highest score the fragment is
        // ambiguous.  This matches Rsubread::featureCounts behaviour.
        let combined_genes = merge_gene_hits(&earlier.gene_hits, &later.gene_hits);
        if combined_genes.is_empty() {
            self.stat_no_features += 1;
        } else if combined_genes.len() > 1 {
            self.stat_ambiguous += 1;
        } else if assign_fragment_to_gene(
            &combined_genes,
            &mut self.gene_counts,
            frag_is_dup,
            frag_is_multi,
        ) {
            self.stat_assigned += 1;
        }
    }

    /// Count a paired-end record that never found its mate. Rsubread counts
    /// it as a fragment of its own (`requireBothEndsMapped = FALSE`); the
    /// missing end is an empty, mapped or unmapped, read.
    fn count_orphan(&mut self, read: &MateInfo) {
        if read.is_unmapped && read.mate_unmapped {
            return;
        }
        self.total_fragments += 1;
        self.n_multi_dup += 1;
        self.n_unique_dup += 1;
        if !read.is_dup {
            self.n_multi_nodup += 1;
            self.n_unique_nodup += 1;
        }
        if read.gene_hits.is_empty() {
            self.stat_no_features += 1;
        } else if read.gene_hits.len() > 1 {
            self.stat_ambiguous += 1;
        } else if assign_fragment_to_gene(
            &read.gene_hits,
            &mut self.gene_counts,
            read.is_dup,
            read.is_multi,
        ) {
            self.stat_assigned += 1;
        }
    }

    /// Merge another ChromResult into this one (additive).
    fn merge(&mut self, other: ChromResult) {
        for (i, counts) in other.gene_counts.into_iter().enumerate() {
            self.gene_counts[i].all_multi += counts.all_multi;
            self.gene_counts[i].nodup_multi += counts.nodup_multi;
            self.gene_counts[i].all_unique += counts.all_unique;
            self.gene_counts[i].nodup_unique += counts.nodup_unique;
            self.gene_counts[i].fc_reads += counts.fc_reads;
        }
        // A same-chromosome key belongs to exactly one worker.
        self.unmatched_mates.extend(other.unmatched_mates);
        self.cross_chromosome_mates
            .extend(other.cross_chromosome_mates);
        self.total_reads += other.total_reads;
        self.total_mapped += other.total_mapped;
        self.total_dup += other.total_dup;
        self.singleton_unmapped_mates += other.singleton_unmapped_mates;
        self.unpaired_skipped += other.unpaired_skipped;
        self.total_multi += other.total_multi;
        self.total_fragments += other.total_fragments;
        self.stat_assigned += other.stat_assigned;
        self.stat_ambiguous += other.stat_ambiguous;
        self.stat_no_features += other.stat_no_features;
        self.n_multi_dup += other.n_multi_dup;
        self.n_multi_nodup += other.n_multi_nodup;
        self.n_unique_dup += other.n_unique_dup;
        self.n_unique_nodup += other.n_unique_nodup;
        self.fc_assigned += other.fc_assigned;
        self.fc_ambiguous += other.fc_ambiguous;
        self.fc_no_features += other.fc_no_features;
        self.fc_multimapping += other.fc_multimapping;
        self.fc_unmapped += other.fc_unmapped;
        // Merge biotype-level counts
        for (i, &count) in other.biotype_reads.iter().enumerate() {
            self.biotype_reads[i] += count;
        }
        self.fc_biotype_assigned += other.fc_biotype_assigned;
        self.fc_biotype_ambiguous += other.fc_biotype_ambiguous;
        self.fc_biotype_no_features += other.fc_biotype_no_features;
        // Merge Qualimap accumulator
        if let Some(other_qm) = other.qualimap {
            if let Some(ref mut self_qm) = self.qualimap {
                self_qm.merge(other_qm);
            } else {
                self.qualimap = Some(other_qm);
            }
        }
        // Merge genome coverage accumulators
        if let Some(other_gc) = other.genomecov {
            if let Some(ref mut self_gc) = self.genomecov {
                self_gc.merge(other_gc);
            } else {
                self.genomecov = Some(other_gc);
            }
        }
    }
}

/// Per-read featureCounts classification.
///
/// featureCounts with `-p` (no `--countReadPairs`) processes each read
/// independently. Multi-mapped reads (NH > 1) are categorised as
/// Unassigned_MultiMapping and excluded from gene assignment.
/// When multiple genes are hit, the read is Unassigned_Ambiguity
/// (matching default featureCounts `-g gene_id` behaviour where each
/// gene is its own meta-feature).
///
/// With `-M` multi-mapping reads are classified like any other read; with `-O`
/// a read hitting several genes is Assigned once and counted for every gene.
fn classify_read_fc(
    is_multi: bool,
    gene_hits: &[GeneIdx],
    options: FeatureCountsOptions,
    result: &mut ChromResult,
) {
    if is_multi && !options.count_multi_mapping {
        result.fc_multimapping += 1;
    } else if gene_hits.is_empty() {
        result.fc_no_features += 1;
    } else if gene_hits.len() == 1 {
        result.fc_assigned += 1;
        let idx = gene_hits[0] as usize;
        if idx < result.gene_counts.len() {
            result.gene_counts[idx].fc_reads += 1;
        }
    } else if options.count_multi_overlapping {
        // featureCounts -O: Assigned once, counted for every overlapping gene
        result.fc_assigned += 1;
        for &gidx in gene_hits {
            let idx = gidx as usize;
            if idx < result.gene_counts.len() {
                result.gene_counts[idx].fc_reads += 1;
            }
        }
    } else {
        // Multiple gene hits → Ambiguous (default featureCounts behaviour)
        result.fc_ambiguous += 1;
    }
}

/// Per-read biotype-level featureCounts classification.
///
/// Matches `featureCounts -g gene_biotype` behaviour: exons from all genes
/// sharing the same biotype are grouped into a single meta-feature. A read
/// overlapping two different genes of the SAME biotype is therefore Assigned
/// (not ambiguous), because it maps to a single biotype meta-feature.
///
/// Genes lacking the biotype attribute are each treated as their own distinct
/// meta-feature, matching featureCounts' placeholder behaviour (LINE_XXXXXXX).
/// This means a read overlapping one known-biotype gene and one unknown-biotype
/// gene is Ambiguous (two distinct meta-features), and a read overlapping two
/// unknown-biotype genes is also Ambiguous (each gene is a separate placeholder).
///
/// `gene_to_biotype` maps each gene_idx to a biotype_idx (u16::MAX = unknown).
/// `biotype_hits_buf` is a reusable scratch buffer to avoid per-call allocation.
fn classify_read_fc_biotype(
    is_multi: bool,
    gene_hits: &[GeneIdx],
    gene_to_biotype: &[u16],
    biotype_hits_buf: &mut Vec<u16>,
    options: FeatureCountsOptions,
    result: &mut ChromResult,
) {
    // Multi-mapped reads are excluded from biotype counting (same as
    // gene-level) unless -M is in effect
    if is_multi && !options.count_multi_mapping {
        return;
    }
    if gene_hits.is_empty() {
        // No gene overlap → NoFeatures at biotype level too
        result.fc_biotype_no_features += 1;
        return;
    }
    // Map gene_hits to unique biotype hits, counting genes without the
    // attribute separately. featureCounts gives each such gene its own
    // placeholder meta-feature, so each counts as a distinct hit.
    biotype_hits_buf.clear();
    let mut unknown_gene_count: u32 = 0;
    for &gidx in gene_hits {
        let bidx = gene_to_biotype[gidx as usize];
        if bidx != u16::MAX {
            biotype_hits_buf.push(bidx);
        } else {
            unknown_gene_count += 1;
        }
    }
    biotype_hits_buf.sort_unstable();
    biotype_hits_buf.dedup();

    let total_meta_features = biotype_hits_buf.len() as u32 + unknown_gene_count;

    if total_meta_features == 1 {
        if let Some(&bidx) = biotype_hits_buf.first() {
            // Single known biotype → Assigned and tracked in biotype counts
            let idx = bidx as usize;
            if idx < result.biotype_reads.len() {
                result.biotype_reads[idx] += 1;
                result.fc_biotype_assigned += 1;
            }
        } else {
            // Single unknown-biotype gene → Assigned (to its placeholder
            // meta-feature), but not tracked in named biotype counts
            result.fc_biotype_assigned += 1;
        }
    } else if options.count_multi_overlapping {
        // featureCounts -O: Assigned once, counted for every overlapping
        // biotype meta-feature (unknown-biotype placeholders are not tracked)
        result.fc_biotype_assigned += 1;
        for &bidx in biotype_hits_buf.iter() {
            let idx = bidx as usize;
            if idx < result.biotype_reads.len() {
                result.biotype_reads[idx] += 1;
            }
        }
    } else {
        // Multiple distinct meta-features → Ambiguous at biotype level
        result.fc_biotype_ambiguous += 1;
    }
}

// ===================================================================
// Shared per-record counting logic
// ===================================================================

/// Process a single BAM record for featureCounts-style counting.
///
/// Handles flag filtering, multimapper detection, gene overlap, single-end
/// counting, and paired-end mate buffering. This is the core counting logic
/// shared by both the parallel (indexed) and sequential (streaming) paths.
#[inline]
#[allow(clippy::too_many_arguments)]
fn process_counting_record(
    record: &bam::Record,
    result: &mut ChromResult,
    index: &FxHashMap<String, ChromIndex>,
    chrom: &str,
    stranded: Strandedness,
    paired: bool,
    gene_to_biotype: &[u16],
    fc_options: FeatureCountsOptions,
    aligned_blocks_buf: &mut Vec<(u64, u64)>,
    gene_hits: &mut Vec<GeneIdx>,
    biotype_hits_buf: &mut Vec<u16>,
    parallel: bool,
) {
    let flags = record.flags();
    let is_unmapped = flags & BAM_FUNMAP != 0;

    if is_unmapped {
        result.fc_unmapped += 1;
        // Single-end: Unassigned_Unmapped. Paired-end: an unmapped read placed
        // next to its mate still goes through the pairer below; reads in the
        // unplaced segment are only counted.
        if !paired || record.tid() < 0 {
            if paired && flags & BAM_FMUNMAP == 0 {
                result.singleton_unmapped_mates += 1;
            }
            return;
        }
    }

    // For paired-end data, must actually be a paired read
    if paired && flags & BAM_FPAIRED == 0 {
        result.unpaired_skipped += 1;
        return;
    }

    // Subread featureCounts and Rsubread (dupRadar) count secondary,
    // supplementary and QC-failed alignments like any other record:
    // readSummary.c has no filter on FLAG 0x800 or 0x200, and 0x100 only with
    // --primary. Multi-mapping is NH > 1 alone. The library totals below keep
    // to primary-or-secondary, QC-passed alignments.
    let is_dup = flags & BAM_FDUP != 0;
    let is_multi =
        !is_unmapped && crate::rna::bam_flags::get_aux_int(record, b"NH").is_some_and(|nh| nh > 1);
    if !is_unmapped && flags & (BAM_FSUPPLEMENTARY | BAM_FQCFAIL) == 0 {
        result.total_mapped += 1;
        if is_dup {
            result.total_dup += 1;
        }
        if is_multi {
            result.total_multi += 1;
        }
    }

    let is_reverse = flags & BAM_FREVERSE != 0;
    let is_read1 = flags & BAM_FREAD1 != 0;

    // Find gene overlaps using CIGAR-aware aligned blocks
    gene_hits.clear();
    if !is_unmapped {
        // A record flagged as mapped but without a position (possible in BAM)
        // overlaps no gene.
        if let (Some(chrom_idx), Ok(start)) = (index.get(chrom), u64::try_from(record.pos())) {
            cigar_to_aligned_blocks(start, &record.cigar(), aligned_blocks_buf);

            for &(block_start, block_end) in aligned_blocks_buf.iter() {
                chrom_idx.query(block_start as i32, (block_end - 1) as i32, |node| {
                    let meta = node.metadata;
                    if strand_matches(is_reverse, is_read1, paired, meta.strand, stranded) {
                        gene_hits.push(meta.gene_idx);
                    }
                });
            }
            gene_hits.sort_unstable();
            gene_hits.dedup();
        }

        // --- Per-read featureCounts counting (independent of mate pairing) ---
        classify_read_fc(is_multi, gene_hits, fc_options, result);
        classify_read_fc_biotype(
            is_multi,
            gene_hits,
            gene_to_biotype,
            biotype_hits_buf,
            fc_options,
            result,
        );
    }

    // --- Single-end counting ---
    if !paired {
        result.n_multi_dup += 1;
        result.n_unique_dup += 1;
        if !is_dup {
            result.n_multi_nodup += 1;
            result.n_unique_nodup += 1;
        }
        result.total_fragments += 1;

        if gene_hits.is_empty() {
            result.stat_no_features += 1;
        } else if gene_hits.len() > 1 {
            result.stat_ambiguous += 1;
        } else if assign_fragment_to_gene(gene_hits, &mut result.gene_counts, is_dup, is_multi) {
            result.stat_assigned += 1;
        }
        return;
    }

    // --- Paired-end counting: pair records as featureCounts' pairer does ---
    let qname = record.qname();
    let name = &qname[..qname.iter().position(|&c| c == b'/').unwrap_or(qname.len())];
    let qname_hash = hash_qname(name);
    let mate_unmapped = flags & BAM_FMUNMAP != 0;
    let (own_tid, own_pos) = if is_unmapped {
        (-1, 0)
    } else {
        (record.tid(), record.pos())
    };
    let (mate_tid, mate_pos_val) = if mate_unmapped {
        (-1, 0)
    } else {
        (record.mtid(), record.mpos())
    };

    let hi_tag: i32 = crate::rna::bam_flags::get_aux_int(record, b"HI").map_or(-1, |v| v as i32);

    let buffer_key: MateBufferKey = if is_read1 {
        (qname_hash, own_tid, own_pos, mate_tid, mate_pos_val, hi_tag)
    } else {
        (qname_hash, mate_tid, mate_pos_val, own_tid, own_pos, hi_tag)
    };

    let info = MateInfo {
        // Take ownership of gene_hits instead of cloning (it's cleared at loop start)
        gene_hits: std::mem::take(gene_hits),
        is_dup,
        is_multi,
        is_unmapped,
        mate_unmapped,
    };
    // RNEXT is where the mate record sits, even when it is unmapped (`mate_tid`
    // is then -1). RNEXT `*`: the mate is unplaced and never reaches the pairer.
    let rnext = record.mtid();
    if parallel && rnext >= 0 && rnext != record.tid() {
        // Pairing in each worker could consume two records that should have
        // been matched to records from another chromosome first.
        result
            .cross_chromosome_mates
            .push((record.tid(), buffer_key, info));
    } else {
        result.pair_or_buffer(buffer_key, info);
    }
}

/// Process a batch of chromosomes from an alignment file, counting reads against gene annotations.
///
/// Opens its own indexed reader and seeks to each chromosome in the batch.
/// Returns accumulated results for all chromosomes in the batch, plus optional
/// RSeQC accumulator results collected during the same pass.
#[allow(clippy::too_many_arguments)]
fn process_chromosome_batch(
    bam_path: &str,
    tids: &[u32],
    tid_to_name: &[String],
    index: &FxHashMap<String, ChromIndex>,
    num_genes: usize,
    stranded: Strandedness,
    paired: bool,
    chrom_mapping: &HashMap<String, String>,
    chrom_prefix: Option<&str>,
    global_read_counter: &AtomicU64,
    reference: Option<&str>,
    count_genes: bool,
    rseqc_config: Option<&RseqcConfig>,
    rseqc_annotations: Option<&RseqcAnnotations>,
    htslib_threads: usize,
    qualimap_index: Option<&crate::rna::qualimap::QualimapIndex>,
    bigwig: Option<&crate::config::BigwigConfig>,
    tid_to_len: &[u64],
    cram_tags: bam::CramTags,
    gene_to_biotype: &[u16],
    num_biotypes: usize,
    fc_options: FeatureCountsOptions,
    progress: Option<&ProgressBar>,
    sweep_unmapped: bool,
) -> Result<(ChromResult, Option<RseqcAccumulators>)> {
    let mut result = ChromResult::new(num_genes, num_biotypes);
    if qualimap_index.is_some() {
        result.qualimap = Some(crate::rna::qualimap::QualimapAccum::new(stranded));
    }
    result.genomecov = bigwig.map(|cfg| GenomeCovAccum::new(cfg, stranded));
    let mut rseqc_accums = rseqc_config.map(|cfg| RseqcAccumulators::new(cfg, rseqc_annotations));

    // Pre-compute resolved chromosome names per TID (apply prefix/mapping once,
    // not on every read). Used by both featureCounts counting and RSeQC tools.
    let tid_to_gtf_chrom = gtf_chrom_names(tid_to_name, chrom_mapping, chrom_prefix);
    let tid_to_rseqc_chrom = &tid_to_gtf_chrom;
    let tid_to_rseqc_chrom_upper: Vec<String> =
        tid_to_gtf_chrom.iter().map(|s| s.to_uppercase()).collect();
    // BAM reference names, uppercased: junction_annotation writes these (as RSeQC does).
    let tid_to_bam_chrom_upper: Vec<String> =
        tid_to_name.iter().map(|s| s.to_uppercase()).collect();

    // Open an indexed reader for this thread (supports BAM with .bai/.csi and CRAM with .crai)
    let mut bam = bam::IndexedReader::from_path(bam_path)
        .with_context(|| format!("Failed to open indexed alignment file: {}", bam_path))?;
    if let Some(ref_path) = reference {
        bam.set_reference(ref_path)
            .with_context(|| format!("Failed to set reference FASTA: {}", ref_path))?;
    }
    bam.set_cram_tags(cram_tags);
    if htslib_threads > 0 {
        bam.set_threads(htslib_threads)
            .context("Failed to set htslib decompression threads")?;
    }

    // Reusable buffers
    let mut aligned_blocks_buf: Vec<(u64, u64)> = Vec::new();
    let mut gene_hits: Vec<GeneIdx> = Vec::new();
    let mut biotype_hits_buf: Vec<u16> = Vec::new();
    let mut record = bam::Record::new();
    let mut sort_check = SortCheck::default();

    for &tid in tids {
        // Seek to this chromosome
        bam.fetch(tid)
            .with_context(|| format!("Failed to seek to tid {}", tid))?;

        while let Some(read_result) = bam.read(&mut record) {
            read_result.context("Error reading alignment record")?;
            result.total_reads += 1;

            // Periodic progress update (approximate, using atomic counter)
            let prev = global_read_counter.fetch_add(1, Ordering::Relaxed);
            if (prev + 1).is_multiple_of(500_000) {
                if let Some(pb) = progress {
                    pb.set_message(format!("{} reads processed", format_count(prev + 1)));
                }
            }

            sort_check.check(&record, result.genomecov.as_mut(), rseqc_accums.as_mut());

            // --- RSeQC per-read dispatch (before counting filters) ---
            // RSeQC tools apply their own filter logic internally.
            // bam_stat and read_duplication need to see records that
            // counting.rs filters out (QC-fail, secondary, etc.).
            if let (Some(ref mut accums), Some(annots), Some(cfg)) =
                (&mut rseqc_accums, rseqc_annotations, rseqc_config)
            {
                let rec_tid = record.tid();
                let (chrom, chrom_upper, bam_chrom_upper) =
                    if rec_tid >= 0 && (rec_tid as usize) < tid_to_rseqc_chrom.len() {
                        (
                            tid_to_rseqc_chrom[rec_tid as usize].as_str(),
                            tid_to_rseqc_chrom_upper[rec_tid as usize].as_str(),
                            tid_to_bam_chrom_upper[rec_tid as usize].as_str(),
                        )
                    } else {
                        ("", "", "")
                    };
                accums.process_read(&record, chrom, chrom_upper, bam_chrom_upper, annots, cfg);
            }

            // --- Qualimap per-read dispatch (before counting filters) ---
            // Qualimap accumulator handles its own filtering (unmapped, secondary,
            // QC-fail, supplementary, NH>1) and uses enclosure-based gene assignment.
            if let (Some(ref mut qm), Some(qm_index)) = (&mut result.qualimap, qualimap_index) {
                let tid = record.tid();
                if tid >= 0 && (tid as usize) < tid_to_gtf_chrom.len() {
                    let qm_chrom = &tid_to_gtf_chrom[tid as usize];
                    qm.process_read(&record, qm_chrom, qm_index);
                }
            }

            // --- bigWig genome coverage (bedtools genomecov equivalent) ---
            if let Some(ref mut gc) = result.genomecov {
                let tid = record.tid();
                if let Some(&len) = usize::try_from(tid).ok().and_then(|t| tid_to_len.get(t)) {
                    gc.process_read(&record, tid as u32, len);
                }
            }

            if !count_genes {
                continue;
            }

            // Resolve chromosome for gene counting
            let rec_tid = record.tid();
            let chrom = if rec_tid >= 0 && (rec_tid as usize) < tid_to_gtf_chrom.len() {
                tid_to_gtf_chrom[rec_tid as usize].as_str()
            } else {
                ""
            };

            process_counting_record(
                &record,
                &mut result,
                index,
                chrom,
                stranded,
                paired,
                gene_to_biotype,
                fc_options,
                &mut aligned_blocks_buf,
                &mut gene_hits,
                &mut biotype_hits_buf,
                true,
            );
        }
    }

    if sweep_unmapped {
        bam.fetch(FetchDefinition::Unmapped)
            .context("Failed to seek to unmapped segment")?;
        let unmapped_count = sweep_unmapped_reads(
            &mut bam,
            &mut result,
            &mut rseqc_accums,
            rseqc_annotations,
            rseqc_config,
            qualimap_index,
            &tid_to_gtf_chrom,
            paired,
        )?;
        if unmapped_count > 0 {
            debug!(
                "Parallel unmapped sweep: processed {} unmapped reads",
                unmapped_count
            );
        }
    }

    if let Some(ref mut gc) = result.genomecov {
        gc.finish();
    }

    Ok((result, rseqc_accums))
}

/// Read the unmapped segment at the end of an indexed file (records with no
/// reference, which `fetch(tid)` never visits), so bam_stat totals,
/// fc_unmapped and the RSeQC and Qualimap accumulators see every record.
/// Returns the number of records read.
#[allow(clippy::too_many_arguments)]
fn sweep_unmapped_reads(
    bam: &mut bam::IndexedReader,
    result: &mut ChromResult,
    rseqc_accums: &mut Option<RseqcAccumulators>,
    rseqc_annotations: Option<&RseqcAnnotations>,
    rseqc_config: Option<&RseqcConfig>,
    qualimap_index: Option<&crate::rna::qualimap::QualimapIndex>,
    gtf_chroms: &[String],
    paired: bool,
) -> Result<u64> {
    let mut record = bam::Record::new();
    let mut unmapped_count: u64 = 0;

    while let Some(read_result) = bam.read(&mut record) {
        read_result.context("Error reading unmapped record")?;
        unmapped_count += 1;
        result.total_reads += 1;

        // RSeQC dispatch — empty chromosome strings for unplaced reads
        if let (Some(ref mut accums), Some(annots), Some(cfg)) =
            (&mut *rseqc_accums, rseqc_annotations, rseqc_config)
        {
            accums.process_read(&record, "", "", "", annots, cfg);
        }

        // Qualimap dispatch — count unmapped reads for not_aligned
        if let Some(ref mut qm) = result.qualimap {
            let tid = record.tid();
            if tid >= 0 {
                // Mapped read in the unmapped segment (placed at mate's position).
                // Pass to process_read() for full Qualimap processing.
                if let Some(qm_index) = qualimap_index {
                    if (tid as usize) < gtf_chroms.len() {
                        qm.process_read(&record, &gtf_chroms[tid as usize], qm_index);
                    }
                }
            } else if record.flags() & BAM_FUNMAP != 0 {
                // Truly unmapped read (tid=-1): no chromosome to resolve,
                // but we must count it as not_aligned. This is all that
                // process_read() does for unmapped reads (see accumulator.rs).
                qm.counters.not_aligned += 1;
            }
        }

        let flags = record.flags();
        if flags & BAM_FUNMAP != 0 {
            result.fc_unmapped += 1;
            if paired && flags & BAM_FMUNMAP == 0 {
                result.singleton_unmapped_mates += 1;
            }
        }
    }
    Ok(unmapped_count)
}

/// Resolve each alignment chromosome (by tid) to its GTF name: an explicit
/// `chromosome_mapping` entry first, else the configured prefix, else as is.
fn gtf_chrom_names(
    tid_to_name: &[String],
    chrom_mapping: &HashMap<String, String>,
    chrom_prefix: Option<&str>,
) -> Vec<String> {
    tid_to_name
        .iter()
        .map(|bam_name| {
            if let Some(mapped) = chrom_mapping.get(bam_name.as_str()) {
                mapped.clone()
            } else if let Some(prefix) = chrom_prefix {
                format!("{}{}", prefix, bam_name)
            } else {
                bam_name.clone()
            }
        })
        .collect()
}

/// Partition chromosome indices across workers using greedy bin-packing
/// (largest-first scheduling). Assigns each chromosome to the worker with the
/// smallest current total length, producing a more balanced distribution than
/// round-robin when chromosome sizes vary widely.
///
/// Each batch lists its chromosomes in ascending tid order (file order), so a
/// worker meets them in the same order as a single pass over the file. The
/// accumulators that keep only the first N items of the file rely on this.
fn partition_chromosomes(lengths: &[u64], num_workers: usize) -> Vec<Vec<u32>> {
    let mut batches: Vec<Vec<u32>> = vec![Vec::new(); num_workers];
    let mut loads: Vec<u64> = vec![0; num_workers];

    // Sort chromosome indices by length descending
    let mut order: Vec<u32> = (0..lengths.len() as u32).collect();
    order.sort_unstable_by(|&a, &b| lengths[b as usize].cmp(&lengths[a as usize]));

    // Assign each chromosome to the least-loaded worker
    for tid in order {
        let min_worker = loads
            .iter()
            .enumerate()
            .min_by_key(|&(_, &load)| load)
            .map(|(i, _)| i)
            .unwrap_or(0);
        batches[min_worker].push(tid);
        loads[min_worker] += lengths[tid as usize];
    }
    for batch in &mut batches {
        batch.sort_unstable();
    }

    batches
}

/// Collect the first usable reads in file order, independent of chromosome batching.
fn sample_infer_experiment(
    bam_path: &str,
    reference: Option<&str>,
    tid_to_name: &[String],
    chrom_mapping: &HashMap<String, String>,
    chrom_prefix: Option<&str>,
    model: &GeneModel,
    config: &RseqcConfig,
) -> Result<InferExpAccum> {
    let chromosomes: Vec<String> = tid_to_name
        .iter()
        .map(|name| {
            if let Some(mapped) = chrom_mapping.get(name) {
                mapped.clone()
            } else if let Some(prefix) = chrom_prefix {
                format!("{prefix}{name}")
            } else {
                name.clone()
            }
        })
        .collect();
    let mut bam = bam::Reader::from_path(bam_path).with_context(|| {
        format!("Failed to open alignment file for infer_experiment sampling: {bam_path}")
    })?;
    if let Some(path) = reference {
        bam.set_reference(path)
            .with_context(|| format!("Failed to set reference FASTA: {path}"))?;
    }
    let limit = config.infer_experiment_sample_size;
    let mut sampled = 0;
    let mut accum = InferExpAccum::default();
    let mut record = bam::Record::new();
    while sampled < limit {
        let Some(result) = bam.read(&mut record) else {
            break;
        };
        result.context("Error reading alignment record for infer_experiment sampling")?;
        let chrom = if record.tid() >= 0 {
            chromosomes
                .get(record.tid() as usize)
                .map(String::as_str)
                .unwrap_or("")
        } else {
            ""
        };
        if accum.process_sample_read(&record, chrom, model, config.mapq_cut) {
            sampled += 1;
        }
    }
    debug!("infer_experiment sampled {sampled} usable reads in file order (cap {limit})");
    Ok(accum)
}

/// Count reads from an alignment file (SAM/BAM/CRAM) and assign them to genes.
///
/// Performs four simultaneous counting modes matching dupRadar's approach:
/// - With/without multimappers
/// - With/without PCR duplicates
///
/// When `threads > 1`, processing is parallelized by chromosome: the alignment
/// index is used to divide chromosomes among threads, each opening its own reader
/// and processing independently. Per-chromosome results are merged, and any
/// unmatched paired-end mates (from cross-chromosome pairs) are reconciled in a
/// final pass.
///
/// For paired-end data, this function buffers mates by a composite key matching
/// featureCounts' `SAM_pairer_get_read_full_name()` (read name, R1/R2 refIDs,
/// R1/R2 positions, HI tag). Gene assignment uses featureCounts' scoring strategy:
/// genes overlapped by both mates score higher than genes overlapped by only one.
///
/// # Arguments
/// * `bam_path` - Path to the duplicate-marked alignment file (BAM/CRAM must have
///   an index for `threads > 1`; SAM files always use single-threaded mode)
/// * `genes` - Gene annotation map from GTF parsing
/// * `stranded` - Library strandedness (unstranded, forward, or reverse)
/// * `paired` - Whether the library is paired-end
/// * `threads` - Number of threads for alignment processing
/// * `reference` - Optional path to reference FASTA (required for CRAM files)
/// * `skip_dup_check` - If true, skip duplicate-flag validation
/// * `count_genes` - If false, skip gene overlap, featureCounts / dupRadar
///   counting and mate pairing; only the other accumulators run
#[allow(clippy::too_many_arguments)]
pub fn count_reads(
    bam_path: &str,
    genes: &IndexMap<String, Gene>,
    stranded: Strandedness,
    paired: bool,
    threads: usize,
    chrom_mapping: &HashMap<String, String>,
    chrom_prefix: Option<&str>,
    reference: Option<&str>,
    skip_dup_check: bool,
    count_genes: bool,
    biotype_attribute: &str,
    rseqc_config: Option<&RseqcConfig>,
    rseqc_annotations: Option<&RseqcAnnotations>,
    qualimap_index: Option<&crate::rna::qualimap::QualimapIndex>,
    bigwig: Option<&crate::config::BigwigConfig>,
    cram_tags: bam::CramTags,
    fc_options: FeatureCountsOptions,
    progress: Option<&ProgressBar>,
) -> Result<CountResult> {
    // Build gene ID interner for allocation-free lookups in the hot loop
    let interner = GeneIdInterner::from_genes(genes);

    // Build spatial index (uses interned gene indices)
    let index = if count_genes {
        build_index(genes, &interner)
    } else {
        FxHashMap::default()
    };

    // Get chromosome names from header using a temporary reader.
    let (tid_to_name, tid_to_len): (Vec<String>, Vec<u64>) = {
        let mut bam = bam::Reader::from_path(bam_path)
            .with_context(|| format!("Failed to open alignment file: {}", bam_path))?;
        if let Some(ref_path) = reference {
            bam.set_reference(ref_path)
                .with_context(|| format!("Failed to set reference FASTA: {}", ref_path))?;
        }
        let header = bam.header().clone();

        let names = (0..header.target_count())
            .map(|tid| String::from_utf8_lossy(header.tid2name(tid)).to_string())
            .collect();
        let lengths = (0..header.target_count())
            .map(|tid| header.target_len(tid).unwrap_or(0))
            .collect();
        (names, lengths)
    };

    // Aggregate worker maps cannot recover a global file-order prefix. Sample
    // explicit caps separately; other analyses retain their normal parallel pass.
    let mut worker_rseqc_config = rseqc_config.cloned();
    let sampled_infer_exp = match (
        rseqc_config,
        rseqc_annotations.and_then(|annotations| annotations.gene_model),
    ) {
        (Some(cfg), Some(model))
            if cfg.infer_experiment_enabled && cfg.infer_experiment_sample_size != u64::MAX =>
        {
            let sampled = sample_infer_experiment(
                bam_path,
                reference,
                &tid_to_name,
                chrom_mapping,
                chrom_prefix,
                model,
                cfg,
            )?;
            if let Some(worker_config) = &mut worker_rseqc_config {
                worker_config.infer_experiment_enabled = false;
            }
            Some(sampled)
        }
        _ => None,
    };
    let rseqc_config = worker_rseqc_config.as_ref();

    if skip_dup_check {
        log::info!("Skipping duplicate-marking verification");
    }

    // Check if an alignment index is available for parallel processing
    // (BAM uses .bai/.csi, CRAM uses .crai; SAM has no index format)
    let use_parallel = threads > 1 && {
        let idx_check = bam::IndexedReader::from_path(bam_path);
        if let Ok(mut reader) = idx_check {
            if let Some(ref_path) = reference {
                reader.set_reference(ref_path).is_ok()
            } else {
                true
            }
        } else {
            false
        }
    };
    if threads > 1 && !use_parallel {
        if matches!(
            bam::detect_format(Path::new(bam_path)),
            Ok(bam::AlignmentFormat::Sam { .. })
        ) {
            warn!(
                "{} is SAM, which is read on a single thread. Convert it to a sorted, \
                 indexed BAM to enable parallel processing.",
                bam_path
            );
        } else {
            warn!(
                "Alignment index not found for {}; falling back to single-threaded processing. \
                 Create an index with 'samtools index' to enable parallel processing.",
                bam_path
            );
        }
    }

    // Build gene_idx → biotype_idx lookup for biotype-level featureCounts counting.
    // When featureCounts runs with `-g <biotype_attribute>`, exons are grouped by
    // their biotype into mega-features. Reads overlapping two genes of the SAME
    // biotype are "Assigned" (not ambiguous), because they map to one biotype
    // meta-feature. We build a compact lookup table from gene_idx to biotype_idx
    // so the hot path can classify reads at the biotype level without string ops.
    let mut biotype_names: Vec<String> = Vec::new();
    let mut biotype_name_to_idx: HashMap<String, u16> = HashMap::new();
    let gene_to_biotype: Vec<u16> = genes
        .values()
        .map(|gene| {
            if let Some(bt) = gene.attributes.get(biotype_attribute) {
                let next_idx = biotype_names.len() as u16;
                *biotype_name_to_idx.entry(bt.clone()).or_insert_with(|| {
                    biotype_names.push(bt.clone());
                    next_idx
                })
            } else {
                u16::MAX // unknown biotype
            }
        })
        .collect();
    let num_biotypes = biotype_names.len();

    let (mut merged, mut merged_rseqc) = if use_parallel {
        // --- Parallel chromosome processing ---
        //
        // Divide chromosomes into batches (one per thread) and process each
        // batch on its own thread with its own IndexedReader. The interval
        // index is shared read-only across all threads (COITree is Send+Sync).
        let num_chroms = tid_to_name.len();
        let num_workers = threads.min(num_chroms).max(1);

        // Distribute chromosomes using greedy bin-packing (largest-first) for
        // balanced load — assigns each chromosome to the worker with the smallest
        // current total, preventing large chromosomes from clustering on one thread.
        //
        // The work per chromosome follows its read count, not its length (a
        // short, deeply covered contig such as chrM can hold more reads than a
        // long one), so balance by the record counts in the BAM index when it
        // has them, and by length otherwise (CRAM, or no index metadata).
        let record_counts = bam::IndexedReader::from_path(bam_path)
            .ok()
            .and_then(|r| r.index_record_counts())
            .filter(|(per_ref, _)| per_ref.len() == tid_to_len.len());
        let weights: &[u64] = match &record_counts {
            Some((per_ref, _)) => per_ref,
            None => &tid_to_len,
        };
        let batches = partition_chromosomes(weights, num_workers);
        let worker_loads: Vec<u64> = batches
            .iter()
            .map(|b| b.iter().map(|&tid| weights[tid as usize]).sum())
            .collect();
        // The unmapped segment at the end of the file is one more unit of work:
        // give it to the least-loaded worker instead of reading it on one thread
        // after all workers finish.
        let sweep_worker = worker_loads
            .iter()
            .enumerate()
            .min_by_key(|&(_, &load)| load)
            .map_or(0, |(i, _)| i);
        debug!(
            "Chromosome load distribution across {} workers (by {}): {:?}; unmapped segment ({} records) on worker {}",
            num_workers,
            if record_counts.is_some() { "index record counts" } else { "length" },
            worker_loads,
            record_counts.as_ref().map_or(0, |(_, unplaced)| *unplaced),
            sweep_worker
        );

        // Configure rayon thread pool
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(num_workers)
            .stack_size(crate::rna::bam::READER_THREAD_STACK_SIZE)
            .build()
            .context("Failed to build rayon thread pool")?;

        // Global read counter for progress logging across threads
        let global_read_counter = AtomicU64::new(0);

        debug!(
            "Processing {} chromosomes across {} threads",
            num_chroms, num_workers
        );

        // Calculate htslib decompression threads per worker.
        // Each worker gets at least 1 decompression thread so that BAM
        // block decompression (which is CPU-bound) is always overlapped
        // with BGZF I/O. When total threads exceed num_workers the extra
        // threads are distributed evenly; when threads == num_workers every
        // worker still gets 1 dedicated decompression thread.
        let htslib_threads = threads
            .saturating_sub(num_workers)
            .checked_div(num_workers)
            .map(|n| n.max(1))
            .unwrap_or(0);

        // Process chromosome batches in parallel
        let results: Vec<Result<(ChromResult, Option<RseqcAccumulators>)>> = pool.install(|| {
            batches
                .par_iter()
                .enumerate()
                .map(|(worker, batch)| {
                    process_chromosome_batch(
                        bam_path,
                        batch,
                        &tid_to_name,
                        &index,
                        interner.len(),
                        stranded,
                        paired,
                        chrom_mapping,
                        chrom_prefix,
                        &global_read_counter,
                        reference,
                        count_genes,
                        rseqc_config,
                        rseqc_annotations,
                        htslib_threads,
                        qualimap_index,
                        bigwig,
                        &tid_to_len,
                        cram_tags,
                        &gene_to_biotype,
                        num_biotypes,
                        fc_options,
                        progress,
                        worker == sweep_worker,
                    )
                })
                .collect()
        });

        // Merge all chromosome results (both dupRadar and RSeQC), one worker
        // at a time into the running total, which keeps each hash-map merge a
        // small map into a large one. Within each step, the gene counts and
        // the RSeQC accumulators (and the RSeQC tools among themselves) are
        // merged concurrently.
        pool.install(|| -> Result<_> {
            let mut merged = ChromResult::new(interner.len(), num_biotypes);
            let mut merged_rseqc: Option<RseqcAccumulators> =
                rseqc_config.map(|cfg| RseqcAccumulators::new(cfg, rseqc_annotations));
            for result in results {
                let (chrom_result, rseqc_result) = result?;
                rayon::join(
                    || merged.merge(chrom_result),
                    || {
                        if let (Some(mine), Some(theirs)) = (&mut merged_rseqc, rseqc_result) {
                            mine.merge(theirs);
                        }
                    },
                );
            }
            Ok((merged, merged_rseqc))
        })?
    } else {
        // --- Single-threaded fallback (no index or threads=1) ---
        //
        // Process all reads sequentially through a single pass over the alignment file.
        // This avoids the need for an index file.
        let global_read_counter = AtomicU64::new(0);
        let mut result = ChromResult::new(interner.len(), num_biotypes);
        let mut rseqc_accums: Option<RseqcAccumulators> =
            rseqc_config.map(|cfg| RseqcAccumulators::new(cfg, rseqc_annotations));
        let mut qualimap_accum: Option<crate::rna::qualimap::QualimapAccum> =
            qualimap_index.map(|_| crate::rna::qualimap::QualimapAccum::new(stranded));
        let mut genomecov_accum = bigwig.map(|cfg| GenomeCovAccum::new(cfg, stranded));

        // Pre-compute resolved chromosome names for RSeQC tools
        // (apply chromosome prefix and mapping, same as parallel path)
        let tid_to_rseqc_chrom = gtf_chrom_names(&tid_to_name, chrom_mapping, chrom_prefix);
        let tid_to_rseqc_chrom_upper: Vec<String> = tid_to_rseqc_chrom
            .iter()
            .map(|s| s.to_uppercase())
            .collect();
        let tid_to_bam_chrom_upper: Vec<String> =
            tid_to_name.iter().map(|s| s.to_uppercase()).collect();

        let mut bam = bam::Reader::from_path(bam_path)
            .with_context(|| format!("Failed to open alignment file: {}", bam_path))?;
        if let Some(ref_path) = reference {
            bam.set_reference(ref_path)
                .with_context(|| format!("Failed to set reference FASTA: {}", ref_path))?;
        }
        bam.set_cram_tags(cram_tags);
        // Enable htslib multi-threaded decompression for the single-threaded path
        if threads > 1 {
            bam.set_threads(threads.saturating_sub(1))
                .context("Failed to set htslib decompression threads")?;
        }

        // Reusable buffers
        let mut aligned_blocks_buf: Vec<(u64, u64)> = Vec::new();
        let mut gene_hits: Vec<GeneIdx> = Vec::new();
        let mut biotype_hits_buf: Vec<u16> = Vec::new();
        let mut record = bam::Record::new();
        let mut sort_check = SortCheck::default();

        while let Some(read_result) = bam.read(&mut record) {
            read_result.context("Error reading alignment record")?;
            result.total_reads += 1;

            let prev = global_read_counter.fetch_add(1, Ordering::Relaxed);
            if (prev + 1).is_multiple_of(500_000) {
                if let Some(pb) = progress {
                    pb.set_message(format!("{} reads processed", format_count(prev + 1)));
                }
            }

            sort_check.check(&record, genomecov_accum.as_mut(), rseqc_accums.as_mut());

            let flags = record.flags();

            // --- RSeQC per-read dispatch (before counting filters) ---
            // bam_stat needs to see ALL records including QC-fail/dup/secondary
            if let (Some(ref mut accums), Some(annots), Some(cfg)) =
                (&mut rseqc_accums, rseqc_annotations, rseqc_config)
            {
                let tid = record.tid();
                let (chrom, chrom_upper, bam_chrom_upper) =
                    if tid >= 0 && (tid as usize) < tid_to_rseqc_chrom.len() {
                        (
                            tid_to_rseqc_chrom[tid as usize].as_str(),
                            tid_to_rseqc_chrom_upper[tid as usize].as_str(),
                            tid_to_bam_chrom_upper[tid as usize].as_str(),
                        )
                    } else {
                        ("", "", "")
                    };
                accums.process_read(&record, chrom, chrom_upper, bam_chrom_upper, annots, cfg);
            }

            // --- Qualimap per-read dispatch (before counting filters) ---
            // Qualimap has its own filtering (M-only CIGAR, NH>1, enclosure-based)
            if let (Some(ref mut qm_accum), Some(qm_index)) = (&mut qualimap_accum, qualimap_index)
            {
                let tid = record.tid();
                if tid >= 0 && (tid as usize) < tid_to_rseqc_chrom.len() {
                    let chrom = &tid_to_rseqc_chrom[tid as usize];
                    qm_accum.process_read(&record, chrom, qm_index);
                } else if flags & BAM_FUNMAP != 0 {
                    // Truly unmapped read (tid=-1): no chromosome to resolve,
                    // but count it as not_aligned (matches upstream Qualimap).
                    qm_accum.counters.not_aligned += 1;
                }
            }

            // --- bigWig genome coverage (bedtools genomecov equivalent) ---
            if let Some(ref mut gc) = genomecov_accum {
                let tid = record.tid();
                if let Some(&len) = usize::try_from(tid).ok().and_then(|t| tid_to_len.get(t)) {
                    gc.process_read(&record, tid as u32, len);
                }
            }

            if !count_genes {
                continue;
            }

            // Resolve chromosome for gene counting
            let tid = record.tid();
            let chrom = if tid >= 0 && (tid as usize) < tid_to_rseqc_chrom.len() {
                tid_to_rseqc_chrom[tid as usize].as_str()
            } else {
                ""
            };

            process_counting_record(
                &record,
                &mut result,
                &index,
                chrom,
                stranded,
                paired,
                &gene_to_biotype,
                fc_options,
                &mut aligned_blocks_buf,
                &mut gene_hits,
                &mut biotype_hits_buf,
                false,
            );
        }

        result.qualimap = qualimap_accum;
        if let Some(ref mut gc) = genomecov_accum {
            gc.finish();
        }
        result.genomecov = genomecov_accum;
        (result, rseqc_accums)
    };

    // --- Remaining unmatched mates ---
    if paired {
        // Mates whose partner was never seen are counted as fragments of their
        // own: featureCounts defaults to requireBothEndsMapped=FALSE, so a
        // singleton (one mate unmapped or missing) is still assigned to a gene
        // from the mapped mate's overlap.
        merged.finish_pairing();
    }

    debug!(
        "Read {} total reads, {} mapped, {} fragments, {} duplicates, {} multimappers",
        merged.total_reads,
        merged.total_mapped,
        merged.total_fragments,
        merged.total_dup,
        merged.total_multi
    );
    debug!(
        "Assignment stats: {} assigned, {} ambiguous, {} no_features (total fragments: {})",
        merged.stat_assigned,
        merged.stat_ambiguous,
        merged.stat_no_features,
        merged.total_fragments
    );

    // Verify that at least some reads were flagged as duplicates across the
    // full input. This must be based on the merged result so that duplicate
    // detection remains correct in both single-threaded and parallel modes.
    if merged.total_dup == 0 && merged.total_mapped > 0 && !skip_dup_check {
        return Err(no_duplicates_error(merged.total_mapped, bam_path));
    }

    // Detect chromosome name mismatch
    let genes_with_reads = merged
        .gene_counts
        .iter()
        .filter(|c| c.all_multi > 0)
        .count();
    if merged.total_mapped > 0 && genes_with_reads == 0 {
        // Only a naming mismatch if no alignment name, after prefix/mapping,
        // is a GTF chromosome.
        let shared_chroms: Vec<&str> = tid_to_name
            .iter()
            .filter(|bam_name| {
                let gtf_name = match chrom_mapping.get(bam_name.as_str()) {
                    Some(mapped) => mapped.clone(),
                    None => format!("{}{}", chrom_prefix.unwrap_or(""), bam_name),
                };
                index.contains_key(&gtf_name)
            })
            .take(5)
            .map(|s| s.as_str())
            .collect();
        if !shared_chroms.is_empty() {
            anyhow::bail!(
                "No reads could be assigned to any gene under the configured gene-assignment rules \
                 ({} mapped reads).\n\
                 \n\
                 Chromosomes in both the alignment and the GTF (first 5): {}\n\
                 \n\
                 The chromosome names match. Check the annotation, genome assembly, and \
                 strandedness setting for this library.",
                merged.total_mapped,
                shared_chroms.join(", ")
            );
        }
        let bam_chroms: Vec<&str> = tid_to_name.iter().take(5).map(|s| s.as_str()).collect();
        // First 5 annotated chromosomes in GTF order (not the index's hash order).
        let mut gtf_chroms: Vec<&str> = Vec::with_capacity(5);
        for exon in genes.values().flat_map(|g| g.exons.iter()) {
            if gtf_chroms.len() == 5 {
                break;
            }
            if !gtf_chroms.contains(&exon.chrom.as_str()) {
                gtf_chroms.push(exon.chrom.as_str());
            }
        }
        // An empty annotation index is not a naming mismatch — there is nothing
        // on the GTF side to match against. Say so instead of suggesting a
        // chromosome_mapping that cannot possibly help.
        anyhow::ensure!(
            !gtf_chroms.is_empty(),
            "No reads could be assigned to any gene because the annotation is empty: \
             the parsed GTF contains no genes on any chromosome.\n\
             \n\
             This is an annotation problem, not a chromosome naming mismatch. Check that the \
             GTF file is uncorrupted, tab-separated GTF (not GFF3) with 'exon' features carrying \
             'gene_id' attributes."
        );
        anyhow::bail!(
            "Chromosome name mismatch: no reads could be assigned to any gene.\n\
             \n\
             Alignment chromosomes (first 5): {}\n\
             GTF chromosomes (first 5): {}\n\
             \n\
             The alignment and GTF files appear to use different chromosome naming conventions.\n\
             To fix this, create a YAML config file with a chromosome_mapping section and pass it via --config:\n\
             \n\
             Example config.yaml:\n\
             \n\
             chromosome_mapping:\n\
             {}",
            bam_chroms.join(", "),
            gtf_chroms.join(", "),
            bam_chroms
                .iter()
                .zip(gtf_chroms.iter())
                .map(|(b, g)| format!("  {}: {}", g, b))
                .collect::<Vec<_>>()
                .join("\n")
        );
    }

    // Convert flat Vec<GeneCounts> back to IndexMap<String, GeneCounts> for output
    let gene_counts_map: IndexMap<String, GeneCounts> = (0..interner.len())
        .map(|i| {
            let name = interner.name(i as GeneIdx).to_string();
            let counts = std::mem::take(&mut merged.gene_counts[i]);
            (name, counts)
        })
        .collect();

    if let (Some(accums), Some(infer_exp)) = (&mut merged_rseqc, sampled_infer_exp) {
        accums.infer_exp = Some(infer_exp);
    }

    Ok(CountResult {
        gene_counts: gene_counts_map,
        stat_total_reads: merged.total_reads,
        stat_assigned: merged.stat_assigned,
        stat_ambiguous: merged.stat_ambiguous,
        stat_no_features: merged.stat_no_features,
        stat_total_fragments: merged.total_fragments,
        stat_total_mapped: merged.total_mapped,
        stat_total_dup: merged.total_dup,
        stat_total_multi: merged.total_multi,
        stat_singleton_unmapped_mates: merged.singleton_unmapped_mates,
        stat_unpaired_skipped: merged.unpaired_skipped,
        fc_assigned: merged.fc_assigned,
        fc_ambiguous: merged.fc_ambiguous,
        fc_no_features: merged.fc_no_features,
        fc_multimapping: merged.fc_multimapping,
        fc_unmapped: merged.fc_unmapped,
        biotype_reads: merged.biotype_reads,
        biotype_names,
        fc_biotype_assigned: merged.fc_biotype_assigned,
        fc_biotype_ambiguous: merged.fc_biotype_ambiguous,
        fc_biotype_no_features: merged.fc_biotype_no_features,
        rseqc: merged_rseqc,
        qualimap: match (merged.qualimap, qualimap_index) {
            (Some(mut a), Some(idx)) => {
                a.flush_unpaired(idx);
                Some(a.into_result())
            }
            _ => None,
        },
        genomecov: merged.genomecov.map(|acc| {
            let chrom_sizes: Vec<(String, u64)> = tid_to_name
                .iter()
                .cloned()
                .zip(tid_to_len.iter().copied())
                .collect();
            acc.into_result(chrom_sizes)
        }),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_strand_matching_unstranded() {
        // Unstranded: everything matches
        let u = Strandedness::Unstranded;
        assert!(strand_matches(false, true, false, '+', u));
        assert!(strand_matches(true, true, false, '+', u));
        assert!(strand_matches(false, true, false, '-', u));
        assert!(strand_matches(true, true, false, '-', u));
    }

    #[test]
    fn test_strand_matching_forward_single() {
        // Forward stranded, single-end
        let f = Strandedness::Forward;
        // Read on + strand should match + gene
        assert!(strand_matches(false, true, false, '+', f));
        // Read on - strand should match - gene
        assert!(strand_matches(true, true, false, '-', f));
        // Read on + strand should NOT match - gene
        assert!(!strand_matches(false, true, false, '-', f));
        // Read on - strand should NOT match + gene
        assert!(!strand_matches(true, true, false, '+', f));
    }

    #[test]
    fn test_strand_matching_reverse_single() {
        // Reverse stranded, single-end
        let r = Strandedness::Reverse;
        // Read on + strand should match - gene (reversed)
        assert!(strand_matches(false, true, false, '-', r));
        // Read on - strand should match + gene (reversed)
        assert!(strand_matches(true, true, false, '+', r));
    }

    #[test]
    fn test_strand_matching_forward_paired() {
        // Forward stranded, paired-end
        let f = Strandedness::Forward;
        // Read1 on + strand: effective + -> matches + gene
        assert!(strand_matches(false, true, true, '+', f));
        // Read2 on + strand: effective - -> matches - gene
        assert!(strand_matches(false, false, true, '-', f));
        // Read1 on - strand: effective - -> matches - gene
        assert!(strand_matches(true, true, true, '-', f));
        // Read2 on - strand: effective + -> matches + gene
        assert!(strand_matches(true, false, true, '+', f));
    }

    // ---------------------------------------------------------------
    // --- Per-read featureCounts classification tests ---

    /// Helper to create a ChromResult for testing classify_read_fc
    fn make_test_chrom_result(num_genes: usize) -> ChromResult {
        ChromResult::new(num_genes, 0)
    }

    #[test]
    fn test_fc_classify_multimapped_read() {
        let mut result = make_test_chrom_result(3);
        let gene_hits: Vec<GeneIdx> = vec![0]; // has a hit, but is_multi=true

        classify_read_fc(
            true,
            &gene_hits,
            FeatureCountsOptions::default(),
            &mut result,
        );

        assert_eq!(
            result.fc_multimapping, 1,
            "Multi-mapped read should be counted as fc_multimapping"
        );
        assert_eq!(result.fc_assigned, 0);
        assert_eq!(result.fc_ambiguous, 0);
        assert_eq!(result.fc_no_features, 0);
        assert_eq!(
            result.gene_counts[0].fc_reads, 0,
            "Multi-mapped read should not credit any gene"
        );
    }

    #[test]
    fn test_fc_classify_no_gene_hits() {
        let mut result = make_test_chrom_result(3);
        let gene_hits: Vec<GeneIdx> = vec![];

        classify_read_fc(
            false,
            &gene_hits,
            FeatureCountsOptions::default(),
            &mut result,
        );

        assert_eq!(
            result.fc_no_features, 1,
            "Read with no hits should be fc_no_features"
        );
        assert_eq!(result.fc_assigned, 0);
        assert_eq!(result.fc_ambiguous, 0);
        assert_eq!(result.fc_multimapping, 0);
    }

    #[test]
    fn test_fc_classify_single_gene_hit() {
        let mut result = make_test_chrom_result(3);
        let gene_hits: Vec<GeneIdx> = vec![1];

        classify_read_fc(
            false,
            &gene_hits,
            FeatureCountsOptions::default(),
            &mut result,
        );

        assert_eq!(
            result.fc_assigned, 1,
            "Single gene hit should be fc_assigned"
        );
        assert_eq!(
            result.gene_counts[1].fc_reads, 1,
            "Single gene hit should credit that gene"
        );
        assert_eq!(result.gene_counts[0].fc_reads, 0);
        assert_eq!(result.gene_counts[2].fc_reads, 0);
        assert_eq!(result.fc_ambiguous, 0);
        assert_eq!(result.fc_no_features, 0);
    }

    #[test]
    fn test_fc_classify_multi_gene_hits_ambiguous() {
        // Two genes hit → always Ambiguous (matching featureCounts -g gene_id)
        let mut result = make_test_chrom_result(4);
        let gene_hits: Vec<GeneIdx> = vec![0, 1];

        classify_read_fc(
            false,
            &gene_hits,
            FeatureCountsOptions::default(),
            &mut result,
        );

        assert_eq!(
            result.fc_ambiguous, 1,
            "Multi-gene hits should be fc_ambiguous"
        );
        assert_eq!(result.fc_assigned, 0);
        assert_eq!(
            result.gene_counts[0].fc_reads, 0,
            "Ambiguous read should not credit any gene"
        );
        assert_eq!(result.gene_counts[1].fc_reads, 0);
    }

    #[test]
    fn test_fc_classify_three_gene_hits_ambiguous() {
        // Three genes hit → Ambiguous
        let mut result = make_test_chrom_result(5);
        let gene_hits: Vec<GeneIdx> = vec![0, 1, 2];

        classify_read_fc(
            false,
            &gene_hits,
            FeatureCountsOptions::default(),
            &mut result,
        );

        assert_eq!(
            result.fc_ambiguous, 1,
            "Three-gene hits should be fc_ambiguous"
        );
        assert_eq!(result.fc_assigned, 0);
        assert_eq!(result.gene_counts[0].fc_reads, 0);
        assert_eq!(result.gene_counts[1].fc_reads, 0);
        assert_eq!(result.gene_counts[2].fc_reads, 0);
    }

    #[test]
    fn test_fc_classify_cumulative_counts() {
        // Verify that calling classify_read_fc multiple times accumulates counts
        let mut result = make_test_chrom_result(3);

        // First call: single hit to gene 0
        classify_read_fc(false, &[0], FeatureCountsOptions::default(), &mut result);
        // Second call: single hit to gene 0 again
        classify_read_fc(false, &[0], FeatureCountsOptions::default(), &mut result);
        // Third call: multi-mapped
        classify_read_fc(true, &[0], FeatureCountsOptions::default(), &mut result);
        // Fourth call: no features
        classify_read_fc(false, &[], FeatureCountsOptions::default(), &mut result);
        // Fifth call: ambiguous (multiple genes)
        classify_read_fc(false, &[0, 1], FeatureCountsOptions::default(), &mut result);

        assert_eq!(result.fc_assigned, 2);
        assert_eq!(result.fc_multimapping, 1);
        assert_eq!(result.fc_no_features, 1);
        assert_eq!(result.fc_ambiguous, 1);
        assert_eq!(result.gene_counts[0].fc_reads, 2);
        assert_eq!(result.gene_counts[1].fc_reads, 0);
    }

    #[test]
    fn test_fc_classify_count_multi_mapping() {
        // -M: multi-mapping alignments are classified like unique ones
        let opts = FeatureCountsOptions {
            count_multi_mapping: true,
            count_multi_overlapping: false,
        };
        let mut result = make_test_chrom_result(3);
        classify_read_fc(true, &[0], opts, &mut result);
        classify_read_fc(true, &[], opts, &mut result);
        classify_read_fc(true, &[0, 1], opts, &mut result);
        assert_eq!(result.fc_multimapping, 0);
        assert_eq!(result.fc_assigned, 1);
        assert_eq!(result.fc_no_features, 1);
        assert_eq!(result.fc_ambiguous, 1);
        assert_eq!(result.gene_counts[0].fc_reads, 1);
    }

    #[test]
    fn test_fc_classify_count_multi_overlapping() {
        // -O: one Assigned read, counted once for each overlapping gene
        let opts = FeatureCountsOptions {
            count_multi_mapping: false,
            count_multi_overlapping: true,
        };
        let mut result = make_test_chrom_result(3);
        classify_read_fc(false, &[0, 1, 2], opts, &mut result);
        // -O alone does not count multimappers
        classify_read_fc(true, &[0, 1], opts, &mut result);
        assert_eq!(result.fc_ambiguous, 0);
        assert_eq!(result.fc_assigned, 1);
        assert_eq!(result.fc_multimapping, 1);
        for (g, counts) in result.gene_counts.iter().enumerate().take(3) {
            assert_eq!(counts.fc_reads, 1, "gene {g}");
        }
    }

    #[test]
    fn test_fc_biotype_multi_mapping_and_overlapping() {
        let mut result = make_test_chrom_result(3);
        result.biotype_reads = vec![0; 2];
        // gene 0 → biotype 0, gene 1 → biotype 1, gene 2 → no biotype
        let gene_to_biotype: Vec<u16> = vec![0, 1, u16::MAX];
        let mut buf: Vec<u16> = Vec::new();

        // Default: multimapper skipped, two biotypes ambiguous
        let default = FeatureCountsOptions::default();
        classify_read_fc_biotype(true, &[0], &gene_to_biotype, &mut buf, default, &mut result);
        classify_read_fc_biotype(
            false,
            &[0, 1],
            &gene_to_biotype,
            &mut buf,
            default,
            &mut result,
        );
        assert_eq!(result.biotype_reads, vec![0, 0]);
        assert_eq!(result.fc_biotype_ambiguous, 1);

        // -M -O: multimapper counted; overlap counted for each known biotype,
        // unknown-biotype placeholder not tracked
        let both = FeatureCountsOptions {
            count_multi_mapping: true,
            count_multi_overlapping: true,
        };
        classify_read_fc_biotype(true, &[0], &gene_to_biotype, &mut buf, both, &mut result);
        classify_read_fc_biotype(
            false,
            &[0, 1, 2],
            &gene_to_biotype,
            &mut buf,
            both,
            &mut result,
        );
        assert_eq!(result.biotype_reads, vec![2, 1]);
        assert_eq!(result.fc_biotype_assigned, 2);
        assert_eq!(result.fc_biotype_ambiguous, 1);
    }

    // --- Chromosome partitioning tests ---

    #[test]
    fn test_partition_chromosomes_balanced() {
        // Simulate human-like chromosome sizes (large variation)
        let lengths = vec![
            250, 243, 198, 191, 182, 171, 159, 146, 138, 133, 135, 130, 57,
        ];
        let batches = partition_chromosomes(&lengths, 4);

        assert_eq!(batches.len(), 4);

        // Every chromosome should appear exactly once
        let mut all_tids: Vec<u32> = batches.iter().flatten().copied().collect();
        all_tids.sort();
        assert_eq!(all_tids, (0..13).collect::<Vec<u32>>());

        // Check that loads are reasonably balanced (no worker > 1.3× average)
        let total: u64 = lengths.iter().sum();
        let avg = total as f64 / 4.0;
        for batch in &batches {
            let load: u64 = batch.iter().map(|&tid| lengths[tid as usize]).sum();
            assert!(
                (load as f64) < avg * 1.3,
                "Worker load {} exceeds 1.3× average {:.0}",
                load,
                avg
            );
        }
    }

    fn mate(gene: GeneIdx, is_dup: bool) -> MateInfo {
        MateInfo {
            gene_hits: vec![gene],
            is_dup,
            is_multi: false,
            is_unmapped: false,
            mate_unmapped: false,
        }
    }

    /// Feed one read through a mate buffer the way `process_counting_record` does.
    fn feed(result: &mut ChromResult, key: MateBufferKey, info: MateInfo) {
        result.pair_or_buffer(key, info);
    }

    /// (total fragments, assigned, ambiguous, per-gene
    /// (all_multi, nodup_multi, all_unique, nodup_unique)).
    type Summary = (u64, u64, u64, Vec<(u64, u64, u64, u64)>);

    fn summary(r: &ChromResult) -> Summary {
        let genes = r
            .gene_counts
            .iter()
            .map(|g| (g.all_multi, g.nodup_multi, g.all_unique, g.nodup_unique))
            .collect();
        (r.total_fragments, r.stat_assigned, r.stat_ambiguous, genes)
    }

    #[test]
    fn test_mate_buffer_same_pairs_single_pass_and_merged() {
        // The second chromosome contains two records with the same key.
        // Pairing them within that worker would combine different records
        // from those matched by a sequential scan.
        let key: MateBufferKey = (42, 0, 100, 1, 200, -1);
        let mut single = ChromResult::new(2, 0);
        feed(&mut single, key, mate(0, false));
        feed(&mut single, key, mate(0, true));
        feed(&mut single, key, mate(1, false));

        for a_first in [true, false] {
            let mut a = ChromResult::new(2, 0);
            a.cross_chromosome_mates.push((0, key, mate(0, false)));
            let mut b = ChromResult::new(2, 0);
            b.cross_chromosome_mates.push((1, key, mate(0, true)));
            b.cross_chromosome_mates.push((1, key, mate(1, false)));
            let mut merged = if a_first {
                a.merge(b);
                a
            } else {
                b.merge(a);
                b
            };
            merged.finish_cross_chromosome_pairs();
            assert_eq!(summary(&merged), summary(&single));
            let orphan = merged.unmatched_mates.remove(&key).unwrap();
            assert_eq!((orphan.gene_hits, orphan.is_dup), (vec![1], false));
        }
        assert_eq!(single.stat_assigned, 1);
        assert_eq!(single.stat_ambiguous, 0);
        assert_eq!(summary(&single).3, vec![(1, 0, 1, 0), (0, 0, 0, 0)]);
    }

    #[test]
    fn test_mate_buffer_fragment_is_duplicate_if_either_mate_is() {
        let key: MateBufferKey = (7, 0, 10, 0, 50, -1);
        for (r1_dup, r2_dup) in [(true, false), (false, true)] {
            let mut r = ChromResult::new(1, 0);
            feed(&mut r, key, mate(0, r1_dup));
            feed(&mut r, key, mate(0, r2_dup));
            assert_eq!(summary(&r).3, vec![(1, 0, 1, 0)], "r1_dup={r1_dup}");
            assert_eq!(r.n_multi_nodup, 0);
        }
    }

    #[test]
    fn test_mate_buffer_pairs_any_direction() {
        // featureCounts' pairer matches records by key alone.
        let key: MateBufferKey = (9, 0, 10, 0, 10, -1);
        let mut r = ChromResult::new(1, 0);
        feed(&mut r, key, mate(0, false));
        feed(&mut r, key, mate(0, false));
        feed(&mut r, key, mate(0, false));
        assert_eq!(r.total_fragments, 1);
        assert_eq!(r.unmatched_mates.len(), 1);
    }

    #[test]
    fn test_unmapped_pair_is_not_a_fragment() {
        let key: MateBufferKey = (3, -1, 0, -1, 0, -1);
        let unmapped = || MateInfo {
            gene_hits: Vec::new(),
            is_dup: false,
            is_multi: false,
            is_unmapped: true,
            mate_unmapped: true,
        };
        let mut r = ChromResult::new(1, 0);
        feed(&mut r, key, unmapped());
        feed(&mut r, key, unmapped());
        assert_eq!(r.total_fragments, 0);
        // An unmapped read whose mate is mapped is a fragment of its own.
        let mut lone = unmapped();
        lone.mate_unmapped = false;
        r.count_orphan(&lone);
        assert_eq!((r.total_fragments, r.stat_no_features), (1, 1));
    }

    #[test]
    fn test_partition_chromosomes_batches_in_file_order() {
        let lengths = vec![
            250, 243, 198, 191, 182, 171, 159, 146, 138, 133, 135, 130, 57,
        ];
        for workers in 1..=6 {
            for batch in partition_chromosomes(&lengths, workers) {
                assert!(batch.windows(2).all(|w| w[0] < w[1]), "{batch:?}");
            }
        }
    }

    #[test]
    fn test_partition_chromosomes_single_worker() {
        let lengths = vec![100, 200, 300];
        let batches = partition_chromosomes(&lengths, 1);
        assert_eq!(batches.len(), 1);
        assert_eq!(batches[0].len(), 3);
    }

    #[test]
    fn test_partition_chromosomes_more_workers_than_chroms() {
        let lengths = vec![100, 200];
        let batches = partition_chromosomes(&lengths, 4);
        assert_eq!(batches.len(), 4);
        let non_empty: usize = batches.iter().filter(|b| !b.is_empty()).count();
        assert_eq!(non_empty, 2);
    }

    // ---------------------------------------------------------------
    // Read selection and pairing, from small hand-written SAM records
    //
    // NOTE: no real nf-core/test-datasets RNA-seq file contains supplementary
    // or QC-fail records (STAR writes neither in the test data, and its
    // secondary alignments always carry NH >= 2), so these cases are covered
    // by unit tests. The only real public file with supplementary records,
    // secondaries without NH and a matching annotation is nf-core/test-datasets
    // `modules` branch `data/genomics/homo_sapiens/nanopore/bam/test2.sorted.bam`
    // (minimap2 long reads, chr22, with `genome/genome.gtf`), should it ever
    // be wanted.
    //
    // Three genes, all on the + strand, library unstranded:
    //   gene 0 = chr1:1001-2000, gene 1 = chr1:3001-4000, gene 2 = chr2:1001-2000.
    // Every read is 50M, so a read at POS p overlaps the gene containing p.
    // ---------------------------------------------------------------

    struct SamScene {
        header: bam::Header,
        index: FxHashMap<String, ChromIndex>,
    }

    fn sam_scene() -> SamScene {
        let mut header = bam::Header::new();
        for name in ["chr1", "chr2"] {
            header.push_record(
                bam::header::HeaderRecord::new(b"SQ")
                    .push_tag(b"SN", name)
                    .push_tag(b"LN", "100000"),
            );
        }
        let iv = |start: i32, end: i32, gene_idx: GeneIdx| {
            Interval::new(
                start - 1,
                end - 1,
                IvMeta {
                    gene_idx,
                    strand: '+',
                },
            )
        };
        let mut index = FxHashMap::default();
        index.insert(
            "chr1".to_string(),
            COITree::new(&[iv(1001, 2000, 0), iv(3001, 4000, 1)]),
        );
        index.insert("chr2".to_string(), COITree::new(&[iv(1001, 2000, 2)]));
        SamScene { header, index }
    }

    /// One 50M SAM line. `mate` is (RNEXT, PNEXT); `tags` e.g. "NH:i:2".
    fn sam_line(
        name: &str,
        flag: u16,
        chrom: &str,
        pos: u32,
        mate: (&str, u32),
        tags: &str,
    ) -> String {
        let mut line = format!(
            "{name}\t{flag}\t{chrom}\t{pos}\t60\t50M\t{}\t{}\t0\t{}\t{}",
            mate.0,
            mate.1,
            "A".repeat(50),
            "I".repeat(50)
        );
        if !tags.is_empty() {
            line.push('\t');
            line.push_str(tags);
        }
        line
    }

    /// Feed the records of `lines` (in file order) through `process_counting_record` into
    /// `result`: all of them in one sequential pass, or with `chrom` only that chromosome's,
    /// as the parallel worker for it does. Pairing is left unfinished.
    fn count_into(
        scene: &SamScene,
        lines: &[String],
        paired: bool,
        chrom: Option<&str>,
        result: &mut ChromResult,
    ) {
        let biotypes = vec![u16::MAX; 3];
        let mut blocks = Vec::new();
        let mut hits = Vec::new();
        let mut bio_hits = Vec::new();
        let view = bam::header::HeaderView::from_header(&scene.header);
        for line in lines {
            let rec = bam::Record::from_sam(&view, line.as_bytes()).unwrap();
            let c = match usize::try_from(rec.tid()) {
                Ok(tid) => String::from_utf8_lossy(scene.header.tid2name(tid as u32)).into_owned(),
                Err(_) => String::new(),
            };
            if chrom.is_some_and(|only| only != c) {
                continue;
            }
            process_counting_record(
                &rec,
                result,
                &scene.index,
                &c,
                Strandedness::Unstranded,
                paired,
                &biotypes,
                FeatureCountsOptions::default(),
                &mut blocks,
                &mut hits,
                &mut bio_hits,
                chrom.is_some(),
            );
        }
    }

    /// Count `lines` in one sequential pass or, with `split`, one worker per
    /// chromosome merged in `merge_order`, then finish pairing.
    fn count_sam(
        scene: &SamScene,
        lines: &[String],
        paired: bool,
        split: Option<&[&str]>,
    ) -> ChromResult {
        let mut merged = ChromResult::new(3, 0);
        match split {
            None => count_into(scene, lines, paired, None, &mut merged),
            Some(merge_order) => {
                for chrom in merge_order {
                    let mut part = ChromResult::new(3, 0);
                    count_into(scene, lines, paired, Some(chrom), &mut part);
                    merged.merge(part);
                }
            }
        }
        if paired {
            merged.finish_pairing();
        }
        merged
    }

    /// Per-gene `all_unique` counts of a result (3 genes).
    fn unique_counts(r: &ChromResult) -> Vec<u64> {
        r.gene_counts.iter().map(|g| g.all_unique).collect()
    }

    #[test]
    fn test_paired_mode_counts_records_without_paired_flag() {
        // Under --paired, records without FLAG 0x1 are skipped. The skip count
        // must not depend on how chromosomes are split between workers.
        let scene = sam_scene();
        let lines = vec![
            sam_line("a", 0, "chr1", 1101, ("*", 0), "NH:i:1"),
            sam_line("b", 16, "chr1", 1201, ("*", 0), "NH:i:1"),
            sam_line("c", 0, "chr2", 1101, ("*", 0), "NH:i:1"),
            sam_line("d", 99, "chr1", 1101, ("=", 1201), "NH:i:1"),
            sam_line("d", 147, "chr1", 1201, ("=", 1101), "NH:i:1"),
        ];
        let sequential = count_sam(&scene, &lines, true, None);
        assert_eq!(sequential.unpaired_skipped, 3);
        for order in [["chr1", "chr2"], ["chr2", "chr1"]] {
            let split = count_sam(&scene, &lines, true, Some(&order));
            assert_eq!(split.unpaired_skipped, 3, "merge order {order:?}");
        }
        assert_eq!(count_sam(&scene, &lines, false, None).unpaired_skipped, 0);
    }

    #[test]
    fn test_supplementary_records_are_counted() {
        // Subread readSummary.c has no filter on FLAG 0x800: a supplementary record counts like any other.
        let scene = sam_scene();
        let lines = vec![
            sam_line("a", 0, "chr1", 1101, ("*", 0), "NH:i:1"),
            sam_line("a", 2048, "chr1", 1101, ("*", 0), "NH:i:1"),
        ];
        let r = count_sam(&scene, &lines, false, None);
        assert_eq!(unique_counts(&r), vec![2, 0, 0]);
        assert_eq!(r.fc_assigned, 2);
    }

    #[test]
    fn test_qc_fail_records_are_counted() {
        // Subread readSummary.c has no filter on FLAG 0x200: a QC-fail record counts like any other.
        let scene = sam_scene();
        let se = vec![sam_line("a", 512, "chr1", 1101, ("*", 0), "NH:i:1")];
        let r = count_sam(&scene, &se, false, None);
        assert_eq!(unique_counts(&r), vec![1, 0, 0]);
        assert_eq!(r.fc_assigned, 1);

        // A QC-fail read pair is one fragment, assigned to the gene both mates overlap.
        let pe = vec![
            sam_line("p", 97 | 512, "chr1", 1101, ("=", 1301), "NH:i:1"),
            sam_line("p", 145 | 512, "chr1", 1301, ("=", 1101), "NH:i:1"),
        ];
        let r = count_sam(&scene, &pe, true, None);
        assert_eq!((r.total_fragments, r.stat_assigned), (1, 1));
        assert_eq!(unique_counts(&r), vec![1, 0, 0]);
    }

    #[test]
    fn test_secondary_counts_unless_nh_above_one() {
        // Subread readSummary.c skips --primary only when asked, and calls a read multi-mapping only when NH > 1:
        // a secondary without NH or with NH:1 is counted, one with NH:2 is dropped (Unassigned_MultiMapping).
        let scene = sam_scene();
        let lines = vec![
            sam_line("no_nh", 256, "chr1", 1101, ("*", 0), ""),
            sam_line("nh1", 256, "chr1", 1101, ("*", 0), "NH:i:1"),
            sam_line("nh2", 256, "chr1", 1101, ("*", 0), "NH:i:2"),
        ];
        let r = count_sam(&scene, &lines, false, None);
        assert_eq!(unique_counts(&r), vec![2, 0, 0]);
        assert_eq!(r.fc_assigned, 2);
        assert_eq!(r.fc_multimapping, 1);
    }

    #[test]
    fn test_cross_chromosome_pairing_is_the_same_split_or_sequential() {
        // Rsubread pairs records in file order whatever chromosome their mate is on (input-files.c); counting
        // chromosomes in separate workers and merging must give the same pairs as one sequential pass.
        // Pair "a" has mates on chr1 and chr2. Pair "b": R1 and R1-supplementary on chr1 (adjacent, same key,
        // so they pair with each other), R2 on chr2 (left an orphan).
        let scene = sam_scene();
        let lines = vec![
            sam_line("a", 97, "chr1", 1101, ("chr2", 1101), "NH:i:1"),
            sam_line("b", 97, "chr1", 1201, ("chr2", 1201), "NH:i:1"),
            sam_line("b", 97 | 2048, "chr1", 1201, ("chr2", 1201), "NH:i:1"),
            sam_line("a", 145, "chr2", 1101, ("chr1", 1101), "NH:i:1"),
            sam_line("b", 145, "chr2", 1201, ("chr1", 1201), "NH:i:1"),
        ];
        let seq = count_sam(&scene, &lines, true, None);
        // a: genes 0 and 2 tie (ambiguous); b R1 + supplementary: gene 0; b R2 alone: gene 2.
        assert_eq!(seq.total_fragments, 3);
        assert_eq!((seq.stat_ambiguous, seq.stat_assigned), (1, 2));
        assert_eq!(unique_counts(&seq), vec![1, 0, 1]);
        for order in [["chr1", "chr2"], ["chr2", "chr1"]] {
            let split = count_sam(&scene, &lines, true, Some(&order));
            assert_eq!(summary(&split), summary(&seq), "merge order {order:?}");
            assert_eq!(split.total_fragments, seq.total_fragments);
        }
    }

    #[test]
    fn test_unmapped_mate_pairs_within_its_worker() {
        // A read and its unmapped mate placed next to it (STAR --outSAMunmapped Within) pair
        // in the worker for their chromosome; one with its mate unplaced waits there alone.
        let scene = sam_scene();
        let lines = vec![
            sam_line("s", 73, "chr1", 1101, ("=", 1101), "NH:i:1"),
            sam_line("s", 133, "chr1", 1101, ("=", 1101), ""),
            sam_line("u", 73, "chr1", 3101, ("*", 0), "NH:i:1"),
        ];
        let mut worker = ChromResult::new(3, 0);
        count_into(&scene, &lines, true, Some("chr1"), &mut worker);
        assert!(worker.cross_chromosome_mates.is_empty());
        assert_eq!(worker.total_fragments, 1);
        assert_eq!(worker.unmatched_mates.len(), 1);
    }

    #[test]
    fn test_unmapped_mate_pairing_is_the_same_split_or_sequential() {
        // Every way a record can lack a mapped mate gives the same fragments whether the
        // chromosomes are counted together or in separate workers.
        let scene = sam_scene();
        let lines = vec![
            // Mapped read and its unmapped mate placed beside it.
            sam_line("a", 73 | 1024, "chr1", 1101, ("=", 1101), "NH:i:1"),
            sam_line("a", 133, "chr1", 1101, ("=", 1101), ""),
            // Unmapped mate placed on another chromosome than its mate.
            sam_line("b", 73, "chr1", 3101, ("chr2", 1101), "NH:i:1"),
            // Both unmapped, placed.
            sam_line("c", 77, "chr1", 3201, ("=", 3201), ""),
            sam_line("c", 141, "chr1", 3201, ("=", 3201), ""),
            // Mate missing from the file.
            sam_line("d", 65, "chr1", 3301, ("chr2", 1301), "NH:i:1"),
            // Multi-mapper with an unmapped mate placed beside each hit.
            sam_line("e", 73, "chr1", 3401, ("=", 3401), "NH:i:2\tHI:i:1"),
            sam_line("e", 133, "chr1", 3401, ("=", 3401), "HI:i:1"),
            sam_line("b", 133, "chr2", 1101, ("chr1", 3101), ""),
            sam_line("e", 329, "chr2", 1401, ("=", 1401), "NH:i:2\tHI:i:2"),
            sam_line("e", 389, "chr2", 1401, ("=", 1401), "HI:i:2"),
            // Mapped read whose mate is in the unplaced segment.
            sam_line("f", 89, "chr2", 1501, ("*", 0), "NH:i:1"),
            sam_line("f", 165, "*", 0, ("chr2", 1501), ""),
        ];
        let seq = count_sam(&scene, &lines, true, None);
        // a, b, d, e (x2), f; c is not a fragment.
        assert_eq!(seq.total_fragments, 6);
        assert_eq!(unique_counts(&seq), vec![1, 2, 1]);
        for order in [["chr1", "chr2"], ["chr2", "chr1"]] {
            let split = count_sam(&scene, &lines, true, Some(&order));
            assert_eq!(summary(&split), summary(&seq), "merge order {order:?}");
            assert_eq!(split.n_unique_nodup, seq.n_unique_nodup);
        }
    }

    #[test]
    fn test_zero_length_block_is_skipped() {
        let scene = sam_scene();
        let line = format!(
            "z\t0\tchr1\t1\t60\t0M10S10M\t*\t0\t0\t{}\t*",
            "A".repeat(20)
        );
        let result = count_sam(&scene, &[line], false, None);
        assert_eq!(result.fc_no_features, 1);

        let view = bam::header::HeaderView::from_header(&scene.header);
        let line = format!("z\t0\tchr1\t5\t60\t3M0M4M\t*\t0\t0\t{}\t*", "A".repeat(7));
        let rec = bam::Record::from_sam(&view, line.as_bytes()).unwrap();
        let mut blocks = Vec::new();
        cigar_to_aligned_blocks(4, &rec.cigar(), &mut blocks);
        assert_eq!(blocks, vec![(4, 7), (7, 11)]);
    }

    /// Run `(chrom, pos)` reads through a [`SortCheck`]; true if it flagged them.
    fn flags_unsorted(reads: &[(&str, u32, u16)]) -> bool {
        let scene = sam_scene();
        let view = bam::header::HeaderView::from_header(&scene.header);
        let mut rseqc = RseqcAccumulators::empty();
        let mut check = SortCheck::default();
        for (i, &(chrom, pos, flag)) in reads.iter().enumerate() {
            let line = sam_line(&format!("r{i}"), flag, chrom, pos, ("*", 0), "");
            let rec = bam::Record::from_sam(&view, line.as_bytes()).unwrap();
            check.check(&rec, None, Some(&mut rseqc));
        }
        rseqc.unsorted
    }

    #[test]
    fn test_sort_check_flags_unsorted_input() {
        assert!(!flags_unsorted(&[
            ("chr1", 100, 0),
            ("chr1", 100, 0),
            ("chr1", 200, 0),
            ("chr2", 50, 0),
        ]));
        assert!(flags_unsorted(&[("chr1", 200, 0), ("chr1", 100, 0)]));
        // A reference that comes back after another one.
        assert!(flags_unsorted(&[
            ("chr1", 100, 0),
            ("chr2", 100, 0),
            ("chr1", 300, 0),
        ]));
        // Unmapped records do not count.
        assert!(!flags_unsorted(&[("chr1", 200, 0), ("chr1", 100, 4)]));
    }
}
