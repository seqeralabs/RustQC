//! Qualimap-compatible RNA-Seq QC accumulator.
//!
//! Processes BAM records using Qualimap's counting rules:
//! - M-only CIGAR blocks (no insertion/deletion/softclip contribution)
//! - Enclosure-based gene assignment (each M-block must be fully contained in exons of the same gene)
//! - Read selection as in Qualimap 2.3 `ComputeCountsTask` (`checkRead`,
//!   `computeReadWeight`): secondary, supplementary and QC-fail records are
//!   processed like any other; reads with NH > 1 or on a sequence without
//!   annotated exons are counted and dropped
//! - PE proper pairs: records are grouped by read name; a group of exactly two
//!   is one fragment (numReads=2), other groups are skipped
//! - Junction motif extraction from read sequence at N-operation boundaries

use std::collections::HashMap;

use rustc_hash::FxHashMap;

use crate::rna::bam;
use crate::rna::bam::record::Cigar;
use coitrees::IntervalTree;

use crate::Strandedness;

use super::coverage::TranscriptCoverage;
use super::index::QualimapIndex;

// ============================================================
// Cached tree query result for a single M-block
// ============================================================

/// Pre-computed results from a single merged exon tree query for one M-block.
///
/// By querying the tree once per block and caching the results, we avoid
/// redundant COITree queries across `find_enclosing_genes`,
/// `add_per_block_coverage`, `check_overlapping_exon`, and
/// `count_ssp_for_blocks`.
#[derive(Debug, Clone)]
struct CachedBlockHits {
    /// Genes whose merged exon fully encloses this M-block, with their strand.
    /// Deduplicated by `gene_idx`; each gene appears at most once.
    enclosing_genes: Vec<(u32, u8)>,
    /// Whether any node overlaps this M-block without fully enclosing it.
    /// Used for the Qualimap `overlapping_exon` counter.
    has_overlap_not_enclosed: bool,
}

use crate::rna::bam_flags::*;

// ============================================================
// Read-name groups for PE fragments
// ============================================================

/// The proper-pair records seen so far for one read name.
///
/// Qualimap reads a name-sorted BAM in `-pe` mode and collects consecutive
/// proper-pair records with the same name into a fragment
/// (`ComputeCountsTask.run`). `processFragment` then counts a fragment of
/// exactly two records and skips any other size: a single record
/// (`numSingleReadOnly`) or more than two (e.g. a pair plus a supplementary or
/// secondary record that passed the NH check).
#[derive(Debug, Clone)]
struct PendingFragment {
    /// The first record of this name that passed the read filters.
    first: MateData,
    /// Any later records of this name, kept only while the group has to wait
    /// (usually a pair completes as soon as its second record arrives).
    rest: Vec<MateData>,
    /// Whether more records of this name may still follow after two have been
    /// seen, so the fragment has to wait for the end of the input.
    hold: bool,
}

/// A splice junction motif extracted from the read sequence at an N-operation.
#[derive(Debug, Clone)]
struct JunctionMotif {
    /// 2bp donor motif (from read, e.g., "GT").
    donor: [u8; 2],
    /// 2bp acceptor motif (from read, e.g., "AG").
    acceptor: [u8; 2],
}

/// Per-mate data passed through the PE reconciliation pipeline.
///
/// Groups the per-read data needed for `process_fragment()` and
/// `process_single()`, reducing parameter counts.
#[derive(Debug, Clone)]
struct MateData {
    /// M-only aligned blocks (0-based half-open).
    m_blocks: Vec<(i32, i32)>,
    /// Genes whose exons enclose ALL M-blocks of this mate, each listed once.
    enclosing_genes: Vec<u32>,
    /// Cached per-block tree query results for this mate.
    cached_hits: Vec<CachedBlockHits>,
    /// Whether this mate is on the reverse strand (flag 0x10).
    is_reverse: bool,
    /// Whether this mate is the first read in pair (flag 0x40).
    is_first_of_pair: bool,
    /// Reference sequence id (resolved through `QualimapAccum::chrom_names`).
    tid: i32,
    /// Number of N operations (Qualimap `numReadsWithJunction` increments).
    n_op_count: usize,
    /// Junction motifs read from the sequence at N operations.
    motifs: Vec<JunctionMotif>,
    /// `(posInRef1, posInRef2)` for each N operation.
    junction_ref_positions: Vec<(i32, i32)>,
}

// ============================================================
// Qualimap counters
// ============================================================

/// Accumulated Qualimap-compatible QC counters.
///
/// These match the counters in Qualimap's `RNASeqQCAnalysis` and are output
/// in `rnaseq_qc_results.txt`.
#[derive(Debug, Clone, Default)]
pub struct QualimapCounters {
    /// Mapped records not flagged secondary (supplementary and QC-fail included).
    pub primary_alignments: u64,
    /// Mapped records flagged secondary.
    pub secondary_alignments: u64,
    /// Unmapped reads (flag 0x4).
    pub not_aligned: u64,
    /// Multi-mapped reads (NH > 1), excluded from counting.
    pub alignment_not_unique: u64,
    /// Reads assigned to exactly one gene (exonic).
    pub exonic_reads: u64,
    /// Reads not assigned to any gene and not intronic (intergenic).
    pub no_feature: u64,
    /// Reads assigned to more than one gene.
    pub ambiguous: u64,
    /// Reads with any M-block overlapping an intron.
    pub intronic_reads: u64,
    /// Reads not overlapping any exon or intron.
    pub intergenic_reads: u64,
    /// No-feature reads that overlap an exon region ("intronic/intergenic
    /// overlapping exon" in Qualimap terminology). Only counted once per
    /// read/fragment that has any M-block overlapping an exon.
    pub overlapping_exon: u64,
    /// Mapped records on an annotated sequence (Qualimap `readCount`).
    pub read_count: u64,
    /// Left mates in proper pairs (flag 0x2 + 0x40).
    pub left_proper_in_pair: u64,
    /// Right mates in proper pairs (flag 0x2 + 0x80).
    pub right_proper_in_pair: u64,
    /// Both mates with proper-pair flag set (for numberOfMappedPairs = count / 2).
    pub both_proper_in_pair: u64,
    /// Reads at splice junctions (with N-operations in CIGAR).
    pub reads_at_junctions: u64,
    /// Junction events classified as "known" (both endpoints match known exon boundaries).
    ///
    /// Matches Qualimap Java's `knownJunctions` counter: for each N-operation, if both
    /// the 5' and 3' junction positions overlap with known exon boundary positions
    /// (within ±1 tolerance), the event is "known".
    pub known_junction_events: u64,
    /// Junction events classified as "partly known" (exactly one endpoint matches).
    ///
    /// Matches Qualimap Java's `partlyKnownJunctions` counter.
    pub partly_known_junction_events: u64,
    /// Supplementary records that passed the read filters (processed like
    /// any other read, as Qualimap does).
    pub supplementary: u64,
    /// Mapped reads on a sequence with no annotated exon (Qualimap
    /// `seqNotFoundCount`, "Missing chromosome in annotation").
    pub seq_not_found: u64,
    /// SSP forward-strand estimation counter.
    pub ssp_fwd: u64,
    /// SSP reverse-strand estimation counter.
    pub ssp_rev: u64,
}

impl QualimapCounters {
    /// Merge counters from another accumulator.
    pub fn merge(&mut self, other: &QualimapCounters) {
        self.primary_alignments += other.primary_alignments;
        self.secondary_alignments += other.secondary_alignments;
        self.not_aligned += other.not_aligned;
        self.alignment_not_unique += other.alignment_not_unique;
        self.exonic_reads += other.exonic_reads;
        self.no_feature += other.no_feature;
        self.ambiguous += other.ambiguous;
        self.intronic_reads += other.intronic_reads;
        self.intergenic_reads += other.intergenic_reads;
        self.overlapping_exon += other.overlapping_exon;
        self.read_count += other.read_count;
        self.left_proper_in_pair += other.left_proper_in_pair;
        self.right_proper_in_pair += other.right_proper_in_pair;
        self.both_proper_in_pair += other.both_proper_in_pair;
        self.reads_at_junctions += other.reads_at_junctions;
        self.known_junction_events += other.known_junction_events;
        self.partly_known_junction_events += other.partly_known_junction_events;
        self.supplementary += other.supplementary;
        self.seq_not_found += other.seq_not_found;
        self.ssp_fwd += other.ssp_fwd;
        self.ssp_rev += other.ssp_rev;
    }
}

// ============================================================
// Junction motif accumulator
// ============================================================

/// Accumulated junction motif counts (donor-acceptor pairs).
#[derive(Debug, Clone, Default)]
pub struct JunctionMotifCounts {
    /// Counts keyed by (donor_2bp, acceptor_2bp) as uppercase ASCII.
    pub counts: FxHashMap<([u8; 2], [u8; 2]), u64>,
}

impl JunctionMotifCounts {
    /// Merge counts from another accumulator.
    pub fn merge(&mut self, other: &JunctionMotifCounts) {
        for (key, &count) in &other.counts {
            *self.counts.entry(*key).or_insert(0) += count;
        }
    }
}

// ============================================================
// QualimapAccum — the main accumulator
// ============================================================

/// Qualimap RNA-Seq QC accumulator.
///
/// Processes BAM records using Qualimap's counting rules and accumulates:
/// - Read/fragment classification counters
/// - Per-transcript coverage
/// - Junction motif counts
///
/// This accumulator is designed to integrate into the existing BAM pass via
/// `RseqcAccumulators`, receiving each BAM record through `process_read()`.
#[derive(Debug, Clone)]
pub struct QualimapAccum {
    /// QC counters matching Qualimap's output.
    pub counters: QualimapCounters,
    /// Per-transcript per-base coverage.
    pub coverage: TranscriptCoverage,
    /// Junction splice motif counts.
    pub junction_motifs: JunctionMotifCounts,
    /// Proper-pair records waiting for the rest of their read-name group.
    fragments: FxHashMap<Box<[u8]>, PendingFragment>,
    /// Chromosome name for each reference id seen (for deferred fragments),
    /// indexed by tid.
    chrom_names: Vec<Option<String>>,
    /// Strandedness protocol.
    stranded: Strandedness,
    /// See `QualimapResult::secondary_without_nh`.
    secondary_without_nh: bool,
}

impl QualimapAccum {
    /// Create a new Qualimap accumulator.
    pub fn new(stranded: Strandedness) -> Self {
        Self {
            counters: QualimapCounters::default(),
            coverage: TranscriptCoverage::new(),
            junction_motifs: JunctionMotifCounts::default(),
            fragments: FxHashMap::default(),
            chrom_names: Vec::new(),
            stranded,
            secondary_without_nh: false,
        }
    }

    /// Process a single BAM record.
    ///
    /// Applies Qualimap's filtering and counting logic (`ComputeCountsTask`):
    /// 1. `checkRead`: count unmapped, secondary and primary records; drop
    ///    reads on a sequence without annotated exons
    /// 2. `computeReadWeight`: drop multi-mappers (NH > 1)
    /// 3. Extract M-only CIGAR blocks
    /// 4. Single reads and non-proper pairs: assign immediately
    /// 5. Proper pairs: group by read name, assign once the group is complete
    ///
    /// # Arguments
    /// * `record` - The BAM record to process.
    /// * `chrom` - Chromosome name for this record.
    /// * `index` - The Qualimap annotation index.
    pub fn process_read(&mut self, record: &bam::Record, chrom: &str, index: &QualimapIndex) {
        let flags = record.flags();
        log::trace!(
            "QM process_read chrom={} flags={} pos={}",
            chrom,
            flags,
            record.pos()
        );

        // Skip unmapped
        if flags & BAM_FUNMAP != 0 {
            self.counters.not_aligned += 1;
            return;
        }

        // Track secondary vs primary (Qualimap ComputeCountsTask.checkRead).
        let is_secondary = flags & BAM_FSECONDARY != 0;
        if is_secondary {
            self.counters.secondary_alignments += 1;
        } else {
            self.counters.primary_alignments += 1;

            // Count left/right reads for ALL primary paired reads (not just proper pair).
            // Qualimap: leftProperInPair counts first-of-pair, rightProperInPair counts
            // second-of-pair — despite the name, they don't check the proper-pair flag.
            // bothProperInPair counts reads that ARE proper pair (used for numberOfMappedPairs).
            if flags & BAM_FPAIRED != 0 {
                if flags & BAM_FREAD1 != 0 {
                    self.counters.left_proper_in_pair += 1;
                }
                if flags & BAM_FREAD2 != 0 {
                    self.counters.right_proper_in_pair += 1;
                }
                if flags & BAM_FPROPER_PAIR != 0 {
                    self.counters.both_proper_in_pair += 1;
                }
            }
        }

        // checkRead then drops reads on a sequence with no annotated exon
        // ("Missing chromosome in annotation"), before the NH check.
        if index.exon_tree(chrom).is_none() {
            self.counters.seq_not_found += 1;
            return;
        }
        // readCount: reads that passed checkRead
        self.counters.read_count += 1;

        // Multi-mapper check (computeReadWeight). Qualimap's
        // skipSecondaryAlignments is false, so this applies to secondary
        // alignments too, and a missing NH tag counts as NH = 1.
        let nh = get_nh_tag(record);
        if nh.is_some_and(|nh| nh > 1) {
            self.counters.alignment_not_unique += 1;
            return;
        }
        // Supplementary and QC-fail records are not filtered by Qualimap.
        if flags & BAM_FSUPPLEMENTARY != 0 {
            self.counters.supplementary += 1;
        }

        // Extract M-only CIGAR blocks (replicating Qualimap's CIGAR bug where
        // offset += length for ALL operations, including I/S/H/P) AND junction
        // motifs in a single CIGAR pass, avoiding a second record.cigar() call.
        let (m_blocks, n_op_count, motifs, junction_ref_positions) =
            extract_m_blocks_and_junctions(record);

        // --- Cache tree query results for all M-blocks ---
        // Query the merged exon tree ONCE per block set and reuse the results
        // across enclosure check, coverage, overlapping-exon, and SSP.
        let cached_hits = cache_block_hits(&m_blocks, chrom, index);

        // Determine enclosing genes using cached results (with strand filtering)
        let is_reverse = flags & BAM_FREVERSE != 0;
        // SE reads lack BAM_FREAD1 (0x40), but should be treated as "first of
        // pair" for strand flip logic, matching Qualimap's getReadIntervals():
        //   boolean firstOfPair = true;
        //   if (pairedRead) { firstOfPair = read.getFirstOfPairFlag(); ... }
        //   else { if (protocol == STRAND_SPECIFIC_REVERSE) strand = !strand; }
        // See: bitbucket.org/kokonech/qualimap ComputeCountsTask.java
        let is_first_of_pair = if flags & BAM_FPAIRED != 0 {
            flags & BAM_FREAD1 != 0
        } else {
            true
        };
        let enclosing_genes =
            find_enclosing_genes_cached(&cached_hits, self.stranded, is_reverse, is_first_of_pair);

        let tid = record.tid();
        if let Ok(t) = usize::try_from(tid) {
            if t >= self.chrom_names.len() {
                self.chrom_names.resize(t + 1, None);
            }
            if self.chrom_names[t].is_none() {
                self.chrom_names[t] = Some(chrom.to_string());
            }
        }

        // Bundle per-read data for downstream use
        let data = MateData {
            m_blocks,
            enclosing_genes,
            cached_hits,
            is_reverse,
            is_first_of_pair,
            tid,
            n_op_count,
            motifs,
            junction_ref_positions,
        };

        // PE path: check BAM flags directly (no library-level paired flag needed)
        if flags & BAM_FPAIRED != 0 && flags & BAM_FPROPER_PAIR != 0 {
            // A pair is complete with its two primary records unless the name
            // may have more records that pass the filters: a supplementary
            // record (announced by the SA tag on every part of a chimeric
            // alignment), or secondary records without an NH tag, which nothing
            // announces. Holding every NH-less pair for those would keep the
            // whole input in memory, so that is done only when re-reading a BAM
            // that has them.
            let has_sa = record.has_aux(b"SA");
            if nh.is_none() && (is_secondary || (flags & BAM_FSUPPLEMENTARY != 0 && !has_sa)) {
                self.secondary_without_nh = true;
            }
            let extra_records_possible = flags & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) != 0
                || has_sa
                || (index.hold_pairs_without_nh && nh.is_none());
            self.add_to_fragment(record.qname(), data, extra_records_possible, index);
        } else {
            // SE mode or non-proper pair: processRead (numReads = 1)
            self.process_single(&data, index);
        }
    }

    /// Add a proper-pair record to its read-name group and count the group
    /// as soon as it is known to be a complete two-record fragment.
    fn add_to_fragment(
        &mut self,
        qname: &[u8],
        data: MateData,
        extra_records_possible: bool,
        index: &QualimapIndex,
    ) {
        // Look up by the borrowed name, so that only the first record of a
        // name allocates a key.
        let Some(group) = self.fragments.get_mut(qname) else {
            self.fragments.insert(
                qname.into(),
                PendingFragment {
                    first: data,
                    rest: Vec::new(),
                    hold: extra_records_possible,
                },
            );
            return;
        };
        group.hold |= extra_records_possible;
        if group.rest.is_empty() && !group.hold {
            let group = self
                .fragments
                .remove(qname)
                .expect("fragment group was just found");
            self.process_fragment(&group.first, &data, index);
        } else {
            group.rest.push(data);
        }
    }

    /// Chromosome name of a record's reference id.
    fn chrom_of(&self, tid: i32) -> &str {
        usize::try_from(tid)
            .ok()
            .and_then(|t| self.chrom_names.get(t))
            .and_then(Option::as_deref)
            .unwrap_or("")
    }

    /// Junction statistics of one record (`collectJunctionInfo`), which
    /// Qualimap gathers in `getReadIntervals` only for reads it counts.
    fn count_junctions(&mut self, data: &MateData, index: &QualimapIndex) {
        // Qualimap increments numReadsWithJunction for every N-operation,
        // even when the motif extraction guard fails. Match that behavior.
        self.counters.reads_at_junctions += data.n_op_count as u64;

        // Count junction motifs per-read, matching Qualimap which
        // calls collectJunctionInfo independently for each SAMRecord.
        for motif in &data.motifs {
            *self
                .junction_motifs
                .counts
                .entry((motif.donor, motif.acceptor))
                .or_insert(0) += 1;
        }

        // Classify junction events as known/partly known/novel using the
        // Qualimap junction location map (exon boundary positions ±1 tolerance).
        let chrom = self.chrom_of(data.tid);
        let (mut known, mut partly_known) = (0, 0);
        for &(pos_ref1, pos_ref2) in &data.junction_ref_positions {
            let j1 = index.has_junction_overlap(chrom, pos_ref1);
            let j2 = index.has_junction_overlap(chrom, pos_ref2);
            if j1 && j2 {
                known += 1;
            } else if j1 || j2 {
                partly_known += 1;
            }
            // Novel junctions (neither matches) are computed as:
            // reads_at_junctions - known - partly_known
        }
        self.counters.known_junction_events += known;
        self.counters.partly_known_junction_events += partly_known;
    }

    /// Count a two-record PE fragment (`processFragment` with two reads).
    ///
    /// Qualimap keeps the genes that enclose every M-block of both records.
    /// If exactly one gene encloses ALL M-blocks of BOTH mates → assigned.
    /// If >1 gene → ambiguous. If 0 genes → check intronic/intergenic.
    fn process_fragment(&mut self, r1: &MateData, r2: &MateData, index: &QualimapIndex) {
        self.count_junctions(r1, index);
        self.count_junctions(r2, index);

        // A record without M-blocks adds no interval, so it does not
        // constrain the genes of the fragment.
        // Only "none", "one" or "more than one" matters, so count at most two.
        let assigned_genes = match (r1.m_blocks.is_empty(), r2.m_blocks.is_empty()) {
            (false, false) => r1
                .enclosing_genes
                .iter()
                .filter(|g| r2.enclosing_genes.contains(g))
                .take(2)
                .count(),
            (false, true) => r1.enclosing_genes.len(),
            (true, false) => r2.enclosing_genes.len(),
            (true, true) => 0,
        };

        // --- Coverage: per-block, strand-independent (Qualimap model) ---
        // Use cached hits from both mates to add coverage without re-querying the tree.
        self.add_per_block_coverage_cached(&r1.m_blocks, &r1.cached_hits, index);
        self.add_per_block_coverage_cached(&r2.m_blocks, &r2.cached_hits, index);

        // Check for overlapping_exon using cached hits from both mates.
        // At most one increment per fragment.
        if check_has_overlap_not_enclosed(&r1.cached_hits)
            || check_has_overlap_not_enclosed(&r2.cached_hits)
        {
            self.counters.overlapping_exon += 1;
        }

        match assigned_genes {
            0 => {
                // No gene encloses all blocks — classify as intronic or intergenic
                let intronic = self.overlaps_intron(r1, index) || self.overlaps_intron(r2, index);
                if intronic {
                    self.counters.intronic_reads += 2;
                } else {
                    self.counters.intergenic_reads += 2;
                }
                // Qualimap: noFeature += numReads (2 for PE fragment)
                self.counters.no_feature += 2;
            }
            1 => {
                // Exactly one gene — assigned (exonic)
                // Qualimap: exonicReads += numReads (2 for PE fragment)
                self.counters.exonic_reads += 2;
            }
            _ => {
                // Multiple genes — ambiguous
                // Qualimap: ambiguous += numReads (2 for PE fragment)
                self.counters.ambiguous += 2;
            }
        }

        // SSP estimation using cached hits — avoids re-querying the tree.
        self.count_ssp_for_blocks_cached(&r1.cached_hits, r1.is_reverse, r1.is_first_of_pair);
        self.count_ssp_for_blocks_cached(&r2.cached_hits, r2.is_reverse, r2.is_first_of_pair);
    }

    /// Count a single read: SE reads and non-proper pairs (`processRead`).
    fn process_single(&mut self, data: &MateData, index: &QualimapIndex) {
        self.count_junctions(data, index);
        self.add_per_block_coverage_cached(&data.m_blocks, &data.cached_hits, index);

        // Check for overlapping_exon using cached results.
        self.check_overlapping_exon_cached(&data.cached_hits);

        match data.enclosing_genes.len() {
            0 => {
                if self.overlaps_intron(data, index) {
                    self.counters.intronic_reads += 1;
                } else {
                    self.counters.intergenic_reads += 1;
                }
                self.counters.no_feature += 1;
            }
            1 => {
                self.counters.exonic_reads += 1;
            }
            _ => {
                self.counters.ambiguous += 1;
            }
        }

        // SSP estimation using cached hits.
        self.count_ssp_for_blocks_cached(&data.cached_hits, data.is_reverse, data.is_first_of_pair);
    }

    /// Check if any M-block overlaps an exon region without being fully enclosed,
    /// using pre-computed cached block hits. Increments the counter at most once.
    fn check_overlapping_exon_cached(&mut self, cached_hits: &[CachedBlockHits]) {
        if check_has_overlap_not_enclosed(cached_hits) {
            self.counters.overlapping_exon += 1;
        }
    }

    /// Add per-transcript and merged-gene coverage, per-block, strand-independent.
    ///
    /// Uses pre-computed cached block hits to avoid redundant tree queries.
    /// Matches Qualimap's coverage model exactly: coverage is added per-block
    /// for every gene whose merged exon encloses that individual M-block.
    ///
    /// # Arguments
    /// * `m_blocks`    - M-only aligned blocks (0-based half-open).
    /// * `cached_hits` - Pre-computed tree query results per block.
    /// * `index`       - Qualimap annotation index.
    fn add_per_block_coverage_cached(
        &mut self,
        m_blocks: &[(i32, i32)],
        cached_hits: &[CachedBlockHits],
        index: &QualimapIndex,
    ) {
        for (i, &(block_start, block_end)) in m_blocks.iter().enumerate() {
            let hit = &cached_hits[i];
            let single_block = &[(block_start, block_end)];
            for &(gidx, _strand) in &hit.enclosing_genes {
                let (tx_start, _) = index.gene_transcript_ranges[gidx as usize];
                let transcripts = index.gene_transcripts(gidx);
                self.coverage
                    .add_coverage(single_block, transcripts, tx_start);
            }
        }
    }

    /// Whether any M-block of a record overlaps an intron
    /// (`collectNonFeatureMappedReadInfo`): a no-feature read is intronic if
    /// so, intergenic otherwise.
    fn overlaps_intron(&self, data: &MateData, index: &QualimapIndex) -> bool {
        let Some(intron_tree) = index.intron_tree(self.chrom_of(data.tid)) else {
            return false;
        };
        data.m_blocks.iter().any(|&(start, end)| {
            let mut found_intron = false;
            intron_tree.query(start, end, |_iv| {
                found_intron = true;
            });
            found_intron
        })
    }

    /// Count SSP votes using pre-computed cached block hits.
    ///
    /// Uses the `(gene_idx, strand)` pairs from cached hits directly — each gene
    /// appears at most once per block (deduplicated in `cache_block_hits`), so no
    /// additional deduplication is needed.
    fn count_ssp_for_blocks_cached(
        &mut self,
        cached_hits: &[CachedBlockHits],
        is_reverse: bool,
        is_first_of_pair: bool,
    ) {
        for hit in cached_hits {
            for &(_gidx, strand) in &hit.enclosing_genes {
                let same_strand = (is_reverse && strand == b'-') || (!is_reverse && strand == b'+');
                if is_first_of_pair {
                    if same_strand {
                        self.counters.ssp_fwd += 1;
                    } else {
                        self.counters.ssp_rev += 1;
                    }
                } else if same_strand {
                    self.counters.ssp_rev += 1;
                } else {
                    self.counters.ssp_fwd += 1;
                }
            }
        }
    }

    /// Count the read-name groups still open at the end of the input.
    ///
    /// Groups of exactly two records are fragments; Qualimap skips the rest
    /// (a single record whose mate was filtered out, or more than two
    /// records). Call once, after all accumulators have been merged.
    pub fn flush_unpaired(&mut self, index: &QualimapIndex) {
        let groups: Vec<PendingFragment> = self.fragments.drain().map(|(_, g)| g).collect();
        for group in groups {
            if let [r2] = group.rest.as_slice() {
                self.process_fragment(&group.first, r2, index);
            }
        }
    }

    /// Merge another `QualimapAccum` into this one.
    ///
    /// Used when combining results from parallel chromosome batches. Open
    /// read-name groups are combined and counted by `flush_unpaired`.
    pub fn merge(&mut self, other: QualimapAccum) {
        self.counters.merge(&other.counters);
        self.coverage.merge(other.coverage);
        self.junction_motifs.merge(&other.junction_motifs);
        self.secondary_without_nh |= other.secondary_without_nh;
        if other.chrom_names.len() > self.chrom_names.len() {
            self.chrom_names.resize(other.chrom_names.len(), None);
        }
        for (mine, theirs) in self.chrom_names.iter_mut().zip(other.chrom_names) {
            if mine.is_none() {
                *mine = theirs;
            }
        }
        for (qname, group) in other.fragments {
            match self.fragments.entry(qname) {
                std::collections::hash_map::Entry::Occupied(mut e) => {
                    let mine = e.get_mut();
                    mine.rest.push(group.first);
                    mine.rest.extend(group.rest);
                    mine.hold |= group.hold;
                }
                std::collections::hash_map::Entry::Vacant(e) => {
                    e.insert(group);
                }
            }
        }
    }

    /// Get the number of read names with an open fragment group.
    #[allow(dead_code)]
    pub fn unmatched_count(&self) -> usize {
        self.fragments.len()
    }

    /// Convert this accumulator into a `QualimapResult`.
    ///
    /// This should be called after all reads have been processed and
    /// `flush_unpaired()` has been called.
    pub fn into_result(mut self) -> super::QualimapResult {
        self.coverage.finalize();
        // Convert junction motif byte arrays to readable strings
        let mut junction_motifs_str = HashMap::new();
        for ((donor, acceptor), count) in &self.junction_motifs.counts {
            let motif = format!(
                "{}{}{}{}",
                donor[0] as char, donor[1] as char, acceptor[0] as char, acceptor[1] as char,
            );
            *junction_motifs_str.entry(motif).or_insert(0u64) += count;
        }

        super::QualimapResult {
            primary_alignments: self.counters.primary_alignments,
            secondary_alignments: self.counters.secondary_alignments,
            not_aligned: self.counters.not_aligned,
            alignment_not_unique: self.counters.alignment_not_unique,
            seq_not_found: self.counters.seq_not_found,
            exonic_reads: self.counters.exonic_reads,
            ambiguous_reads: self.counters.ambiguous,
            no_feature: self.counters.no_feature,
            intronic_reads: self.counters.intronic_reads,
            intergenic_reads: self.counters.intergenic_reads,
            overlapping_exon_reads: self.counters.overlapping_exon,
            read_count: self.counters.read_count,
            left_proper_in_pair: self.counters.left_proper_in_pair,
            right_proper_in_pair: self.counters.right_proper_in_pair,
            both_proper_in_pair: self.counters.both_proper_in_pair,
            reads_at_junctions: self.counters.reads_at_junctions,
            known_junction_events: self.counters.known_junction_events,
            partly_known_junction_events: self.counters.partly_known_junction_events,
            junction_motifs: junction_motifs_str,
            transcript_coverage_raw: self.coverage,
            ssp_fwd: self.counters.ssp_fwd,
            ssp_rev: self.counters.ssp_rev,
            secondary_without_nh: self.secondary_without_nh,
        }
    }
}

// ============================================================
// Helper functions
// ============================================================

/// Extract NH tag (number of reported alignments) from a BAM record.
fn get_nh_tag(record: &bam::Record) -> Option<u32> {
    crate::rna::bam_flags::get_aux_int(record, b"NH").map(|v| v as u32)
}

/// Extract M-only aligned blocks from a BAM record's CIGAR.
///
/// Returns a vector of (start, end) in 0-based half-open coordinates.
/// Only `M` (alignment match) operations are included.
///
/// Extract correct alignment blocks from a BAM record's CIGAR string.
///
/// Unlike `extract_m_blocks_and_junctions`, this function uses **correct** CIGAR semantics:
/// only M/D/N/=/X operations advance the reference position, while I/S/H/P
/// **Qualimap compatibility note:** Qualimap's Java code advances the reference
/// offset for **all** CIGAR operations, including insertions and soft-clips.
/// This is technically incorrect (I/S consume only query, not reference), but
/// we replicate it here to produce identical enclosure results. The effect is
/// that M-blocks following an I or S operation are shifted rightward by the
/// length of the I/S, which can push them past exon boundaries and change
/// the exonic/intronic classification.
///
/// Also extracts junction motifs, n_op_count, and junction reference positions
/// in the same CIGAR pass.
///
/// Returns `(m_blocks, n_op_count, motifs, junction_ref_positions)`.
/// Each junction position pair `(pos_ref1, pos_ref2)` matches Qualimap Java's
/// `posInRef1 = alignmentStart + posInRead` and `posInRef2 = posInRef1 + clippedLength`.
#[allow(
    clippy::needless_range_loop,
    clippy::type_complexity,
    unused_assignments,
    unused_variables
)]
fn extract_m_blocks_and_junctions(
    record: &bam::Record,
) -> (Vec<(i32, i32)>, usize, Vec<JunctionMotif>, Vec<(i32, i32)>) {
    let cigar = record.cigar();
    let seq = record.seq();
    let seq_len = seq.len();

    let mut blocks = Vec::new();
    let mut motifs = Vec::new();
    let mut junction_ref_positions = Vec::new();
    let mut n_op_count: usize = 0;
    let mut ref_pos = record.pos() as i32; // 0-based
    let alignment_start_1based = record.pos() as i32 + 1;
    // seq_pos tracks query position for junction motif extraction and
    // junction position calculation (Qualimap's posInRead).
    // ref_pos for extract_m_blocks uses its own tracking with the Qualimap
    // bug (I/S/H/P advance ref_pos too).
    let mut seq_pos: usize = 0;
    // Qualimap-bug ref_pos tracks the shifted position for M-block extraction.
    // Junction motif extraction uses a separate ref tracking (standard).
    // We run both in one pass by tracking seq_pos alongside ref_pos.

    for op in cigar.iter() {
        match op {
            // Qualimap only creates alignment blocks for M (match/mismatch),
            // not for = (sequence match) or X (sequence mismatch).
            Cigar::Match(len) => {
                let len = *len as i32;
                blocks.push((ref_pos, ref_pos + len));
                ref_pos += len;
                seq_pos += len as usize;
            }
            // Qualimap bug: EQ and X advance offset but don't create blocks.
            Cigar::Equal(len) | Cigar::Diff(len) => {
                ref_pos += *len as i32;
                seq_pos += *len as usize;
            }
            Cigar::RefSkip(len) => {
                // Junction motif extraction (N-operations).
                // Qualimap increments numReadsWithJunction for every N-op,
                // regardless of whether the motif can be extracted.
                n_op_count += 1;

                // Record junction reference positions for known/novel classification.
                // Matches Qualimap Java: posInRef1 = alignmentStart + posInRead,
                // posInRef2 = posInRef1 + clippedLength.
                let pos_ref1 = alignment_start_1based + seq_pos as i32;
                let pos_ref2 = pos_ref1 + *len as i32;
                junction_ref_positions.push((pos_ref1, pos_ref2));

                // Extract donor motif: 2bp at end of preceding exon in read
                // Extract acceptor motif: 2bp at start of next exon in read
                // Guard matches Qualimap: posInRead - 2 > 0, i.e. posInRead >= 3.
                // This requires at least 3 query bases before the junction.
                if seq_pos > 2 && seq_pos + 1 < seq_len {
                    let donor = [seq.encoded_base(seq_pos - 2), seq.encoded_base(seq_pos - 1)];
                    let acceptor = [seq.encoded_base(seq_pos), seq.encoded_base(seq_pos + 1)];

                    let donor_ascii = [decode_base(donor[0]), decode_base(donor[1])];
                    let acceptor_ascii = [decode_base(acceptor[0]), decode_base(acceptor[1])];

                    motifs.push(JunctionMotif {
                        donor: donor_ascii,
                        acceptor: acceptor_ascii,
                    });
                }

                ref_pos += *len as i32;
                // N does not advance query (seq_pos unchanged)
            }
            // Qualimap bug: insertions and soft-clips advance the reference
            // position even though they only consume query bases.
            Cigar::Ins(len) | Cigar::SoftClip(len) => {
                ref_pos += *len as i32;
                seq_pos += *len as usize;
            }
            Cigar::Del(len) => {
                ref_pos += *len as i32;
                // D does not advance query
            }
            Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }

    (blocks, n_op_count, motifs, junction_ref_positions)
}

/// Decode a 4-bit encoded base to ASCII uppercase.
fn decode_base(encoded: u8) -> u8 {
    match encoded {
        1 => b'A',
        2 => b'C',
        4 => b'G',
        8 => b'T',
        15 => b'N',
        _ => b'N',
    }
}

/// Check whether any cached block hit has an overlap that is not fully enclosed.
///
/// Pure predicate — does not modify any counters. Used in `process_fragment` to
/// avoid double-incrementing `overlapping_exon` when checking both mates.
fn check_has_overlap_not_enclosed(cached_hits: &[CachedBlockHits]) -> bool {
    cached_hits.iter().any(|h| h.has_overlap_not_enclosed)
}

/// Query the merged exon tree ONCE per M-block and cache the results.
///
/// This single tree query per block replaces the 4+ separate queries that were
/// previously done in `find_enclosing_genes`, `add_per_block_coverage`,
/// `check_overlapping_exon`, and `count_ssp_for_blocks`.
fn cache_block_hits(
    m_blocks: &[(i32, i32)],
    chrom: &str,
    index: &QualimapIndex,
) -> Vec<CachedBlockHits> {
    let tree = match index.merged_exon_tree(chrom) {
        Some(t) => t,
        None => {
            return m_blocks
                .iter()
                .map(|_| CachedBlockHits {
                    enclosing_genes: Vec::new(),
                    has_overlap_not_enclosed: false,
                })
                .collect();
        }
    };

    m_blocks
        .iter()
        .map(|&(block_start, block_end)| {
            let mut enclosing_genes: Vec<(u32, u8)> = Vec::new();
            let mut has_overlap_not_enclosed = false;

            tree.query(block_start, block_end, |iv| {
                let exon_start = iv.metadata.exon_start;
                let exon_end = iv.metadata.exon_end;

                // Verify actual overlap in half-open coordinates
                if exon_start >= block_end || block_start >= exon_end {
                    return; // Abutting or non-overlapping — skip
                }

                // Check enclosure
                if block_start >= exon_start && block_end <= exon_end {
                    let gene_idx = iv.metadata.gene_idx;
                    let strand = iv.metadata.strand;
                    // Deduplicate by gene_idx (a gene can have multiple
                    // merged exons enclosing the same block)
                    if !enclosing_genes.iter().any(|(g, _)| *g == gene_idx) {
                        enclosing_genes.push((gene_idx, strand));
                    }
                } else {
                    // Overlaps but does NOT enclose
                    has_overlap_not_enclosed = true;
                }
            });

            CachedBlockHits {
                enclosing_genes,
                has_overlap_not_enclosed,
            }
        })
        .collect()
}

/// Find genes whose merged exons enclose ALL M-blocks of a read, using cached hits.
///
/// Operates on pre-computed `CachedBlockHits` (which store `(gene_idx, strand)`
/// tuples) instead of querying the tree directly. A gene must enclose every
/// M-block and pass the strand filter to be included.
fn find_enclosing_genes_cached(
    cached_hits: &[CachedBlockHits],
    stranded: Strandedness,
    is_reverse: bool,
    is_first_of_pair: bool,
) -> Vec<u32> {
    if cached_hits.is_empty() {
        return Vec::new();
    }

    // Compute the effective strand of this read after protocol correction.
    // Qualimap's getReadIntervals() flips the strand of:
    //   - read1 for strand-specific-reverse (Reverse)
    //   - read2 for strand-specific-forward (Forward)
    let read_on_plus = if stranded == Strandedness::Unstranded {
        true // no filtering; handled by skipping strand check below
    } else {
        let flip = (stranded == Strandedness::Reverse && is_first_of_pair)
            || (stranded == Strandedness::Forward && !is_first_of_pair);
        if flip {
            is_reverse
        } else {
            !is_reverse
        }
    };

    // Closure: does a gene's strand match this read?
    let strand_ok = |gene_strand: u8| -> bool {
        if stranded == Strandedness::Unstranded {
            return true;
        }
        (read_on_plus && gene_strand == b'+') || (!read_on_plus && gene_strand == b'-')
    };

    // First M-block: seed candidates from strand-compatible enclosing genes
    // `cache_block_hits` lists each gene once per block, so these are unique.
    let mut candidate_genes: Vec<u32> = cached_hits[0]
        .enclosing_genes
        .iter()
        .filter(|(_, strand)| strand_ok(*strand))
        .map(|(gidx, _)| *gidx)
        .collect();

    if candidate_genes.is_empty() {
        return candidate_genes;
    }

    // Subsequent M-blocks: intersect — keep only genes that enclose every block
    for hit in &cached_hits[1..] {
        candidate_genes.retain(|gidx| {
            hit.enclosing_genes
                .iter()
                .any(|(g, strand)| g == gidx && strand_ok(*strand))
        });
        if candidate_genes.is_empty() {
            break;
        }
    }

    candidate_genes
}

/// Find genes whose merged exons enclose ALL M-blocks of a read (original version).
///
/// This non-cached version is kept for use in unit tests and the
/// `find_enclosing_genes_empty_chrom` test.
#[cfg(test)]
fn find_enclosing_genes(
    m_blocks: &[(i32, i32)],
    chrom: &str,
    index: &QualimapIndex,
    stranded: Strandedness,
    is_reverse: bool,
    is_first_of_pair: bool,
) -> Vec<u32> {
    let cached_hits = cache_block_hits(m_blocks, chrom, index);
    find_enclosing_genes_cached(&cached_hits, stranded, is_reverse, is_first_of_pair)
}

// ============================================================
// Unit tests
// ============================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_decode_base() {
        assert_eq!(decode_base(1), b'A');
        assert_eq!(decode_base(2), b'C');
        assert_eq!(decode_base(4), b'G');
        assert_eq!(decode_base(8), b'T');
        assert_eq!(decode_base(15), b'N');
        assert_eq!(decode_base(0), b'N');
    }

    #[test]
    fn test_find_enclosing_genes_empty_chrom() {
        let genes = indexmap::IndexMap::new();
        let index = QualimapIndex::from_genes(&genes);
        let result = find_enclosing_genes(
            &[(100, 200)],
            "chr1",
            &index,
            Strandedness::Unstranded,
            false,
            true,
        );
        assert!(result.is_empty());
    }

    #[test]
    fn test_counters_merge() {
        let mut c1 = QualimapCounters {
            primary_alignments: 10,
            exonic_reads: 5,
            intronic_reads: 3,
            ..Default::default()
        };

        let c2 = QualimapCounters {
            primary_alignments: 20,
            exonic_reads: 8,
            intronic_reads: 4,
            ..Default::default()
        };

        c1.merge(&c2);
        assert_eq!(c1.primary_alignments, 30);
        assert_eq!(c1.exonic_reads, 13);
        assert_eq!(c1.intronic_reads, 7);
    }

    #[test]
    fn test_junction_motif_counts_merge() {
        let mut j1 = JunctionMotifCounts::default();
        j1.counts.insert((*b"GT", *b"AG"), 5);

        let mut j2 = JunctionMotifCounts::default();
        j2.counts.insert((*b"GT", *b"AG"), 3);
        j2.counts.insert((*b"GC", *b"AG"), 1);

        j1.merge(&j2);
        assert_eq!(j1.counts[&(*b"GT", *b"AG")], 8);
        assert_eq!(j1.counts[&(*b"GC", *b"AG")], 1);
    }

    /// `tests/data/qualimap_nh` (proper pairs without NH tags): its records in
    /// coordinate order, as `(read name, chromosome, record)`, and the Qualimap
    /// index of its GTF.
    fn nh_fixture() -> (Vec<(String, String, bam::Record)>, QualimapIndex) {
        use crate::rna::bam::header::{HeaderRecord, HeaderView};
        let genes = crate::gtf::parse_gtf("tests/data/qualimap_nh/genes.gtf", &[]).unwrap();
        let sam = std::fs::read_to_string("tests/data/qualimap_nh/qualimap_nh.sam").unwrap();
        let mut header = bam::Header::new();
        for chrom in ["chr1", "chr2"] {
            header.push_record(
                HeaderRecord::new(b"SQ")
                    .push_tag(b"SN", chrom)
                    .push_tag(b"LN", "20000"),
            );
        }
        let view = HeaderView::from_header(&header);
        let mut records: Vec<_> = sam
            .lines()
            .filter(|line| !line.starts_with('@'))
            .map(|line| {
                let fields: Vec<&str> = line.split('\t').collect();
                let record = bam::Record::from_sam(&view, line.as_bytes()).unwrap();
                (fields[0].to_string(), fields[2].to_string(), record)
            })
            .collect();
        records.sort_by_key(|(_, _, r)| (r.tid(), r.pos()));
        (records, QualimapIndex::from_genes(&genes))
    }

    #[test]
    fn test_pair_without_nh_is_counted_when_both_mates_are_seen() {
        let (records, index) = nh_fixture();
        let mut accum = QualimapAccum::new(Strandedness::Unstranded);
        for (_, chrom, record) in records.iter().filter(|(name, ..)| name == "pair_plain") {
            accum.process_read(record, chrom, &index);
        }
        assert_eq!(accum.unmatched_count(), 0, "pair held without NH tags");
        assert_eq!(accum.counters.exonic_reads, 2);
    }

    #[test]
    fn test_secondary_without_nh_needs_pairs_held() {
        let (records, mut index) = nh_fixture();
        let run = |index: &QualimapIndex| {
            let mut accum = QualimapAccum::new(Strandedness::Unstranded);
            for (_, chrom, record) in &records {
                accum.process_read(record, chrom, index);
            }
            accum.flush_unpaired(index);
            accum.into_result()
        };
        assert!(run(&index).secondary_without_nh);

        index.hold_pairs_without_nh = true;
        let held = run(&index);
        assert_eq!(
            held.exonic_reads, 4,
            "only pair_plain and pair_gene3 are two-record groups"
        );
    }
}
