//! Coverage at sampled positions as pysam's `pileup()` counts it.
//!
//! RSeQC's `tin.py` and `geneBody_coverage.py` both count coverage with
//! `samfile.pileup(chrom, start, end, truncate=True)` and pysam's defaults,
//! one pileup per transcript, over a region that runs from the first to the
//! last sampled position. With those defaults the pileup skips unmapped,
//! secondary, QC-fail and duplicate reads and orphans (paired reads without the
//! proper-pair flag), counts the overlapping part of a read pair once
//! (htslib's overlap hash and `tweak_overlap_quality`), leaves out bases below
//! [`PILEUP_MIN_BASE_QUALITY`] and drops reads beyond [`PILEUP_MAX_DEPTH`].
//!
//! [`Pileup`] reproduces those pileups in RustQC's single pass over the BAM.
//! The last two rules depend on which reads a region's pileup holds, so they
//! are tracked per region where regions can differ.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap, HashMap};

use crate::rna::bam;
use crate::rna::bam_flags::{
    BAM_FDUP, BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FQCFAIL, BAM_FSECONDARY, BAM_FUNMAP,
};

/// The pileup regions of a tool, and the sampled positions they count.
///
/// Regions are 0-based half-open `[start, end)`, as passed to `pileup()`;
/// positions are 1-based (pysam's `pileupcolumn.pos + 1`).
pub(crate) trait PileupRegions {
    /// Sampled positions of a chromosome as `(position, region, slot)`, sorted.
    fn positions(&self, chrom_upper: &str) -> Option<&[(u64, u32, u32)]>;
    /// Regions of a chromosome as `(start, end, region)`, sorted by start.
    fn spans(&self, chrom_upper: &str) -> Option<&[(u64, u64, u32)]>;
    /// Start of a region.
    fn region_start(&self, region: u32) -> u64;
}

/// Owned sampled positions and regions, in [`PileupRegions`] form.
#[derive(Debug, Default)]
pub(crate) struct RegionTables {
    /// Uppercased chromosome → sorted `(position, region, slot)` entries
    pub(crate) positions: HashMap<String, Vec<(u64, u32, u32)>>,
    /// Uppercased chromosome → `(start, end, region)`, sorted by start
    pub(crate) spans: HashMap<String, Vec<(u64, u64, u32)>>,
    /// Start of each region
    pub(crate) starts: Vec<u64>,
}

impl RegionTables {
    /// Add a region with its sampled positions (one slot each, in order).
    pub(crate) fn add(&mut self, chrom_upper: &str, start: u64, end: u64, positions: &[u64]) {
        let region = self.starts.len() as u32;
        self.starts.push(start);
        self.spans
            .entry(chrom_upper.to_string())
            .or_default()
            .push((start, end, region));
        let entries = self.positions.entry(chrom_upper.to_string()).or_default();
        for (slot, &pos) in positions.iter().enumerate() {
            entries.push((pos, region, slot as u32));
        }
    }

    /// Sort the tables once every region is added.
    pub(crate) fn build(&mut self) {
        self.positions.values_mut().for_each(|v| v.sort_unstable());
        self.spans.values_mut().for_each(|v| v.sort_unstable());
    }
}

impl PileupRegions for RegionTables {
    fn positions(&self, chrom_upper: &str) -> Option<&[(u64, u32, u32)]> {
        self.positions.get(chrom_upper).map(Vec::as_slice)
    }

    fn spans(&self, chrom_upper: &str) -> Option<&[(u64, u64, u32)]> {
        self.spans.get(chrom_upper).map(Vec::as_slice)
    }

    fn region_start(&self, region: u32) -> u64 {
        self.starts[region as usize]
    }
}

/// Where one pass writes its counts, as `counts[region][slot]`.
///
/// A pass shared by two tools numbers the second tool's regions after the
/// first's, so regions from `first.len()` on index `second`.
pub(crate) struct Coverage<'a> {
    first: &'a mut [Vec<u32>],
    second: &'a mut [Vec<u32>],
}

impl<'a> Coverage<'a> {
    /// The counts of a pass over one tool's regions.
    pub(crate) fn new(counts: &'a mut [Vec<u32>]) -> Self {
        Coverage {
            first: counts,
            second: &mut [],
        }
    }

    /// The counts of a pass shared by two tools.
    pub(crate) fn shared(first: &'a mut [Vec<u32>], second: &'a mut [Vec<u32>]) -> Self {
        Coverage { first, second }
    }

    /// The counter of one sampled position, or `None` for a region of a tool
    /// that is not counting in this pass.
    fn slot(&mut self, region: u32, slot: u32) -> Option<&mut u32> {
        let (region, slot) = (region as usize, slot as usize);
        let counts = match region.checked_sub(self.first.len()) {
            None => &mut self.first[region],
            Some(r) => self.second.get_mut(r)?,
        };
        counts.get_mut(slot)
    }
}

/// Minimum base quality for a base to count towards pileup coverage.
///
/// pysam's default `min_base_quality=13` makes `PileupColumn.pileups` skip
/// bases below this quality.
const PILEUP_MIN_BASE_QUALITY: u8 = 13;

/// One sampled position covered by an aligned base of a read.
#[derive(Debug, Clone, Copy)]
struct CoveredBase {
    /// Start of the range of entries in the chromosome's position list at this position
    first: u32,
    /// End (exclusive) of that range
    last: u32,
    /// Query offset of the read base aligned to this position
    qpos: u32,
}

/// pysam's default `max_depth` for `pileup()`, which it passes to htslib's
/// `bam_mplp_set_maxcnt`.
const PILEUP_MAX_DEPTH: usize = 8000;

/// What one region's pileup does with a read (htslib `bam_plp_push`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Push {
    /// The read is outside the region's region, so `fetch()` never returns it
    Absent,
    /// Dropped by the depth cap (`max_depth`)
    Dropped,
    /// Not buffered: no reference length, and the pileup is already at its position
    Silent,
    /// Buffered and piled up
    Kept,
}

/// A properly paired pileup read, as htslib's overlap hash sees it.
///
/// The hash (`overlap_push` / `overlap_remove`) is keyed by read name, so
/// supplementary copies and their mates compete for one slot. Each region
/// gets its own pileup, so the slot's history is replayed per region from the records of one name (see
/// [`overlap_partner`]).
#[derive(Debug, Clone)]
struct MateRec {
    /// Alignment start (0-based)
    pos: u64,
    /// Reference end: start plus the CIGAR's reference length (may equal `pos`)
    end: u64,
    /// End as `fetch()` sees it (at least `pos + 1`); the read is in a
    /// region's pileup iff this is above the region start
    fetch_end: u64,
    /// Pileup position when the read was pushed: reads ending before it had
    /// already left the buffer (and the hash)
    frontier: u64,
    /// Passes `overlap_push`'s checks (mate mapped on the same chromosome, not
    /// a "wild" CIGAR); others never look up or enter the hash
    candidate: bool,
    /// Stored in the hash when no entry exists (its mate is still to come)
    insertable: bool,
    /// For a read without reference length: regions starting below this
    /// value already have a read at this position, so they do not buffer it
    silent_below: u64,
    /// Depth-capped regions whose pileup dropped this read (sorted)
    dropped_in: Vec<u32>,
    /// What a tweak needs, kept only for reads that may be stored in the hash
    /// and span a sampled position
    data: Option<Box<MateData>>,
}

/// Alignment of a stored mate, for [`tweak_overlap_quality`].
#[derive(Debug, Clone, Default)]
struct MateData {
    /// Raw BAM CIGAR
    cigar: Vec<u32>,
    /// 4-bit packed read sequence, as stored in the BAM
    seq: Vec<u8>,
    /// Base qualities as stored in the BAM (what the read was counted with)
    qual: Vec<u8>,
    /// The read's covered sampled positions
    bases: Vec<CoveredBase>,
}

impl MateRec {
    /// How the pileup of a region starting at `start` handles this read.
    /// `region` names the region when its own depth-cap drops must be honoured.
    fn push_in(&self, start: u64, region: Option<u32>) -> Push {
        if self.fetch_end <= start {
            Push::Absent
        } else if region.is_some_and(|t| self.dropped_in.binary_search(&t).is_ok()) {
            Push::Dropped
        } else if start < self.silent_below {
            Push::Silent
        } else {
            Push::Kept
        }
    }
}

/// Records of one read name whose hash slot may still be in use.
#[derive(Debug, Clone, Default)]
struct MateGroup {
    /// Records in BAM order
    recs: Vec<MateRec>,
    /// Largest `end` of the records: once the pileup has moved past it, every
    /// record has left the buffer and the slot is empty in every region
    max_end: u64,
}

/// Replay htslib's overlap hash for one read name in the pileup of the
/// region starting at `start`, and return the earlier record that the
/// last record of `recs` is paired with (`tweak_overlap_quality(a, b)`), if any.
///
/// The pileup only sees reads overlapping the region. A record leaves the
/// buffer, and empties the slot (`overlap_remove` is by name), once the pileup
/// has moved past its end; a later record is pushed after that iff its
/// frontier is beyond that end. A record dropped by the depth cap also empties
/// the slot.
fn overlap_partner(
    recs: &[MateRec],
    start: u64,
    region: Option<u32>,
    gone: &mut Vec<bool>,
) -> Option<usize> {
    let last = recs.len().checked_sub(1)?;
    gone.clear();
    gone.resize(recs.len(), false);
    let mut slot: Option<usize> = None;
    for (i, x) in recs.iter().enumerate() {
        for (h, r) in recs[..i].iter().enumerate() {
            if !gone[h] && r.end < x.frontier && r.push_in(start, region) == Push::Kept {
                gone[h] = true;
                slot = None;
            }
        }
        match x.push_in(start, region) {
            Push::Kept if x.candidate => {
                if let Some(a) = slot {
                    if i == last {
                        return Some(a);
                    }
                    slot = None;
                } else if x.insertable {
                    slot = Some(i);
                }
            }
            Push::Dropped => slot = None,
            _ => {}
        }
    }
    None
}

/// A read name whose [`MateGroup`] can be forgotten once the pileup is past
/// `end`. Ordered by `end` alone: comparing names as well would add a `memcmp`
/// to every heap step, and the order among equal ends does not matter.
#[derive(Debug, Clone)]
struct MateExpiry {
    /// The group's `max_end` when this entry was made
    end: u64,
    /// Read name (the `mates` key)
    qname: Vec<u8>,
}

impl PartialEq for MateExpiry {
    fn eq(&self, other: &Self) -> bool {
        self.end == other.end
    }
}

impl Eq for MateExpiry {}

impl PartialOrd for MateExpiry {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for MateExpiry {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.end.cmp(&other.end)
    }
}

/// Which earlier record the newest record of a group is paired with, for
/// every region that can contain both.
struct Pairing {
    /// Transcript-start thresholds where the outcome may change (sorted)
    thresholds: Vec<u64>,
    /// Partner for regions starting in `[thresholds[j-1], thresholds[j])`
    by_class: Vec<Option<usize>>,
    /// Partner for depth-capped regions that dropped one of the records
    overrides: Vec<(u32, Option<usize>)>,
}

impl Pairing {
    fn new(recs: &[MateRec], gone: &mut Vec<bool>) -> Self {
        let mut thresholds: Vec<u64> = recs
            .iter()
            .flat_map(|r| [r.fetch_end, r.silent_below])
            .filter(|&v| v > 0)
            .collect();
        thresholds.sort_unstable();
        thresholds.dedup();
        let by_class = (0..=thresholds.len())
            .map(|j| {
                let start = if j == 0 { 0 } else { thresholds[j - 1] };
                overlap_partner(recs, start, None, gone)
            })
            .collect();
        let mut capped: Vec<u32> = recs
            .iter()
            .flat_map(|r| r.dropped_in.iter().copied())
            .collect();
        capped.sort_unstable();
        capped.dedup();
        let overrides = capped.into_iter().map(|t| (t, None)).collect();
        Pairing {
            thresholds,
            by_class,
            overrides,
        }
    }

    /// Fill in the partners of the depth-capped regions.
    fn resolve_overrides(
        &mut self,
        recs: &[MateRec],
        index: &impl PileupRegions,
        gone: &mut Vec<bool>,
    ) {
        for (t, partner) in &mut self.overrides {
            let start = index.region_start(*t);
            *partner = overlap_partner(recs, start, Some(*t), gone);
        }
    }

    /// Partner of the newest record in the pileup of `region`.
    fn partner(&self, region: u32, start: u64) -> Option<usize> {
        if let Ok(k) = self.overrides.binary_search_by_key(&region, |o| o.0) {
            return self.overrides[k].1;
        }
        self.by_class[self.thresholds.partition_point(|&v| v <= start)]
    }

    /// Distinct partners over all regions.
    fn partners(&self) -> Vec<usize> {
        let mut out: Vec<usize> = self
            .by_class
            .iter()
            .chain(self.overrides.iter().map(|o| &o.1))
            .flatten()
            .copied()
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }
}

/// Pileup state of one region whose depth may reach `max_depth`.
///
/// htslib drops a read when the pileup is already at its start position and
/// holds more than `max_depth` reads (`bam_plp_push`: `mp->cnt > maxcnt`,
/// where the count includes one spare node). Which reads that drops depends on
/// the region, so such regions track their buffer here.
#[derive(Debug, Clone)]
struct CappedPileup {
    /// Region end (reads starting here or later are not fetched)
    end: u64,
    /// Position of the last read pushed, if the pileup is at it
    last_pos: Option<u64>,
    /// Ends of the buffered reads
    ends: BinaryHeap<Reverse<u64>>,
    /// Largest end of a dropped read (the pileup differs while it would still be buffered)
    dropped_until: Option<u64>,
}

impl CappedPileup {
    /// `bam_plp_push` for a read of this region.
    fn push(&mut self, pos: u64, end: u64) -> Push {
        if self.last_pos != Some(pos) {
            // First read at this position: never dropped. Reads ending before
            // it leave the buffer once the pileup moves here.
            self.last_pos = Some(pos);
            while self.ends.peek().is_some_and(|e| e.0 < pos) {
                self.ends.pop();
            }
            self.ends.push(Reverse(end));
            Push::Kept
        } else if self.ends.len() + 1 > PILEUP_MAX_DEPTH {
            self.dropped_until = Some(self.dropped_until.map_or(end, |d| d.max(end)));
            Push::Dropped
        } else if end > pos {
            self.ends.push(Reverse(end));
            Push::Kept
        } else {
            Push::Silent
        }
    }
}

/// One mate as seen by [`tweak_overlap_quality`].
struct MateView<'a> {
    /// Alignment start (0-based)
    pos: i64,
    /// Raw BAM CIGAR
    cigar: &'a [u32],
    /// 4-bit packed read sequence
    seq: &'a [u8],
    /// Base qualities, rewritten in place
    qual: &'a mut [u8],
}

/// BAM CIGAR operation codes used by the htslib port below.
const CIGAR_MATCH: u32 = 0;
const CIGAR_INS: u32 = 1;
const CIGAR_DEL: u32 = 2;
const CIGAR_REF_SKIP: u32 = 3;
const CIGAR_SOFT_CLIP: u32 = 4;
const CIGAR_HARD_CLIP: u32 = 5;
const CIGAR_PAD: u32 = 6;
const CIGAR_EQUAL: u32 = 7;
const CIGAR_DIFF: u32 = 8;

/// Outcome of a CIGAR cursor step (htslib returns BAM_CMATCH, -1 or -2).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Step {
    /// Positioned on an aligned (M/=/X) base
    Match,
    /// End of the CIGAR, or the requested position is not covered
    End,
    /// Unexpected CIGAR operation
    Error,
}

/// Position within a CIGAR, ported from htslib's `cigar_iref2iseq_set` /
/// `cigar_iref2iseq_next` (htslib 1.24, as bundled with pysam 0.24).
struct CigarCursor<'a> {
    /// Raw BAM CIGAR operations
    ops: &'a [u32],
    /// Index of the current operation (htslib's `*cigar` pointer)
    k: usize,
    /// Offset within the current operation
    icig: i64,
    /// Query offset of the current base
    iseq: i64,
    /// Reference offset of the current base relative to the alignment start
    iref: i64,
}

impl<'a> CigarCursor<'a> {
    /// Position on the first aligned base at or after reference offset `target`
    /// (`cigar_iref2iseq_set`).
    fn set(ops: &'a [u32], target: i64) -> (Self, Step) {
        let mut c = CigarCursor {
            ops,
            k: 0,
            icig: 0,
            iseq: 0,
            iref: 0,
        };
        let mut pos = target;
        if pos < 0 {
            return (c, Step::End);
        }
        while let Some(&op) = c.ops.get(c.k) {
            let ncig = (op >> 4) as i64;
            match op & 0xf {
                CIGAR_SOFT_CLIP | CIGAR_INS => {
                    c.k += 1;
                    c.iseq += ncig;
                    c.icig = 0;
                }
                CIGAR_HARD_CLIP | CIGAR_PAD => {
                    c.k += 1;
                    c.icig = 0;
                }
                CIGAR_MATCH | CIGAR_EQUAL | CIGAR_DIFF => {
                    pos -= ncig;
                    if pos < 0 {
                        c.icig = ncig + pos;
                        c.iseq += c.icig;
                        c.iref += c.icig;
                        return (c, Step::Match);
                    }
                    c.k += 1;
                    c.iseq += ncig;
                    c.icig = 0;
                    c.iref += ncig;
                }
                CIGAR_DEL | CIGAR_REF_SKIP => {
                    pos = (pos - ncig).max(0);
                    c.k += 1;
                    c.icig = 0;
                    c.iref += ncig;
                }
                _ => return (c, Step::Error),
            }
        }
        c.iseq = -1;
        (c, Step::End)
    }

    /// Step to the next aligned base (`cigar_iref2iseq_next`).
    fn next(&mut self) -> Step {
        while let Some(&op) = self.ops.get(self.k) {
            let ncig = (op >> 4) as i64;
            match op & 0xf {
                CIGAR_MATCH | CIGAR_EQUAL | CIGAR_DIFF => {
                    if self.icig >= ncig - 1 {
                        self.icig = -1;
                        self.k += 1;
                        continue;
                    }
                    self.iseq += 1;
                    self.icig += 1;
                    self.iref += 1;
                    return Step::Match;
                }
                CIGAR_DEL | CIGAR_REF_SKIP => {
                    self.k += 1;
                    self.iref += ncig;
                    self.icig = -1;
                }
                CIGAR_INS | CIGAR_SOFT_CLIP => {
                    self.k += 1;
                    self.iseq += ncig;
                    self.icig = -1;
                }
                CIGAR_HARD_CLIP | CIGAR_PAD => {
                    self.k += 1;
                    self.icig = -1;
                }
                _ => return Step::Error,
            }
        }
        self.iseq = -1;
        self.iref = -1;
        Step::End
    }

    /// Whether the operation before the current one is a deletion
    /// (htslib: `cigar > bam_get_cigar(b) && bam_cigar_op(cigar[-1]) == BAM_CDEL`).
    fn after_deletion(&self) -> bool {
        self.k > 0
            && self
                .ops
                .get(self.k - 1)
                .is_some_and(|op| op & 0xf == CIGAR_DEL)
    }
}

/// htslib's `__ac_X31_hash_string` followed by `__ac_Wang_hash` (khash.h).
fn htslib_name_hash(qname: &[u8]) -> u32 {
    let mut h: u32 = 0;
    if let Some((&first, rest)) = qname.split_first() {
        h = first as i8 as u32;
        if h != 0 {
            for &c in rest {
                if c == 0 {
                    break;
                }
                h = (h << 5).wrapping_sub(h).wrapping_add(c as i8 as u32);
            }
        }
    }
    let mut key = h;
    key = key.wrapping_add(!(key << 15));
    key ^= key >> 10;
    key = key.wrapping_add(key << 3);
    key ^= key >> 6;
    key = key.wrapping_add(!(key << 11));
    key ^= key >> 16;
    key
}

/// 4-bit base code at query offset `i` of a packed BAM sequence (`bam_seqi`).
fn seqi(seq: &[u8], i: i64) -> u8 {
    let byte = seq.get((i >> 1) as usize).copied().unwrap_or(0);
    if i & 1 == 0 {
        byte >> 4
    } else {
        byte & 0xf
    }
}

/// `x * 0.8` truncated to a quality byte, as C's implicit double-to-uint8 conversion.
fn scale_qual(q: u8) -> u8 {
    (q as f64 * 0.8) as u8
}

/// Port of htslib 1.24's `tweak_overlap_quality`, which the pileup engine runs
/// when the second mate of an overlapping pair arrives (pysam's default
/// `ignore_overlaps=True`). Qualities are rewritten in place.
///
/// Where both mates align to the same reference base, one mate (chosen by a
/// hash of the read name for matching bases, else the higher quality) keeps the
/// summed or 0.8-scaled quality and the other gets 0. Inside a deletion of one
/// mate the other mate's bases are scaled or zeroed. The walk skips positions
/// after a reference skip (`N`), so those keep both bases, exactly as htslib.
///
/// # Arguments
/// * `a` - The first (left) mate
/// * `b` - The second mate
/// * `qname` - The read name (selects which mate keeps matching bases)
fn tweak_overlap_quality(a: &mut MateView, b: &mut MateView, qname: &[u8]) {
    let mut iref = b.pos;
    let (mut ac, mut a_ret) = CigarCursor::set(a.cigar, iref - a.pos);
    if a_ret != Step::Match {
        return;
    }
    let (mut bc, mut b_ret) = CigarCursor::set(b.cigar, iref - b.pos);
    if b_ret != Step::Match {
        return;
    }

    let (amul, bmul): (u8, u8) = if htslib_name_hash(qname) & 1 != 0 {
        (1, 0)
    } else {
        (0, 1)
    };
    let a_len = a.qual.len() as i64;
    let b_len = b.qual.len() as i64;
    // Quality index guard: htslib only bounds-checks `iseq > l_qseq`
    let idx = |i: i64, len: i64| -> Option<usize> { (i >= 0 && i < len).then_some(i as usize) };

    loop {
        while a_ret == Step::Match && ac.iref >= 0 && ac.iref < iref - a.pos {
            a_ret = ac.next();
        }
        if a_ret != Step::Match {
            return;
        }
        while b_ret == Step::Match && bc.iref >= 0 && bc.iref < iref - b.pos {
            b_ret = bc.next();
        }
        if b_ret != Step::Match {
            return;
        }
        iref = iref.max(ac.iref + a.pos).max(bc.iref + b.pos);
        iref += 1;

        if ac.iref + a.pos != bc.iref + b.pos {
            if ac.iref + a.pos < bc.iref + b.pos && bc.after_deletion() {
                // Deletion in b: catch a up, scaling or zeroing its qualities
                loop {
                    if let Some(i) = idx(ac.iseq, a_len) {
                        a.qual[i] = if amul != 0 { scale_qual(a.qual[i]) } else { 0 };
                    }
                    if ac.next() != Step::Match {
                        return;
                    }
                    if ac.iref + a.pos >= bc.iref + b.pos {
                        break;
                    }
                }
            } else if ac.after_deletion() {
                // Deletion in a: catch b up
                loop {
                    if let Some(i) = idx(bc.iseq, b_len) {
                        b.qual[i] = if bmul != 0 { scale_qual(b.qual[i]) } else { 0 };
                    }
                    if bc.next() != Step::Match {
                        return;
                    }
                    if bc.iref + b.pos >= ac.iref + a.pos {
                        break;
                    }
                }
            } else {
                // Anything else (e.g. reference skip) is not handled by htslib
                continue;
            }
        }

        if ac.iseq > a_len || bc.iseq > b_len {
            return;
        }
        let (Some(ai), Some(bi)) = (idx(ac.iseq, a_len), idx(bc.iseq, b_len)) else {
            return;
        };
        let (qa, qb) = (a.qual[ai], b.qual[bi]);
        if seqi(a.seq, ac.iseq) == seqi(b.seq, bc.iseq) {
            let sum = (qa as u32 + qb as u32).min(200) as u8;
            a.qual[ai] = amul * sum;
            b.qual[bi] = bmul * sum;
        } else if qa > qb {
            a.qual[ai] = scale_qual(qa);
            b.qual[bi] = 0;
        } else if qa < qb {
            b.qual[bi] = scale_qual(qb);
            a.qual[ai] = 0;
        } else {
            a.qual[ai] = if amul != 0 { scale_qual(qa) } else { 0 };
            b.qual[bi] = if bmul != 0 { scale_qual(qb) } else { 0 };
        }
    }
}

/// An aligned (M/=/X) block of a read.
#[derive(Debug, Clone, Copy)]
struct AlignedBlock {
    /// Reference start (0-based, inclusive)
    ref_start: u64,
    /// Reference end (0-based, exclusive)
    ref_end: u64,
    /// Query offset of the block's first base
    query_start: u64,
}

/// `from + slice[from..].partition_point(pred)`, found by galloping forward
/// from `from`. The per-contig cursors move a short way per read, so this
/// costs O(log distance) instead of a search over the rest of the contig.
fn advance_cursor<T>(slice: &[T], from: usize, mut pred: impl FnMut(&T) -> bool) -> usize {
    let rest = &slice[from..];
    // Grow `hi` until `rest[hi - 1]` fails the predicate (or runs off the
    // end); everything before `hi / 2` is then known to pass it.
    let mut hi = 1;
    while hi <= rest.len() && pred(&rest[hi - 1]) {
        hi *= 2;
    }
    let lo = hi / 2;
    let hi = hi.min(rest.len());
    from + lo + rest[lo..hi].partition_point(pred)
}

/// Fill `buf` with the aligned blocks of a BAM record's CIGAR, reusing the
/// existing Vec capacity to avoid per-read heap allocation.
///
/// # Returns
/// The reference end of the alignment (0-based, exclusive), including
/// deletions and skipped regions.
fn fill_aligned_blocks(record: &bam::Record, buf: &mut Vec<AlignedBlock>) -> u64 {
    use crate::rna::bam::record::Cigar;

    buf.clear();
    let mut pos = record.pos().max(0) as u64;
    let mut qpos = 0u64;

    for op in record.cigar().iter() {
        match op {
            Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) => {
                buf.push(AlignedBlock {
                    ref_start: pos,
                    ref_end: pos + *len as u64,
                    query_start: qpos,
                });
                pos += *len as u64;
                qpos += *len as u64;
            }
            Cigar::Del(len) | Cigar::RefSkip(len) => {
                pos += *len as u64;
            }
            Cigar::Ins(len) | Cigar::SoftClip(len) => {
                qpos += *len as u64;
            }
            Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
    pos
}

/// Per-worker pileup state over the regions of a [`PileupRegions`] index.
///
/// Reads must arrive coordinate-sorted, each chromosome in one piece (as one
/// counting worker sees them). Counts go into the caller's coverage vectors,
/// so accumulators that merge by addition stay independent of the thread count.
#[derive(Debug, Clone, Default)]
pub(crate) struct Pileup {
    /// Per region: true if any pileup read spans a sampled position (aligned,
    /// deleted or skipped). pysam then yields a pileup column there. Only
    /// kept for the first `num_regions` regions (those of [`Pileup::new`]).
    pub(crate) has_column: Vec<bool>,
    /// Reusable scratch buffer for aligned blocks, avoids per-read allocation.
    blocks_buf: Vec<AlignedBlock>,
    /// Reusable scratch buffer for the current read's covered sampled bases.
    covered_buf: Vec<CoveredBase>,
    /// Reusable scratch buffer for [`overlap_partner`].
    gone_buf: Vec<bool>,
    /// Last chromosome seen -- used to detect chromosome transitions and
    /// reset the per-chromosome state below.
    cursor_chrom: String,
    /// Cursor into the chromosome's spans: spans before it start at or before
    /// the last read start.
    cursor_span: usize,
    /// Regions whose span contains the last read start: (end, region).
    active: Vec<(u64, u32)>,
    /// Cursor into the chromosome's positions. Each read's alignment start is
    /// >= the previous read's, so we search forward from here.
    cursor_pos: usize,
    /// Start of the last pileup read (the position the pileups are at).
    plp_pos: Option<u64>,
    /// Largest fetch end of the pileup reads at `plp_pos` so far.
    plp_pos_reach: u64,
    /// Every pileup read that may still be buffered by some region's pileup:
    /// (end, fetch end, silent_below). An upper bound on any region's buffer,
    /// and the source for [`CappedPileup`]s.
    plp_buf: BinaryHeap<Reverse<(u64, u64, u64)>>,
    /// Regions whose pileup may hit the depth cap, by index.
    capped: BTreeMap<u32, CappedPileup>,
    /// Properly paired pileup reads whose hash slot may be in use, by name.
    mates: HashMap<Vec<u8>, MateGroup>,
    /// `mates` entries by `max_end`, to forget a group once the pileup has
    /// moved past it.
    mates_by_end: BinaryHeap<Reverse<MateExpiry>>,
    /// Buffers of forgotten `mates` entries, reused to save allocations
    /// (every properly paired read gets an entry).
    spare: Spare,
}

/// Cleared buffers kept for reuse by [`Pileup`].
#[derive(Debug, Clone, Default)]
struct Spare {
    /// Read name buffers (`mates` keys and [`MateExpiry`] names)
    names: Vec<Vec<u8>>,
    /// Empty groups
    groups: Vec<MateGroup>,
    /// Stored mate alignments
    data: Vec<MateData>,
}

impl Spare {
    /// A buffer holding `qname`.
    fn name(&mut self, qname: &[u8]) -> Vec<u8> {
        let mut name = self.names.pop().unwrap_or_default();
        name.clear();
        name.extend_from_slice(qname);
        name
    }

    /// Keep the buffers of a forgotten group.
    fn recycle(&mut self, name: Vec<u8>, mut group: MateGroup) {
        self.names.push(name);
        self.data
            .extend(group.recs.drain(..).filter_map(|r| r.data.map(|d| *d)));
        group.max_end = 0;
        self.groups.push(group);
    }
}

impl Pileup {
    /// Create the pileup state for an index with `num_regions` regions.
    pub(crate) fn new(num_regions: usize) -> Self {
        Pileup {
            has_column: vec![false; num_regions],
            ..Default::default()
        }
    }

    /// Merge another worker's column flags into this one.
    pub(crate) fn merge(&mut self, other: &Pileup) {
        for (a, b) in self.has_column.iter_mut().zip(&other.has_column) {
            *a |= b;
        }
    }

    /// Add a read's coverage to `coverage`.
    ///
    /// Unmapped, secondary and QC-fail reads are ignored. For every other read
    /// on an indexed chromosome, `on_fetch` is called first with the regions
    /// whose span contains the read start, as `(end, region)` (`fetch()` still
    /// returns duplicates and orphans, which the pileup then skips).
    pub(crate) fn process_read<I: PileupRegions>(
        &mut self,
        record: &bam::Record,
        chrom_upper: &str,
        index: &I,
        mut coverage: Coverage,
        on_fetch: impl FnOnce(&[(u64, u32)]),
    ) {
        let flags = record.flags();
        if flags & (BAM_FUNMAP | BAM_FQCFAIL | BAM_FSECONDARY) != 0 {
            return;
        }

        // Reset the per-chromosome state on chromosome transition.
        if chrom_upper != self.cursor_chrom {
            self.cursor_chrom.clear();
            self.cursor_chrom.push_str(chrom_upper);
            self.cursor_span = 0;
            self.active.clear();
            self.cursor_pos = 0;
            self.plp_pos = None;
            self.plp_pos_reach = 0;
            self.plp_buf.clear();
            self.capped.clear();
            self.mates.clear();
            self.mates_by_end.clear();
        }

        let (Some(chrom_positions), Some(chrom_spans)) =
            (index.positions(chrom_upper), index.spans(chrom_upper))
        else {
            return;
        };

        // pysam reports `aligned_read.pos` (the leftmost reference position).
        let read_start = record.pos().max(0) as u64;

        // Regions whose span contains the read start (start <= read_start <
        // end). Reads are coordinate-sorted, so spans only enter (in start
        // order) and leave.
        let span_end = advance_cursor(chrom_spans, self.cursor_span, |s| s.0 <= read_start);
        for &(_, end, region) in &chrom_spans[self.cursor_span..span_end] {
            self.active.push((end, region));
        }
        self.cursor_span = span_end;
        self.active.retain(|&(end, _)| end > read_start);
        on_fetch(&self.active);

        // Advance the position cursor to the first sampled position past the
        // read start (1-based P is in the read's span iff P > read_start).
        // Reads are coordinate-sorted, so this only moves forward.
        self.cursor_pos = advance_cursor(chrom_positions, self.cursor_pos, |p| p.0 <= read_start);

        // Reads that pysam's pileup never sees (default `stepper="all"`
        // flag filter and `ignore_orphans=True`).
        let is_paired = flags & BAM_FPAIRED != 0;
        if flags & BAM_FDUP != 0 || (is_paired && flags & BAM_FPROPER_PAIR == 0) {
            return;
        }

        // Reference end as htslib's pileup computes it (raw CIGAR reference
        // length, may be 0), and as fetch() does (at least one base).
        let read_end = fill_aligned_blocks(record, &mut self.blocks_buf);
        let fetch_end = read_end.max(read_start + 1);

        // --- Pileup position: what every region's pileup has done before
        // this read is pushed.
        let first_at_pos = self.plp_pos != Some(read_start);
        let frontier = if first_at_pos {
            self.plp_pos.unwrap_or(0)
        } else {
            read_start
        };
        if first_at_pos {
            self.plp_pos = Some(read_start);
            self.plp_pos_reach = 0;
            while self.plp_buf.peek().is_some_and(|r| r.0 .0 < read_start) {
                self.plp_buf.pop();
            }
            let hot = self.plp_buf.len() + 1 > PILEUP_MAX_DEPTH;
            self.capped.retain(|_, c| {
                c.end > read_start && (hot || c.dropped_until.is_some_and(|d| d >= read_start))
            });
        }
        while self.mates_by_end.peek().is_some_and(|e| e.0.end < frontier) {
            if let Some(Reverse(MateExpiry { end, qname })) = self.mates_by_end.pop() {
                if self.mates.get(&qname).is_some_and(|g| g.max_end == end) {
                    if let Some((name, group)) = self.mates.remove_entry(&qname) {
                        self.spare.recycle(name, group);
                    }
                }
                self.spare.names.push(qname);
            }
        }

        // --- Depth cap. A region's pileup holds a subset of `plp_buf`, so
        // no pileup can drop this read unless `plp_buf` is over the cap. Those
        // that could start tracking their own buffer here.
        if !first_at_pos && self.plp_buf.len() + 1 > PILEUP_MAX_DEPTH {
            let lo = chrom_spans.partition_point(|s| s.0 <= read_start);
            let hi = lo + chrom_spans[lo..].partition_point(|s| s.0 < fetch_end);
            let fresh: Vec<(u64, u64, u32)> = self
                .active
                .iter()
                .map(|&(end, region)| (index.region_start(region), end, region))
                .chain(chrom_spans[lo..hi].iter().copied())
                .filter(|&(_, _, region)| !self.capped.contains_key(&region))
                .collect();
            for (start, end, region) in fresh {
                let ends = self
                    .plp_buf
                    .iter()
                    .filter(|r| r.0 .1 > start && start >= r.0 .2)
                    .map(|r| Reverse(r.0 .0))
                    .collect();
                let last_pos = (self.plp_pos_reach > start).then_some(read_start);
                self.capped.insert(
                    region,
                    CappedPileup {
                        end,
                        last_pos,
                        ends,
                        dropped_until: None,
                    },
                );
            }
        }
        let mut dropped_in: Vec<u32> = Vec::new();
        for (&region, c) in self.capped.iter_mut() {
            if index.region_start(region) < fetch_end
                && c.push(read_start, read_end) == Push::Dropped
            {
                dropped_in.push(region);
            }
        }
        let silent_below = if read_end == read_start {
            self.plp_pos_reach
        } else {
            0
        };
        self.plp_buf
            .push(Reverse((read_end, fetch_end, silent_below)));
        self.plp_pos_reach = self.plp_pos_reach.max(fetch_end);

        // --- Coverage. Walk the sampled positions inside the read's reference
        // span (read_start, read_end]. Every one gets a pileup column; those
        // inside an aligned block are covered by one of the read's bases.
        let kept_in =
            |region: u32| dropped_in.is_empty() || dropped_in.binary_search(&region).is_err();
        self.covered_buf.clear();
        let mut in_span = false;
        let mut block_idx = 0;
        let mut i = self.cursor_pos;
        while i < chrom_positions.len() && chrom_positions[i].0 <= read_end {
            in_span = true;
            let pos = chrom_positions[i].0;
            let mut j = i;
            while j < chrom_positions.len() && chrom_positions[j].0 == pos {
                if kept_in(chrom_positions[j].1) {
                    if let Some(c) = self.has_column.get_mut(chrom_positions[j].1 as usize) {
                        *c = true;
                    }
                }
                j += 1;
            }

            // Aligned blocks are sorted; skip blocks that end before pos.
            let ref0 = pos - 1;
            while block_idx < self.blocks_buf.len() && self.blocks_buf[block_idx].ref_end <= ref0 {
                block_idx += 1;
            }
            if let Some(block) = self.blocks_buf.get(block_idx) {
                if block.ref_start <= ref0 {
                    self.covered_buf.push(CoveredBase {
                        first: i as u32,
                        last: j as u32,
                        qpos: (block.query_start + (ref0 - block.ref_start)) as u32,
                    });
                }
            }
            i = j;
        }

        // Count this read's bases with its own qualities; overlap tweaks
        // below correct them. A read without qualities (`*`) has 0xFF in the
        // BAM, which htslib uses as is.
        let missing_quals;
        let quals = match record.qual() {
            [] => {
                missing_quals = vec![0xFF; record.seq_len()];
                &missing_quals[..]
            }
            quals => quals,
        };
        for b in &self.covered_buf {
            if quals.get(b.qpos as usize).copied().unwrap_or(0) >= PILEUP_MIN_BASE_QUALITY {
                for &(_, region, slot) in &chrom_positions[b.first as usize..b.last as usize] {
                    if kept_in(region) {
                        if let Some(c) = coverage.slot(region, slot) {
                            *c += 1;
                        }
                    }
                }
            }
        }

        // --- Overlapping mates (`ignore_overlaps=True`). Only properly
        // paired reads enter htslib's overlap hash.
        if flags & BAM_FPROPER_PAIR == 0 {
            return;
        }
        let mtid = record.mtid();
        let mpos = record.mpos();
        let rec = MateRec {
            pos: read_start,
            end: read_end,
            fetch_end,
            frontier,
            candidate: flags & BAM_FMUNMAP == 0
                && !(mtid >= 0 && mtid != record.tid())
                && !(record.insert_size().unsigned_abs() >= 2 * record.seq_len() as u64
                    && mpos >= read_end as i64),
            insertable: mpos >= record.pos() || (is_paired && mpos == -1),
            silent_below,
            dropped_in,
            data: None,
        };
        let qname = record.qname();
        if !self.mates.contains_key(qname) {
            let group = self.spare.groups.pop().unwrap_or_default();
            self.mates.insert(self.spare.name(qname), group);
        }
        let Some(group) = self.mates.get_mut(qname) else {
            return;
        };
        let could_pair = rec.candidate && group.recs.iter().any(|r| r.candidate && r.insertable);
        let store = rec.candidate && rec.insertable && in_span;
        if rec.end > group.max_end || group.recs.is_empty() {
            group.max_end = group.max_end.max(rec.end);
            self.mates_by_end.push(Reverse(MateExpiry {
                end: group.max_end,
                qname: self.spare.name(qname),
            }));
        }
        group.recs.push(rec);

        if could_pair && in_span {
            let recs = &group.recs;
            let mut pairing = Pairing::new(recs, &mut self.gone_buf);
            pairing.resolve_overrides(recs, index, &mut self.gone_buf);
            for a in pairing.partners() {
                let Some(first) = recs[a].data.as_deref() else {
                    continue;
                };
                // Rewrite both reads' qualities as htslib does, then move each
                // affected base's count in the regions where they pair.
                let mut a_qual = first.qual.clone();
                let mut b_qual = quals.to_vec();
                tweak_overlap_quality(
                    &mut MateView {
                        pos: recs[a].pos as i64,
                        cigar: &first.cigar,
                        seq: &first.seq,
                        qual: &mut a_qual,
                    },
                    &mut MateView {
                        pos: record.pos(),
                        cigar: &record.raw_cigar(),
                        seq: record.seq().encoded_bytes(),
                        qual: &mut b_qual,
                    },
                    qname,
                );
                let passes = |q: &[u8], b: &CoveredBase| {
                    q.get(b.qpos as usize).copied().unwrap_or(0) >= PILEUP_MIN_BASE_QUALITY
                };
                for (bases, before, after) in [
                    (&first.bases, &first.qual[..], &a_qual[..]),
                    (&self.covered_buf, quals, &b_qual[..]),
                ] {
                    for b in bases {
                        let (was, now) = (passes(before, b), passes(after, b));
                        if was == now {
                            continue;
                        }
                        for &(_, region, slot) in
                            &chrom_positions[b.first as usize..b.last as usize]
                        {
                            if pairing.partner(region, index.region_start(region)) != Some(a) {
                                continue;
                            }
                            let Some(c) = coverage.slot(region, slot) else {
                                continue;
                            };
                            if now {
                                *c += 1;
                            } else {
                                *c -= 1;
                            }
                        }
                    }
                }
            }
        }

        // Keep what a later read of this name needs to tweak this one.
        if store {
            if let Some(last) = group.recs.last_mut() {
                let mut data = self.spare.data.pop().unwrap_or_default();
                data.cigar.clear();
                data.cigar
                    .extend(record.cigar().iter().map(|op| op.encode()));
                data.seq.clear();
                data.seq.extend_from_slice(record.seq().encoded_bytes());
                data.qual.clear();
                data.qual.extend_from_slice(quals);
                data.bases.clear();
                data.bases.extend_from_slice(&self.covered_buf);
                last.data = Some(Box::new(data));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn advance_cursor_matches_partition_point() {
        let mut x: u64 = 0x2545_f491_4f6c_dd1d;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for len in 0..70 {
            let mut v: Vec<u64> = (0..len).map(|_| next() % 50).collect();
            v.sort_unstable();
            for from in 0..=len {
                for key in 0..52 {
                    let want = from + v[from..].partition_point(|&p| p <= key);
                    assert_eq!(advance_cursor(&v, from, |&p| p <= key), want);
                }
            }
        }
    }

    /// Pack an ACGT string into BAM 4-bit encoding.
    fn pack_seq(seq: &str) -> Vec<u8> {
        let code = |c: u8| match c {
            b'A' => 1u8,
            b'C' => 2,
            b'G' => 4,
            b'T' => 8,
            _ => 15,
        };
        seq.as_bytes()
            .chunks(2)
            .map(|p| (code(p[0]) << 4) | p.get(1).map_or(0, |&c| code(c)))
            .collect()
    }

    /// Raw BAM CIGAR operation.
    fn cig(op: u32, len: u32) -> u32 {
        (len << 4) | op
    }

    /// Run `tweak_overlap_quality` on two mates and return their new qualities.
    #[allow(clippy::too_many_arguments)]
    fn tweak(
        a_pos: i64,
        a_cigar: &[u32],
        a_seq: &str,
        a_q: u8,
        b_pos: i64,
        b_cigar: &[u32],
        b_seq: &str,
        b_q: u8,
        qname: &[u8],
    ) -> (Vec<u8>, Vec<u8>) {
        let (a_packed, b_packed) = (pack_seq(a_seq), pack_seq(b_seq));
        let mut a_qual = vec![a_q; a_seq.len()];
        let mut b_qual = vec![b_q; b_seq.len()];
        tweak_overlap_quality(
            &mut MateView {
                pos: a_pos,
                cigar: a_cigar,
                seq: &a_packed,
                qual: &mut a_qual,
            },
            &mut MateView {
                pos: b_pos,
                cigar: b_cigar,
                seq: &b_packed,
                qual: &mut b_qual,
            },
            qname,
        );
        (a_qual, b_qual)
    }

    #[test]
    fn test_htslib_name_hash_parity() {
        // Which mate keeps the summed quality of matching overlapping bases, as
        // observed with pysam 0.24.1 (htslib 1.24): odd hash = first mate.
        for (name, first_keeps) in [
            ("pair1", false),
            ("pair2", true),
            ("pair3", false),
            ("pair4", false),
            ("SRR5665260.26358182", true),
            ("read/1", true),
        ] {
            assert_eq!(
                htslib_name_hash(name.as_bytes()) & 1 == 1,
                first_keeps,
                "hash parity for {name}"
            );
        }
    }

    #[test]
    fn test_tweak_overlap_matching_and_mismatching_bases() {
        let m10 = [cig(CIGAR_MATCH, 10)];
        // Matching bases (Q10 + Q10): one mate gets 20, the other 0, at the 5
        // overlapping positions; bases outside the overlap are untouched.
        let (a, b) = tweak(
            200,
            &m10,
            "CCCCCCCCCC",
            10,
            205,
            &m10,
            "CCCCCCCCCC",
            10,
            b"x",
        );
        for i in 0..5 {
            assert_eq!(a[i], 10, "a outside overlap");
            assert_eq!(b[5 + i], 10, "b outside overlap");
            assert_eq!(a[5 + i].max(b[i]), 20);
            assert_eq!(a[5 + i].min(b[i]), 0);
        }
        // Mismatching bases: the higher quality keeps 0.8 * q (truncated)
        let (a, b) = tweak(
            300,
            &m10,
            "GGGGGGGGGG",
            17,
            305,
            &m10,
            "TTTTTTTTTT",
            16,
            b"x",
        );
        assert_eq!((a[5], b[0]), (13, 0));
        let (a, b) = tweak(
            300,
            &m10,
            "GGGGGGGGGG",
            16,
            305,
            &m10,
            "TTTTTTTTTT",
            16,
            b"x",
        );
        assert_eq!(a[5].max(b[0]), 12);
        assert_eq!(a[5].min(b[0]), 0);
    }

    #[test]
    fn test_tweak_overlap_after_ref_skip_and_deletion() {
        // First mate 5M100xN/D50M at 1000 (second block starts at 1105), second
        // mate 20M at 1104. Observed with pysam 0.24.1: after N the first base of
        // the block keeps both qualities; after D the walk catches up instead.
        let a_seq = "A".repeat(55);
        let b_seq = "A".repeat(20);
        let b_cigar = [cig(CIGAR_MATCH, 20)];

        let a_cigar = [
            cig(CIGAR_MATCH, 5),
            cig(CIGAR_REF_SKIP, 100),
            cig(CIGAR_MATCH, 50),
        ];
        let (a, b) = tweak(1000, &a_cigar, &a_seq, 30, 1104, &b_cigar, &b_seq, 30, b"x");
        // Ref 1105 = a[5], b[1]: untouched
        assert_eq!((a[5], b[1]), (30, 30));
        // Ref 1106 = a[6], b[2]: de-duplicated
        assert_eq!(a[6].min(b[2]), 0);
        assert_eq!(a[6].max(b[2]), 60);

        let a_cigar = [
            cig(CIGAR_MATCH, 5),
            cig(CIGAR_DEL, 100),
            cig(CIGAR_MATCH, 50),
        ];
        let (a, b) = tweak(1000, &a_cigar, &a_seq, 30, 1104, &b_cigar, &b_seq, 30, b"x");
        // Ref 1104 is inside a's deletion: b's base is scaled or zeroed
        assert!(b[0] == 24 || b[0] == 0, "b in deletion: {}", b[0]);
        // Ref 1105 is de-duplicated
        assert_eq!(a[5].min(b[1]), 0);
        assert_eq!(a[5].max(b[1]), 60);
    }
}
