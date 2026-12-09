//! Genome coverage accumulation matching `bedtools genomecov` (v2.31.1).
//!
//! The input is coordinate-sorted, so once the read cursor passes a position no
//! later read can change its depth. Each track keeps only the pending coverage
//! deltas ahead of the cursor and turns everything behind it into finished
//! depth runs, so live state is bounded by the widest read (or fragment), not
//! by chromosome length.

use std::collections::{BTreeMap, HashMap, HashSet};

use crate::config::{BigwigConfig, BigwigTrack, ReadEnd};
use crate::rna::bam;
use crate::rna::bam::record::Cigar;
use crate::rna::bam_flags::BAM_FREAD2;
use crate::Strandedness;

/// How reads become coverage; shared by every track.
#[derive(Debug, Clone, Copy, Default)]
struct CoverageMode {
    split: bool,
    du: bool,
    read_end: Option<ReadEnd>,
    fragment_size: Option<u32>,
}

/// Depth runs for one chromosome: `(end, depth)`, each starting where the
/// previous one ended (the first at 0). Past the last run the depth is 0.
type Runs = Vec<(u32, u32)>;

/// Streaming coverage for one track.
#[derive(Debug)]
pub struct TrackAccum {
    /// Which output file this track is.
    pub track: BigwigTrack,
    /// `Some(true)` keeps only reverse-strand reads (`-strand -`).
    want_reverse: Option<bool>,
    /// Finished chromosomes as `(tid, runs)`.
    chroms: Vec<(u32, Runs)>,

    // Sweep state for the active chromosome.
    size: u32,
    /// `+1` at each block start, `-1` at each half-open block end.
    deltas: BTreeMap<u32, i32>,
    runs: Runs,
    run_start: u32,
    depth: i64,
}

impl TrackAccum {
    fn new(track: BigwigTrack, stranded: Strandedness) -> Self {
        let swap = stranded == Strandedness::Reverse;
        let want_reverse = match track {
            BigwigTrack::Combined => None,
            BigwigTrack::Forward => Some(swap),
            BigwigTrack::Reverse => Some(!swap),
        };
        Self {
            track,
            want_reverse,
            chroms: Vec::new(),
            size: 0,
            deltas: BTreeMap::new(),
            runs: Vec::new(),
            run_start: 0,
            depth: 0,
        }
    }

    /// The `-strand` value bedtools needs for this track, if any.
    pub fn bedtools_strand(&self) -> Option<char> {
        self.want_reverse.map(|r| if r { '-' } else { '+' })
    }

    fn start_chrom(&mut self, size: u64) {
        self.size = size.min(u64::from(u32::MAX)) as u32;
        self.run_start = 0;
        self.depth = 0;
    }

    /// Add half-open block `[start, end)`, clipped to the chromosome.
    fn add_block(&mut self, start: u64, end: u64) {
        let end = end.min(u64::from(self.size));
        if start >= end {
            return;
        }
        *self.deltas.entry(start as u32).or_insert(0) += 1;
        *self.deltas.entry(end as u32).or_insert(0) -= 1;
    }

    /// Finalise depths below `pos`; no later read may add coverage there.
    fn flush_below(&mut self, pos: u32) {
        if self.deltas.first_key_value().is_none_or(|(&k, _)| k >= pos) {
            return;
        }
        let keep = self.deltas.split_off(&pos);
        let done = std::mem::replace(&mut self.deltas, keep);
        self.consume(done);
    }

    fn finish_chrom(&mut self, tid: u32) {
        let rest = std::mem::take(&mut self.deltas);
        self.consume(rest);
        debug_assert_eq!(self.depth, 0);
        if !self.runs.is_empty() {
            self.chroms.push((tid, std::mem::take(&mut self.runs)));
        }
    }

    /// Only net depth changes start a new run, so equal-depth neighbours
    /// merge as in bedtools' bedGraph output.
    fn consume(&mut self, deltas: BTreeMap<u32, i32>) {
        for (pos, delta) in deltas {
            if delta == 0 {
                continue;
            }
            if pos > self.run_start {
                self.runs.push((pos, self.depth as u32));
            }
            self.run_start = pos;
            self.depth += i64::from(delta);
        }
    }

    /// bedGraph intervals `(tid, start, end, depth)` in header order: positive
    /// depths only (`-bg`), or with the zero-depth spans too (`-bga`).
    pub fn intervals<'a>(
        &'a self,
        chrom_sizes: &'a [(String, u64)],
        bga: bool,
    ) -> impl Iterator<Item = (usize, u32, u32, u32)> + Clone + 'a {
        let by_tid: HashMap<u32, &Runs> = self.chroms.iter().map(|(t, r)| (*t, r)).collect();
        chrom_sizes
            .iter()
            .enumerate()
            .flat_map(move |(tid, (_, size))| {
                let runs = by_tid.get(&(tid as u32)).map_or(&[][..], |r| r.as_slice());
                let size = (*size).min(u64::from(u32::MAX)) as u32;
                let tail = runs.last().map_or(0, |&(end, _)| end);
                let mut start = 0;
                runs.iter()
                    .map(move |&(end, depth)| (std::mem::replace(&mut start, end), end, depth))
                    .chain(std::iter::once((tail, size, 0)))
                    .filter(move |&(s, e, d)| e > s && (d > 0 || bga))
                    .map(move |(s, e, d)| (tid, s, e, d))
            })
    }
}

/// Coverage accumulators for every requested track of one BAM.
#[derive(Debug)]
#[doc(hidden)]
pub struct GenomeCovAccum {
    mode: CoverageMode,
    tracks: Vec<TrackAccum>,
    tid: Option<u32>,
    last_pos: u64,
    done_tids: HashSet<u32>,
    /// Set once a read arrives out of coordinate order; the tracks are then
    /// dropped rather than written wrong.
    unsorted: bool,
    blocks: Vec<(u64, u64)>,
}

impl GenomeCovAccum {
    /// Create accumulators for the tracks `config` asks for.
    pub fn new(config: &BigwigConfig, stranded: Strandedness) -> Self {
        Self {
            mode: CoverageMode {
                split: config.split,
                du: config.du,
                read_end: config.read_end,
                fragment_size: config.fragment_size,
            },
            tracks: config
                .tracks_for(stranded)
                .into_iter()
                .map(|t| TrackAccum::new(t, stranded))
                .collect(),
            tid: None,
            last_pos: 0,
            done_tids: HashSet::new(),
            unsorted: false,
            blocks: Vec::new(),
        }
    }

    /// Merge another worker's finished accumulators into this one.
    pub fn merge(&mut self, other: Self) {
        self.unsorted |= other.unsorted;
        for (mine, theirs) in self.tracks.iter_mut().zip(other.tracks) {
            mine.chroms.extend(theirs.chroms);
        }
    }

    /// Finalise the active chromosome. Call once all reads are processed.
    pub fn finish(&mut self) {
        if let Some(tid) = self.tid.take() {
            for t in &mut self.tracks {
                t.finish_chrom(tid);
            }
            self.done_tids.insert(tid);
        }
    }

    /// Add one record. `chrom_len` is the length of reference `tid`.
    pub fn process_read(&mut self, record: &bam::Record, tid: u32, chrom_len: u64) {
        if record.is_unmapped() || self.unsorted {
            return;
        }
        let pos = record.pos().max(0) as u64;
        if self.tid != Some(tid) {
            self.finish();
            if self.done_tids.contains(&tid) {
                return self.mark_unsorted();
            }
            for t in &mut self.tracks {
                t.start_chrom(chrom_len);
            }
            self.tid = Some(tid);
        } else if pos < self.last_pos {
            return self.mark_unsorted();
        }
        self.last_pos = pos;

        coverage_blocks(record, &self.mode, &mut self.blocks);
        let is_reverse = filter_is_reverse(record, self.mode.du);
        // A reverse read extended by -fs reaches back up to fragment_size
        // before its own start, so that much must stay open.
        let lookback = self.mode.fragment_size.map_or(0, u64::from);
        let cursor = pos.saturating_sub(lookback).min(u64::from(u32::MAX)) as u32;
        for t in &mut self.tracks {
            if t.want_reverse.is_none_or(|r| r == is_reverse) {
                for &(start, end) in &self.blocks {
                    t.add_block(start, end);
                }
            }
            t.flush_below(cursor);
        }
    }

    fn mark_unsorted(&mut self) {
        self.unsorted = true;
        self.tid = None;
        for t in &mut self.tracks {
            t.chroms = Vec::new();
            t.deltas.clear();
            t.runs = Vec::new();
        }
    }

    /// Attach the header-ordered chromosome sizes. Call [`finish`](Self::finish) first.
    pub fn into_result(self, chrom_sizes: Vec<(String, u64)>) -> GenomeCovResult {
        debug_assert!(self.tid.is_none(), "into_result before finish()");
        GenomeCovResult {
            tracks: self.tracks,
            unsorted: self.unsorted,
            chrom_sizes,
        }
    }
}

/// Read strand as bedtools' `-strand` filter sees it: with `-du`, read 2 of a
/// pair whose mate is mapped counts as the opposite strand.
fn filter_is_reverse(record: &bam::Record, du: bool) -> bool {
    let flip =
        du && record.is_paired() && !record.is_mate_unmapped() && record.flags() & BAM_FREAD2 != 0;
    record.is_reverse() != flip
}

/// Reference blocks a read covers, as bedtools `CoverageBam` adds them.
/// `-fs` beats `-5`/`-3`, which beat `-split`; all three use the read's own
/// strand, never the `-du` flipped one.
fn coverage_blocks(record: &bam::Record, mode: &CoverageMode, out: &mut Vec<(u64, u64)>) {
    out.clear();
    let start = record.pos().max(0) as u64;
    let cigar = record.cigar();
    if let Some(fs) = mode.fragment_size {
        let fs = u64::from(fs);
        if record.is_reverse() {
            let end = cigar.end_pos();
            out.push((end.saturating_sub(fs), end));
        } else {
            out.push((start, start + fs));
        }
        return;
    }
    if let Some(read_end) = mode.read_end {
        let end = cigar.end_pos();
        if end > start {
            let at_start = (read_end == ReadEnd::FivePrime) != record.is_reverse();
            let p = if at_start { start } else { end - 1 };
            out.push((p, p + 1));
        }
        return;
    }
    // bedtools always breaks blocks at D (we never pass -ignoreD); N breaks
    // them only with -split.
    let mut block_start = start;
    let mut pos = start;
    for op in cigar.iter() {
        match *op {
            Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) => pos += u64::from(len),
            Cigar::RefSkip(len) if !mode.split => pos += u64::from(len),
            Cigar::Del(len) | Cigar::RefSkip(len) => {
                out.push((block_start, pos));
                pos += u64::from(len);
                block_start = pos;
            }
            Cigar::Ins(_) | Cigar::SoftClip(_) | Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
    out.push((block_start, pos));
}

/// Merged genome coverage ready for bigWig output.
#[derive(Debug)]
pub struct GenomeCovResult {
    /// One entry per requested track, in config order.
    pub tracks: Vec<TrackAccum>,
    /// The input was not coordinate-sorted, so the tracks hold nothing.
    pub unsorted: bool,
    /// Reference names and lengths in header order.
    pub chrom_sizes: Vec<(String, u64)>,
}

/// The value `bedGraphToBigWig` stores for `depth` after `bedtools genomecov
/// -scale`: bedtools multiplies in `float` and, unless the scale is exactly 1,
/// prints it with six significant digits.
pub fn scaled_depth(depth: u32, scale: f32) -> f32 {
    let value = depth as f32 * scale;
    if scale == 1.0 {
        return value;
    }
    format!("{:.5e}", f64::from(value))
        .parse::<f64>()
        .map_or(value, |v| v as f32)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SIZE: u64 = 300;

    /// Per-base depth, the obviously correct (dense) model of bedtools.
    fn dense(blocks: &[(u64, u64)], size: u64) -> Vec<u32> {
        let mut depth = vec![0u32; size as usize];
        for &(s, e) in blocks {
            for p in s..e.min(size) {
                depth[p as usize] += 1;
            }
        }
        depth
    }

    /// Dense depths to merged bedGraph intervals, as bedtools prints them.
    fn dense_bedgraph(depth: &[u32], bga: bool) -> Vec<(u32, u32, u32)> {
        let mut out = Vec::new();
        let mut i = 0;
        while i < depth.len() {
            let d = depth[i];
            let start = i;
            while i < depth.len() && depth[i] == d {
                i += 1;
            }
            if d > 0 || bga {
                out.push((start as u32, i as u32, d));
            }
        }
        out
    }

    /// Stream blocks (each as its own read, sorted by start) through a track.
    fn stream(blocks: &[(u64, u64)], size: u64, bga: bool) -> Vec<(u32, u32, u32)> {
        let mut track = TrackAccum::new(BigwigTrack::Combined, Strandedness::Unstranded);
        track.start_chrom(size);
        let mut sorted = blocks.to_vec();
        sorted.sort_by_key(|&(s, _)| s);
        for (s, e) in sorted {
            track.add_block(s, e);
            track.flush_below(s as u32);
        }
        track.finish_chrom(0);
        let sizes = [("c".to_string(), size)];
        track
            .intervals(&sizes, bga)
            .map(|(_, s, e, d)| (s, e, d))
            .collect()
    }

    #[test]
    fn test_streaming_matches_dense_model() {
        let mut state = 0x1234_5678u64;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            state >> 33
        };
        for trial in 0..300 {
            let size = 50 + next() % 150;
            let blocks: Vec<(u64, u64)> = (0..next() % 60)
                .map(|_| {
                    let s = next() % (size + 10);
                    (s, s + 1 + next() % 20)
                })
                .collect();
            for bga in [false, true] {
                assert_eq!(
                    stream(&blocks, size, bga),
                    dense_bedgraph(&dense(&blocks, size), bga),
                    "trial {trial} bga={bga}"
                );
            }
        }
    }

    #[test]
    fn test_abutting_blocks_merge() {
        assert_eq!(stream(&[(0, 5), (5, 10)], 10, false), vec![(0, 10, 1)]);
    }

    #[test]
    fn test_bga_covers_empty_chromosomes_and_gaps() {
        let mut track = TrackAccum::new(BigwigTrack::Combined, Strandedness::Unstranded);
        track.start_chrom(100);
        track.add_block(10, 20);
        track.finish_chrom(1);
        let sizes = [
            ("a".to_string(), 50),
            ("b".to_string(), 100),
            ("z".to_string(), 0),
        ];
        let got: Vec<_> = track.intervals(&sizes, true).collect();
        assert_eq!(
            got,
            vec![
                (0, 0, 50, 0),
                (1, 0, 10, 0),
                (1, 10, 20, 1),
                (1, 20, 100, 0)
            ]
        );
        let got: Vec<_> = track.intervals(&sizes, false).collect();
        assert_eq!(got, vec![(1, 10, 20, 1)]);
    }

    fn record(line: &str) -> bam::Record {
        use crate::rna::bam::header::{HeaderRecord, HeaderView};
        let mut header = bam::Header::new();
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "c")
                .push_tag(b"LN", SIZE.to_string()),
        );
        bam::Record::from_sam(&HeaderView::from_header(&header), line.as_bytes()).unwrap()
    }

    fn sam(flag: u16, pos1: u64, cigar: &str) -> bam::Record {
        let len = query_len(cigar);
        let seq = "A".repeat(len);
        let qual = "I".repeat(len);
        record(&format!(
            "r\t{flag}\tc\t{pos1}\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}"
        ))
    }

    fn query_len(cigar: &str) -> usize {
        let mut n = 0;
        let mut total = 0;
        for ch in cigar.chars() {
            if let Some(d) = ch.to_digit(10) {
                n = n * 10 + d;
            } else {
                if "MIS=X".contains(ch) {
                    total += n as usize;
                }
                n = 0;
            }
        }
        total
    }

    fn blocks(rec: &bam::Record, mode: CoverageMode) -> Vec<(u64, u64)> {
        let mut out = Vec::new();
        coverage_blocks(rec, &mode, &mut out);
        out.retain(|&(s, e)| e > s);
        out
    }

    #[test]
    fn test_blocks_split_and_deletions() {
        let rec = sam(0, 11, "2S5M3I5N4M2D3M");
        let split = CoverageMode {
            split: true,
            ..Default::default()
        };
        // bedtools GetBamBlocks: I and S are skipped, N splits only with
        // -split, D always splits.
        assert_eq!(blocks(&rec, split), vec![(10, 15), (20, 24), (26, 29)]);
        assert_eq!(
            blocks(&rec, CoverageMode::default()),
            vec![(10, 24), (26, 29)]
        );
    }

    #[test]
    fn test_blocks_read_ends() {
        let fwd = sam(0, 11, "5M10N5M");
        let rev = sam(16, 11, "5M10N5M");
        let five = CoverageMode {
            read_end: Some(ReadEnd::FivePrime),
            split: true,
            ..Default::default()
        };
        let three = CoverageMode {
            read_end: Some(ReadEnd::ThreePrime),
            ..five
        };
        assert_eq!(blocks(&fwd, five), vec![(10, 11)]);
        assert_eq!(blocks(&rev, five), vec![(29, 30)]);
        assert_eq!(blocks(&fwd, three), vec![(29, 30)]);
        assert_eq!(blocks(&rev, three), vec![(10, 11)]);
    }

    #[test]
    fn test_blocks_fragment_size() {
        let mode = CoverageMode {
            fragment_size: Some(50),
            read_end: Some(ReadEnd::FivePrime),
            split: true,
            ..Default::default()
        };
        // -fs wins over -5 and -split; forward extends right from the start,
        // reverse extends left from the end and stops at 0.
        assert_eq!(blocks(&sam(0, 101, "5M10N5M"), mode), vec![(100, 150)]);
        assert_eq!(blocks(&sam(16, 101, "5M10N5M"), mode), vec![(70, 120)]);
        assert_eq!(blocks(&sam(16, 11, "10M"), mode), vec![(0, 20)]);
    }

    #[test]
    fn test_du_flips_only_read2_with_mapped_mate() {
        // (flag, -du strand) per bedtools CoverageBam.
        let cases = [
            (65u16, false),   // read 1, forward
            (81, true),       // read 1, reverse
            (129, true),      // read 2, forward, mate mapped: flipped
            (145, false),     // read 2, reverse, mate mapped: flipped
            (137, false),     // read 2, forward, mate unmapped: not flipped
            (153, true),      // read 2, reverse, mate unmapped: not flipped
            (128 | 16, true), // read 2 flag without the paired flag: not flipped
        ];
        for (flag, want) in cases {
            let rec = sam(flag, 11, "10M");
            assert_eq!(filter_is_reverse(&rec, true), want, "flag {flag}");
            assert_eq!(
                filter_is_reverse(&rec, false),
                rec.is_reverse(),
                "flag {flag}"
            );
        }
    }

    #[test]
    fn test_track_strand_labels_swap_for_reverse_libraries() {
        let strand = |t, s| TrackAccum::new(t, s).bedtools_strand();
        assert_eq!(strand(BigwigTrack::Combined, Strandedness::Reverse), None);
        assert_eq!(
            strand(BigwigTrack::Forward, Strandedness::Forward),
            Some('+')
        );
        assert_eq!(
            strand(BigwigTrack::Reverse, Strandedness::Forward),
            Some('-')
        );
        assert_eq!(
            strand(BigwigTrack::Forward, Strandedness::Unstranded),
            Some('+')
        );
        assert_eq!(
            strand(BigwigTrack::Forward, Strandedness::Reverse),
            Some('-')
        );
        assert_eq!(
            strand(BigwigTrack::Reverse, Strandedness::Reverse),
            Some('+')
        );
    }

    fn run(
        config: &BigwigConfig,
        stranded: Strandedness,
        reads: &[bam::Record],
    ) -> GenomeCovResult {
        let mut acc = GenomeCovAccum::new(config, stranded);
        for r in reads {
            acc.process_read(r, r.tid() as u32, SIZE);
        }
        acc.finish();
        acc.into_result(vec![("c".to_string(), SIZE)])
    }

    fn track_bedgraph(result: &GenomeCovResult, i: usize) -> Vec<(u32, u32, u32)> {
        result.tracks[i]
            .intervals(&result.chrom_sizes, false)
            .map(|(_, s, e, d)| (s, e, d))
            .collect()
    }

    #[test]
    fn test_fragment_lookback_keeps_window_open() {
        // The reverse read at 101 reaches back to 70, behind the forward read
        // at 81 that was processed first.
        let config = BigwigConfig {
            fragment_size: Some(50),
            ..Default::default()
        };
        let reads = [sam(0, 81, "10M"), sam(16, 101, "20M")];
        let result = run(&config, Strandedness::Unstranded, &reads);
        assert_eq!(
            track_bedgraph(&result, 0),
            vec![(70, 80, 1), (80, 120, 2), (120, 130, 1)]
        );
    }

    #[test]
    fn test_unsorted_input_drops_tracks() {
        let reads = [sam(0, 101, "10M"), sam(0, 51, "10M")];
        let result = run(&BigwigConfig::default(), Strandedness::Unstranded, &reads);
        assert!(result.unsorted);
        assert!(track_bedgraph(&result, 0).is_empty());
    }

    #[test]
    fn test_scaled_depth_matches_bedtools_printing() {
        assert_eq!(scaled_depth(7, 1.0), 7.0);
        assert_eq!(scaled_depth(3, 0.5), 1.5);
        // float product 0.370370..., printed by bedtools as 0.37037
        assert_eq!(scaled_depth(3, 0.123_456_7), 0.37037_f64 as f32);
        assert_eq!(scaled_depth(1_234_567, 2.0), 2_469_130.0);
        // Ties round half to even, as glibc printf does.
        assert_eq!(scaled_depth(246_913, 0.5), 123_456.0);
    }
}
