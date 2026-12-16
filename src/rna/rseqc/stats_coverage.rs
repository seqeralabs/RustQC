//! Coverage distribution (`COV` section) for samtools stats output.
//!
//! samtools 1.25 counts the depth of every reference position covered by an
//! aligned block (M, = or X) of a non-secondary mapped read. Since 1.25 its
//! round buffer grows instead of wrapping (samtools PR #2379), so the
//! histogram is the exact per-position depth, computed here one contig at a
//! time. That keeps the result independent of `--threads`.
//!
//! One samtools quirk is not reproduced: when the buffer is flushed past its
//! end (a gap of at least the buffer size between read starts, or a contig
//! change), samtools leaves the depth of the buffer's last position pending.
//! That position is only covered when a read at the last start position before
//! the gap has an aligned block ending exactly one buffer size (1500 * 2^k
//! bases) after its start, so output differs only in that case.

use std::collections::VecDeque;

use rustc_hash::FxHashMap;

/// Per-position depth of the contig being read.
#[derive(Debug)]
pub(crate) struct ContigCoverage {
    tid: i32,
    /// Reference position of `depth[0]`.
    base: i64,
    depth: VecDeque<u32>,
}

impl ContigCoverage {
    pub(crate) fn new(tid: i32) -> Self {
        Self {
            tid,
            base: 0,
            depth: VecDeque::new(),
        }
    }

    pub(crate) fn tid(&self) -> i32 {
        self.tid
    }

    /// Count every position before `pos` (reads arrive in coordinate order).
    pub(crate) fn flush(&mut self, pos: i64, hist: &mut FxHashMap<u32, u64>) {
        while self.base < pos {
            let Some(d) = self.depth.pop_front() else {
                self.base = pos;
                break;
            };
            if d != 0 {
                *hist.entry(d).or_insert(0) += 1;
            }
            self.base += 1;
        }
    }

    /// Add one to the depth of `[from, to)`. Positions already counted (a read
    /// out of coordinate order) are skipped.
    pub(crate) fn insert(&mut self, from: i64, to: i64) {
        let start = (from - self.base).max(0) as usize;
        let end = (to - self.base).max(0) as usize;
        if self.depth.len() < end {
            self.depth.resize(end, 0);
        }
        for d in self.depth.range_mut(start.min(end)..end) {
            *d += 1;
        }
    }

    /// Count the rest of the contig.
    pub(crate) fn finish(mut self, hist: &mut FxHashMap<u32, u64>) {
        self.flush(i64::MAX, hist);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    /// Straight port of the samtools 1.25 round buffer over a whole BAM (one
    /// global buffer that grows by doubling, contig changes flush with -1).
    /// Reads are `(tid, [(from, to)])`.
    fn samtools_hist(reads: &[(i32, Vec<(i64, i64)>)]) -> HashMap<u32, u64> {
        let mut hist = HashMap::new();
        let (mut buf, mut start, mut rpos) = (vec![0u32; 1500], 0usize, 0i64);
        let ridx = |start: usize, size: usize, refpos: i64, p: i64| {
            (start as i64 + (p - refpos) % size as i64).rem_euclid(size as i64) as usize
        };
        let mut flush = |buf: &mut Vec<u32>, start: &mut usize, rpos: &mut i64, p: i64| {
            if p == *rpos {
                return;
            }
            let size = buf.len();
            let mut to = p;
            if p == -1 || p - *rpos >= size as i64 {
                to = *rpos + size as i64 - 1;
            }
            let ito = ridx(*start, size, *rpos, to - 1);
            let mut slots: Vec<usize> = Vec::new();
            if *start > ito {
                slots.extend(*start..size);
                slots.extend(0..=ito);
            } else {
                slots.extend(*start..=ito);
            }
            for s in slots {
                if buf[s] != 0 {
                    *hist.entry(buf[s]).or_insert(0) += 1;
                    buf[s] = 0;
                }
            }
            *start = if p == -1 {
                0
            } else {
                ridx(*start, size, *rpos, to)
            };
            *rpos = p;
        };
        let mut tid = -1;
        for (t, blocks) in reads {
            if tid == -1 || tid != *t {
                flush(&mut buf, &mut start, &mut rpos, -1);
                tid = *t;
            }
            flush(&mut buf, &mut start, &mut rpos, blocks[0].0);
            for &(from, to) in blocks {
                if to - rpos > buf.len() as i64 {
                    let mut size = buf.len();
                    while (size as i64) < to - rpos {
                        size *= 2;
                    }
                    let mut grown = buf[start..].to_vec();
                    grown.extend_from_slice(&buf[..start]);
                    grown.resize(size, 0);
                    buf = grown;
                    start = 0;
                }
                let size = buf.len();
                let mut ifrom = ridx(start, size, rpos, from);
                let ito = ridx(start, size, rpos, to);
                if ifrom > ito {
                    buf[ifrom..].iter_mut().for_each(|d| *d += 1);
                    ifrom = 0;
                }
                buf[ifrom..ito].iter_mut().for_each(|d| *d += 1);
            }
        }
        flush(&mut buf, &mut start, &mut rpos, -1);
        hist
    }

    fn rustqc_hist(reads: &[(i32, Vec<(i64, i64)>)]) -> HashMap<u32, u64> {
        let mut hist = FxHashMap::default();
        let mut cur: Option<ContigCoverage> = None;
        for (t, blocks) in reads {
            if cur.as_ref().is_some_and(|c| c.tid() != *t) {
                cur.take().unwrap().finish(&mut hist);
            }
            let c = cur.get_or_insert_with(|| ContigCoverage::new(*t));
            c.flush(blocks[0].0, &mut hist);
            for &(from, to) in blocks {
                c.insert(from, to);
            }
        }
        if let Some(c) = cur {
            c.finish(&mut hist);
        }
        hist.into_iter().collect()
    }

    #[test]
    fn long_intron_is_not_wrapped() {
        // samtools before 1.25 added the far block onto the first one.
        let reads = vec![(0, vec![(0, 50), (1500, 1550)]), (0, vec![(0, 50)])];
        let hist = rustqc_hist(&reads);
        assert_eq!(hist, samtools_hist(&reads));
        assert_eq!(hist.get(&2), Some(&50));
        assert_eq!(hist.get(&1), Some(&50));
    }

    #[test]
    fn spliced_reads_match_samtools() {
        // Pseudo-random spliced reads on three contigs, with introns past the
        // buffer size and gaps larger than it.
        let mut state = 12345u64;
        let mut next = |m: u64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) % m
        };
        let mut reads = Vec::new();
        for tid in 0..3 {
            let mut pos = next(3000) as i64;
            for _ in 0..2000 {
                let max_gap = if next(10) == 0 { 5000 } else { 40 };
                pos += next(max_gap) as i64;
                let len = 1 + next(75) as i64;
                let mut blocks = vec![(pos, pos + len)];
                if next(3) == 0 {
                    let s = pos + len + next(10_000) as i64;
                    blocks.push((s, s + 1 + next(75) as i64));
                }
                reads.push((tid, blocks));
            }
        }
        assert_eq!(rustqc_hist(&reads), samtools_hist(&reads));
    }
}
