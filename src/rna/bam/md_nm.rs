//! NM/MD regeneration for CRAM input.
//!
//! htslib's CRAM decoder rebuilds the `NM` and `MD` tags while it reconstructs
//! the read bases from the reference (`cram_decode_seq` in `cram/cram_decode.c`),
//! so tools built on htslib see them on CRAM input even though CRAM normally does
//! not store them. noodles deliberately leaves that to the caller
//! (zaeleus/noodles#379), so this module does it for the CRAM readers.
//!
//! # When htslib does it
//!
//! `hts_open` sets `CRAM_OPT_DECODE_MD = -1` ("auto", `hts.c`) on every CRAM it
//! opens for reading. For CRAM 2.x/3.x `cram_decode_seq` treats any non-zero
//! value as "on", so each mapped record with a reference gets `MD` and `NM`
//! unless the record already carries the tag (a verbatim `MD`/`NM` in its aux
//! data, or the `cF` flags), in which case that tag is left alone. Nothing is
//! generated for unmapped records, records with no reference (`ref_id < 0`) or
//! no sequence (`CRAM_FLAG_NO_SEQ`), or slices without a reference.
//!
//! # What htslib generates
//!
//! The values follow the *features* the CRAM encoder stored, not a fresh
//! comparison, but for records written by an encoder that compares upper-cased
//! read and reference bases (htslib's does) the result is:
//!
//! * `M`, `=` and `X` operations are all treated alike, base by base. A base
//!   matches when the upper-cased read and reference bases are equal and the
//!   reference base is not `N`: `N` against `N` is a mismatch (the decoder's
//!   "N in both ref and seq is also mismatch"). IUPAC codes match only
//!   themselves. This is stricter than samtools `calmd` for nothing but the
//!   N/N case, which `calmd` also counts as a mismatch.
//! * `I` adds its length to `NM` and leaves the `MD` run length untouched.
//! * `D` closes the current run, emits `^` and the deleted reference bases,
//!   adds its length to `NM`, and restarts the run at 0 (so a mismatch right
//!   after a deletion is written `^AC0T`).
//! * `N` (splice) skips reference bases and leaves both `NM` and `MD` alone.
//! * `S`, `H` and `P` are ignored.
//! * Every mismatch is `<run><ref base>`, the run being 0 for adjacent
//!   mismatches, and the string always ends with a run length, so `MD` starts
//!   and ends with a number (`0` when needed).
//! * Bases that hang off the end of the reference add nothing to `NM` and end
//!   `MD` without a trailing run, like htslib.
//!
//! The integer type of `NM` follows htslib too (`C`, `S` or `I` by magnitude),
//! and `MD` then `NM` are appended after the record's existing tags, ahead of
//! `RG` (htslib adds the read group last).

use std::sync::Arc;

use noodles::fasta::record::Sequence;
use noodles::fasta::Repository;
use noodles::sam;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record::Flags;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::RecordBuf;

/// Which of `NM` and `MD` the CRAM readers should regenerate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct CramTags {
    /// Regenerate `NM` (edit distance).
    pub nm: bool,
    /// Regenerate `MD` (mismatch string).
    pub md: bool,
}

impl CramTags {
    /// Generate nothing.
    pub const NONE: Self = Self {
        nm: false,
        md: false,
    };
    /// Generate `NM` only.
    pub const NM: Self = Self {
        nm: true,
        md: false,
    };
    /// Generate both `NM` and `MD`.
    pub const BOTH: Self = Self { nm: true, md: true };

    /// Whether any tag is wanted.
    pub fn any(self) -> bool {
        self.nm || self.md
    }
}

/// Result of [`compute`].
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct MdNm {
    pub nm: u32,
    /// Present only when `want_md` was set.
    pub md: Option<Vec<u8>>,
}

fn push_uint(out: &mut Vec<u8>, v: i64) {
    out.extend_from_slice(v.to_string().as_bytes());
}

/// Compute NM and MD for one alignment, following htslib's CRAM decoder.
///
/// `start` is the 0-based reference position of the first aligned base and
/// `reference` the whole reference sequence. Returns `None` when the CIGAR is
/// inconsistent with the sequence length.
pub(crate) fn compute(
    ops: &[(Kind, usize)],
    start: usize,
    seq: &[u8],
    reference: &[u8],
    want_md: bool,
) -> Option<MdNm> {
    let ref_len = reference.len();
    let mut ref_pos = start;
    let mut seq_pos = 0usize;
    // Current run of matches; -1 once the alignment runs off the reference.
    let mut md_dist: i64 = 0;
    let mut nm: i64 = 0;
    let mut md: Vec<u8> = Vec::new();

    for &(kind, len) in ops {
        match kind {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                let read = seq.get(seq_pos..seq_pos + len)?;
                for (i, &b) in read.iter().enumerate() {
                    let rp = ref_pos + i;
                    if rp >= ref_len {
                        if md_dist >= 0 && want_md {
                            push_uint(&mut md, md_dist);
                        }
                        md_dist = -1;
                        continue;
                    }
                    let r = reference[rp].to_ascii_uppercase();
                    if r == b.to_ascii_uppercase() && r != b'N' {
                        if md_dist >= 0 {
                            md_dist += 1;
                        }
                    } else {
                        nm += 1;
                        if want_md {
                            push_uint(&mut md, md_dist);
                            md.push(r);
                        }
                        md_dist = 0;
                    }
                }
                seq_pos += len;
                ref_pos += len;
            }
            Kind::Insertion => {
                nm += len as i64;
                seq_pos += len;
            }
            Kind::SoftClip => seq_pos += len,
            Kind::HardClip | Kind::Pad => {}
            Kind::Skip => ref_pos += len,
            Kind::Deletion => {
                if want_md && md_dist >= 0 {
                    push_uint(&mut md, md_dist);
                }
                if ref_pos + len <= ref_len {
                    if want_md {
                        md.push(b'^');
                        md.extend(
                            reference[ref_pos..ref_pos + len]
                                .iter()
                                .map(u8::to_ascii_uppercase),
                        );
                    }
                    md_dist = 0;
                    nm += len as i64;
                } else {
                    if ref_len >= ref_pos {
                        if want_md {
                            md.push(b'^');
                            md.extend(reference[ref_pos..].iter().map(u8::to_ascii_uppercase));
                            md.push(b'0');
                        }
                        nm += (ref_len - ref_pos) as i64;
                    }
                    md_dist = -1;
                }
                ref_pos += len;
            }
        }
    }
    if seq_pos > seq.len() {
        return None;
    }
    if want_md && md_dist >= 0 {
        push_uint(&mut md, md_dist);
    }
    Some(MdNm {
        nm: nm.max(0) as u32,
        md: want_md.then_some(md),
    })
}

/// Adds missing `NM`/`MD` tags to CRAM records as they are read.
pub(crate) struct TagGenerator {
    repository: Repository,
    names: Vec<Vec<u8>>,
    /// Reference sequence of the most recently seen reference id.
    cached: Option<(usize, Option<Arc<Sequence>>)>,
}

impl TagGenerator {
    pub(crate) fn new(repository: Repository, header: &sam::Header) -> Self {
        let names = header
            .reference_sequences()
            .keys()
            .map(|name| name.to_vec())
            .collect();
        Self {
            repository,
            names,
            cached: None,
        }
    }

    fn reference(&mut self, id: usize) -> Option<&Arc<Sequence>> {
        if self.cached.as_ref().map(|(i, _)| *i) != Some(id) {
            let seq = self
                .names
                .get(id)
                .and_then(|name| self.repository.get(name))
                .and_then(|r| r.ok());
            self.cached = Some((id, seq));
        }
        self.cached.as_ref().and_then(|(_, s)| s.as_ref())
    }

    /// Add the wanted tags the record does not already carry.
    pub(crate) fn apply(&mut self, buf: &mut RecordBuf, tags: CramTags) {
        let nm_tag = Tag::EDIT_DISTANCE;
        let md_tag = Tag::MISMATCHED_POSITIONS;
        let want_nm = tags.nm && buf.data().get(&nm_tag).is_none();
        let want_md = tags.md && buf.data().get(&md_tag).is_none();
        if !(want_nm || want_md) || buf.flags().contains(Flags::UNMAPPED) {
            return;
        }
        let (Some(id), Some(start)) = (buf.reference_sequence_id(), buf.alignment_start()) else {
            return;
        };
        if buf.sequence().is_empty() || buf.cigar().as_ref().is_empty() {
            return;
        }
        let ops: Vec<(Kind, usize)> = buf
            .cigar()
            .as_ref()
            .iter()
            .map(|op| (op.kind(), op.len()))
            .collect();
        let Some(reference) = self.reference(id) else {
            return;
        };
        let Some(res) = compute(
            &ops,
            usize::from(start) - 1,
            buf.sequence().as_ref(),
            AsRef::<[u8]>::as_ref(&**reference),
            want_md,
        ) else {
            return;
        };
        let data = buf.data_mut();
        // htslib adds the read group last, after the generated tags.
        let read_group = data.remove(&Tag::READ_GROUP);
        if let Some(md) = res.md {
            data.insert(md_tag, Value::String(md.into()));
        }
        if want_nm {
            let nm = res.nm;
            let value = if nm <= u32::from(u8::MAX) {
                Value::UInt8(nm as u8)
            } else if nm <= u32::from(u16::MAX) {
                Value::UInt16(nm as u16)
            } else {
                Value::UInt32(nm)
            };
            data.insert(nm_tag, value);
        }
        if let Some((tag, rg)) = read_group {
            data.insert(tag, rg);
        }
    }
}

/// Per-reader state: which tags to add, and the reference to compute them from.
#[derive(Default)]
pub(crate) struct CramTagState {
    tags: CramTags,
    repository: Option<Repository>,
    generator: Option<TagGenerator>,
}

impl CramTagState {
    pub(crate) fn set_tags(&mut self, tags: CramTags) {
        self.tags = tags;
    }

    pub(crate) fn set_repository(&mut self, repository: Repository) {
        self.repository = Some(repository);
        self.generator = None;
    }

    /// Add the missing wanted tags to `buf`. Does nothing, and costs one
    /// branch, when no tags are wanted or no reference is loaded.
    #[inline]
    pub(crate) fn apply(&mut self, buf: &mut RecordBuf, header: &sam::Header) {
        if !self.tags.any() {
            return;
        }
        let Some(repository) = &self.repository else {
            return;
        };
        let tags = self.tags;
        self.generator
            .get_or_insert_with(|| {
                log::debug!(
                    "CRAM: regenerating NM={} MD={} from the reference",
                    tags.nm,
                    tags.md
                );
                TagGenerator::new(repository.clone(), header)
            })
            .apply(buf, tags);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ops(cigar: &str) -> Vec<(Kind, usize)> {
        let mut out = Vec::new();
        let mut n = 0usize;
        for c in cigar.bytes() {
            if c.is_ascii_digit() {
                n = n * 10 + usize::from(c - b'0');
                continue;
            }
            let kind = match c {
                b'M' => Kind::Match,
                b'I' => Kind::Insertion,
                b'D' => Kind::Deletion,
                b'N' => Kind::Skip,
                b'S' => Kind::SoftClip,
                b'H' => Kind::HardClip,
                b'P' => Kind::Pad,
                b'=' => Kind::SequenceMatch,
                b'X' => Kind::SequenceMismatch,
                _ => panic!("bad cigar"),
            };
            out.push((kind, n));
            n = 0;
        }
        out
    }

    /// (NM, MD) for a 0-based start on `reference`.
    fn run(cigar: &str, start: usize, seq: &str, reference: &str) -> (u32, String) {
        let r = compute(
            &ops(cigar),
            start,
            seq.as_bytes(),
            reference.as_bytes(),
            true,
        )
        .unwrap();
        let nm_only = compute(
            &ops(cigar),
            start,
            seq.as_bytes(),
            reference.as_bytes(),
            false,
        )
        .unwrap();
        assert_eq!(r.nm, nm_only.nm);
        assert!(nm_only.md.is_none());
        (r.nm, String::from_utf8(r.md.unwrap()).unwrap())
    }

    #[test]
    fn perfect_match() {
        assert_eq!(run("8M", 0, "ACGTACGT", "ACGTACGTTT"), (0, "8".into()));
    }

    #[test]
    fn offset_start() {
        assert_eq!(run("4M", 2, "GTAC", "ACGTACGT"), (0, "4".into()));
    }

    #[test]
    fn single_mismatch_in_middle() {
        assert_eq!(run("8M", 0, "ACGAACGT", "ACGTACGT"), (1, "3T4".into()));
    }

    #[test]
    fn leading_and_trailing_mismatch_are_zero_padded() {
        assert_eq!(run("4M", 0, "TCGA", "ACGT"), (2, "0A2T0".into()));
    }

    #[test]
    fn adjacent_mismatches_get_zero_between() {
        assert_eq!(run("6M", 0, "ACTTAC", "ACGAAC"), (2, "2G0A2".into()));
    }

    #[test]
    fn deletion_in_middle() {
        assert_eq!(run("3M2D3M", 0, "ACGACG", "ACGTTACG"), (2, "3^TT3".into()));
    }

    #[test]
    fn mismatch_right_after_deletion_gets_zero() {
        assert_eq!(run("2M1D2M", 0, "ACCC", "ACGTC"), (2, "2^G0T1".into()));
    }

    #[test]
    fn deletion_right_after_mismatch_gets_zero() {
        assert_eq!(run("2M1D1M", 0, "AAT", "ACGT"), (2, "1C0^G1".into()));
    }

    #[test]
    fn insertion_counts_in_nm_only_and_does_not_split_the_run() {
        assert_eq!(run("3M2I3M", 0, "ACGTTACG", "ACGACG"), (2, "6".into()));
    }

    #[test]
    fn splice_is_skipped_for_nm_and_md() {
        assert_eq!(run("3M4N3M", 0, "ACGACG", "ACGTTTTACG"), (0, "6".into()));
        // mismatch after the splice is placed on the right reference base
        assert_eq!(run("3M4N3M", 0, "ACGACC", "ACGTTTTACG"), (1, "5G0".into()));
    }

    #[test]
    fn clips_and_padding_are_ignored() {
        assert_eq!(run("2S4M2S", 1, "NNACGTNN", "AACGTA"), (0, "4".into()));
        assert_eq!(run("2H4M1P", 1, "ACGT", "AACGTA"), (0, "4".into()));
    }

    #[test]
    fn equal_and_x_ops_are_compared_base_by_base() {
        // `=`/`X` labels are not trusted, like htslib.
        assert_eq!(run("2=1X1=", 0, "ACTT", "ACGT"), (1, "2G1".into()));
        assert_eq!(run("2=1X1=", 0, "ACGT", "ACGT"), (0, "4".into()));
    }

    #[test]
    fn case_is_ignored() {
        assert_eq!(run("4M", 0, "acgT", "ACGt"), (0, "4".into()));
        // MD reports the reference base upper-cased
        assert_eq!(run("4M", 0, "AAGT", "acgt"), (1, "1C2".into()));
    }

    #[test]
    fn n_against_n_is_a_mismatch() {
        assert_eq!(run("4M", 0, "ACNT", "ACNT"), (1, "2N1".into()));
    }

    #[test]
    fn read_n_against_a_base_is_a_mismatch() {
        assert_eq!(run("4M", 0, "ACNT", "ACGT"), (1, "2G1".into()));
    }

    #[test]
    fn reference_n_against_a_base_is_a_mismatch() {
        assert_eq!(run("4M", 0, "ACGT", "ACNT"), (1, "2N1".into()));
    }

    #[test]
    fn iupac_matches_only_itself() {
        assert_eq!(run("4M", 0, "ACRT", "ACRT"), (0, "4".into()));
        assert_eq!(run("4M", 0, "ACRT", "ACAT"), (1, "2A1".into()));
    }

    #[test]
    fn deleted_bases_are_reported_verbatim_including_n() {
        assert_eq!(run("2M2D2M", 0, "ACAC", "ACNNAC"), (2, "2^NN2".into()));
    }

    #[test]
    fn running_off_the_reference_end_stops_md() {
        // 2 bases hang off a 4 bp reference: no NM, MD ends without a run
        assert_eq!(run("4M", 2, "GTAA", "ACGT"), (0, "2".into()));
    }

    #[test]
    fn deletion_across_the_reference_end() {
        let r = compute(&ops("2M3D"), 0, b"AC", b"ACGT", true).unwrap();
        assert_eq!(r.md.as_deref(), Some(&b"2^GT0"[..]));
        assert_eq!(r.nm, 2);
    }

    #[test]
    fn inconsistent_cigar_gives_nothing() {
        assert!(compute(&ops("8M"), 0, b"ACGT", b"ACGTACGT", true).is_none());
        assert!(compute(&ops("2S4M"), 0, b"ACGT", b"ACGTACGT", true).is_none());
    }

    #[test]
    fn mixed_alignment() {
        //            0123456789012345 67
        let reference = "AACGTTAGGTCAAGTTCC";
        // 2S ACG(match) 1I(T) TC(T match, C vs T) 2N GTC(match) 1D(A) AG(match)
        let seq = "NNACGTTCGTCAG";
        assert_eq!(
            run("2S3M1I2M2N3M1D2M", 1, seq, reference),
            (3, "4T3^A2".into())
        );
    }

    // --- tag application on RecordBuf ---

    use noodles::core::Position;
    use noodles::fasta;
    use noodles::sam::alignment::record::cigar::Op;
    use noodles::sam::header::record::value::{map::ReferenceSequence, Map};
    use std::num::NonZero;

    fn generator(reference: &str) -> TagGenerator {
        let header = sam::Header::builder()
            .add_reference_sequence(
                "chr1",
                Map::<ReferenceSequence>::new(NonZero::new(reference.len()).unwrap()),
            )
            .build();
        let repo = Repository::new(vec![fasta::Record::new(
            fasta::record::Definition::new("chr1", None),
            fasta::record::Sequence::from(reference.as_bytes().to_vec()),
        )]);
        TagGenerator::new(repo, &header)
    }

    fn mapped(seq: &str) -> RecordBuf {
        RecordBuf::builder()
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(1).unwrap())
            .set_cigar([Op::new(Kind::Match, seq.len())].into_iter().collect())
            .set_sequence(seq.as_bytes().to_vec().into())
            .build()
    }

    #[test]
    fn apply_adds_md_then_nm_after_existing_tags() {
        let mut g = generator("ACGTACGT");
        let mut buf = mapped("ACGAACGT");
        buf.data_mut().insert(Tag::new(b'X', b'Y'), Value::UInt8(7));
        g.apply(&mut buf, CramTags::BOTH);
        let tags: Vec<_> = buf
            .data()
            .iter()
            .map(|(t, _)| t.as_ref().to_vec())
            .collect();
        assert_eq!(tags, vec![b"XY".to_vec(), b"MD".to_vec(), b"NM".to_vec()]);
        assert_eq!(buf.data().get(&Tag::EDIT_DISTANCE), Some(&Value::UInt8(1)));
        assert_eq!(
            buf.data().get(&Tag::MISMATCHED_POSITIONS),
            Some(&Value::String("3T4".into()))
        );
    }

    #[test]
    fn apply_keeps_the_read_group_last() {
        let mut g = generator("ACGTACGT");
        let mut buf = mapped("ACGAACGT");
        buf.data_mut()
            .insert(Tag::READ_GROUP, Value::String("rg1".into()));
        buf.data_mut().insert(Tag::new(b'X', b'Y'), Value::UInt8(7));
        g.apply(&mut buf, CramTags::BOTH);
        let tags: Vec<_> = buf
            .data()
            .iter()
            .map(|(t, _)| t.as_ref().to_vec())
            .collect();
        assert_eq!(
            tags,
            vec![
                b"XY".to_vec(),
                b"MD".to_vec(),
                b"NM".to_vec(),
                b"RG".to_vec()
            ]
        );
    }

    #[test]
    fn apply_never_overwrites_existing_tags() {
        let mut g = generator("ACGTACGT");
        let mut buf = mapped("ACGAACGT");
        buf.data_mut().insert(Tag::EDIT_DISTANCE, Value::UInt8(9));
        g.apply(&mut buf, CramTags::BOTH);
        assert_eq!(buf.data().get(&Tag::EDIT_DISTANCE), Some(&Value::UInt8(9)));
        assert!(buf.data().get(&Tag::MISMATCHED_POSITIONS).is_some());
    }

    #[test]
    fn apply_respects_the_requested_tags() {
        let mut g = generator("ACGTACGT");
        let mut buf = mapped("ACGAACGT");
        g.apply(&mut buf, CramTags::NM);
        assert!(buf.data().get(&Tag::EDIT_DISTANCE).is_some());
        assert!(buf.data().get(&Tag::MISMATCHED_POSITIONS).is_none());
        let mut buf = mapped("ACGAACGT");
        g.apply(&mut buf, CramTags::NONE);
        assert!(buf.data().is_empty());
    }

    #[test]
    fn apply_skips_unmapped_unplaced_and_sequenceless_records() {
        let mut g = generator("ACGTACGT");
        let mut buf = mapped("ACGAACGT");
        *buf.flags_mut() = Flags::UNMAPPED;
        g.apply(&mut buf, CramTags::BOTH);
        assert!(buf.data().is_empty());

        let mut buf = mapped("ACGAACGT");
        *buf.reference_sequence_id_mut() = None;
        g.apply(&mut buf, CramTags::BOTH);
        assert!(buf.data().is_empty());

        let mut buf = mapped("ACGAACGT");
        *buf.sequence_mut() = Default::default();
        g.apply(&mut buf, CramTags::BOTH);
        assert!(buf.data().is_empty());
    }

    #[test]
    fn apply_skips_when_reference_is_missing() {
        let mut g = generator("ACGTACGT");
        let mut buf = mapped("ACGAACGT");
        *buf.reference_sequence_id_mut() = Some(5);
        g.apply(&mut buf, CramTags::BOTH);
        assert!(buf.data().is_empty());
    }

    #[test]
    fn nm_integer_width_follows_htslib() {
        let reference = "A".repeat(400);
        let seq = "C".repeat(300);
        let mut g = generator(&reference);
        let mut buf = mapped(&seq);
        g.apply(&mut buf, CramTags::NM);
        assert_eq!(
            buf.data().get(&Tag::EDIT_DISTANCE),
            Some(&Value::UInt16(300))
        );
    }
}
