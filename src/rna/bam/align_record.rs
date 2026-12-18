//! BAM record wrapper with a rust-htslib-compatible API backed by noodles.

use std::borrow::Cow;
use std::io;

use anyhow::{Context, Result};
use noodles::bam as noodles_bam;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record::Flags;
use noodles::sam::alignment::record::MappingQuality;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::Record as AlignmentRecord;
use noodles::sam::alignment::RecordBuf;

use super::cigar::{decode_op_from_op, Cigar, CigarStringView};

/// SAM/BAM auxiliary tag value (integer variants used by RustQC).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Aux {
    U8(u8),
    U16(u16),
    U32(u32),
    I8(i8),
    I16(i16),
    I32(i32),
}

/// Sequence view with htslib-compatible base encoding.
pub struct Seq<'a> {
    seq_packed: &'a [u8],
    seq_len: usize,
}

impl<'a> Seq<'a> {
    pub fn len(&self) -> usize {
        self.seq_len
    }

    pub fn is_empty(&self) -> bool {
        self.seq_len == 0
    }

    /// BAM 4-bit encoded sequence bytes for samtools-compatible CHK checksums.
    pub fn encoded_bytes(&self) -> &[u8] {
        let nbytes = self.seq_len.div_ceil(2);
        &self.seq_packed[..nbytes.min(self.seq_packed.len())]
    }

    /// BAM 4-bit encoded base at `i` (A=1, C=2, G=4, T=8, N=15).
    pub fn encoded_base(&self, i: usize) -> u8 {
        if i >= self.seq_len {
            return 15;
        }
        let byte = self.seq_packed[i / 2];
        if i.is_multiple_of(2) {
            byte >> 4
        } else {
            byte & 0x0f
        }
    }

    pub fn as_bytes(&self) -> Vec<u8> {
        (0..self.seq_len)
            .map(|i| b"=ACMGRSVTWYHKDBN"[self.encoded_base(i) as usize])
            .collect()
    }
}

/// A BAM alignment record with rust-htslib-compatible accessors.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    inner: RecordBuf,
    seq_packed: Vec<u8>,
    cigar_cache: Vec<Cigar>,
}

impl Default for Record {
    fn default() -> Self {
        Self::new()
    }
}

impl Record {
    pub fn new() -> Self {
        Self {
            inner: RecordBuf::default(),
            seq_packed: Vec::new(),
            cigar_cache: Vec::new(),
        }
    }

    pub fn set_buf(&mut self, buf: RecordBuf, seq_packed: Vec<u8>) {
        self.inner = buf;
        self.seq_packed = seq_packed;
        self.refresh_caches();
    }

    fn refresh_caches(&mut self) {
        self.cigar_cache.clear();
        self.cigar_cache.extend(
            self.inner
                .cigar()
                .as_ref()
                .iter()
                .map(|&op| decode_op_from_op(op)),
        );
    }

    /// Overwrite this record with `bam`, reusing every internal buffer.
    ///
    /// The reader keeps one `Record` for the whole scan, so after the first few
    /// reads no per-record allocation is left for the fixed-size fields (name,
    /// CIGAR, sequence, qualities, packed sequence, decoded CIGAR). Only tag
    /// values that own heap data (strings, arrays) still allocate.
    pub(crate) fn fill_from_bam(
        &mut self,
        header: &noodles::sam::Header,
        bam: &noodles_bam::Record,
    ) -> Result<()> {
        self.inner
            .try_clone_from_alignment_record(header, bam)
            .context("failed to convert BAM record")?;
        self.check_reference_ids(header)?;
        self.seq_packed.clear();
        self.seq_packed.extend_from_slice(bam.sequence().as_bytes());
        self.refresh_caches();
        Ok(())
    }

    /// Fail on a reference ID the header does not define.
    ///
    /// BAM stores reference IDs as raw integers and noodles does not check
    /// them against the header, so a corrupt record could otherwise drive
    /// per-reference tables (idxstats) to an enormous allocation. htslib
    /// rejects such records too.
    fn check_reference_ids(&self, header: &noodles::sam::Header) -> Result<()> {
        let n_refs = header.reference_sequences().len();
        let ids = [
            ("reference", self.inner.reference_sequence_id()),
            ("mate reference", self.inner.mate_reference_sequence_id()),
        ];
        for (field, id) in ids {
            if let Some(id) = id.filter(|&id| id >= n_refs) {
                let name = self.inner.name().map(|n| n.to_string());
                anyhow::bail!(
                    "BAM record {} has {field} ID {id}, but the header defines only {n_refs} \
                     reference sequences",
                    name.as_deref().unwrap_or("*"),
                );
            }
        }
        Ok(())
    }

    /// Overwrite this record with a generic alignment record (SAM), reusing buffers.
    pub(crate) fn fill_from_alignment(
        &mut self,
        header: &noodles::sam::Header,
        alignment: &dyn AlignmentRecord,
    ) -> Result<()> {
        self.inner
            .try_clone_from_alignment_record(header, alignment)
            .context("failed to clone alignment record")?;
        // BAM stores one length for both fields, but SAM spells them out
        // separately and noodles accepts a mismatch. htslib rejects it with
        // "SEQ and QUAL are of different length"; do the same rather than
        // index past the end of the qualities later on.
        let (seq_len, qual_len) = (
            self.inner.sequence().len(),
            self.inner.quality_scores().as_ref().len(),
        );
        if qual_len != 0 && qual_len != seq_len {
            let name = self.inner.name().map(|n| n.to_string());
            anyhow::bail!(
                "SAM record {} has {seq_len} bases in SEQ but {qual_len} in QUAL",
                name.as_deref().unwrap_or("*"),
            );
        }
        pack_ascii_sequence_into(self.inner.sequence().as_ref(), &mut self.seq_packed);
        self.refresh_caches();
        self.unmap_if_unplaced();
        Ok(())
    }

    /// A SAM record flagged as mapped but with POS 0 has no position. htslib
    /// warns "mapped query cannot have zero coordinate; treated as unmapped",
    /// sets the unmapped flag and drops the reference; samtools then counts
    /// the read as unmapped. Do the same, so no tool sees a mapped read
    /// without a position.
    fn unmap_if_unplaced(&mut self) {
        if !self.is_unmapped() && self.inner.alignment_start().is_none() {
            log::debug!(
                "SAM record {}: mapped query cannot have zero coordinate; treated as unmapped",
                self.inner
                    .name()
                    .map(|n| n.to_string())
                    .as_deref()
                    .unwrap_or("*"),
            );
            self.inner.flags_mut().insert(Flags::UNMAPPED);
            *self.inner.reference_sequence_id_mut() = None;
        }
    }

    pub(crate) fn from_buf(buf: RecordBuf, seq_packed: Option<Vec<u8>>) -> Self {
        let seq_packed = seq_packed.unwrap_or_else(|| pack_ascii_sequence(buf.sequence().as_ref()));
        let mut record = Self {
            inner: buf,
            seq_packed,
            cigar_cache: Vec::new(),
        };
        record.refresh_caches();
        record
    }

    pub fn flags(&self) -> u16 {
        self.inner.flags().bits()
    }

    pub fn tid(&self) -> i32 {
        self.inner
            .reference_sequence_id()
            .map(|id| id as i32)
            .unwrap_or(-1)
    }

    pub fn pos(&self) -> i64 {
        self.inner
            .alignment_start()
            .map(|p| i64::try_from(usize::from(p) - 1).unwrap_or(-1))
            .unwrap_or(-1)
    }

    pub fn mtid(&self) -> i32 {
        self.inner
            .mate_reference_sequence_id()
            .map(|id| id as i32)
            .unwrap_or(-1)
    }

    pub fn mpos(&self) -> i64 {
        self.inner
            .mate_alignment_start()
            .map(|p| i64::try_from(usize::from(p) - 1).unwrap_or(-1))
            .unwrap_or(-1)
    }

    pub fn mapq(&self) -> u8 {
        self.inner
            .mapping_quality()
            .map(|mq| mq.get())
            .unwrap_or(255)
    }

    pub(crate) fn set_missing_unmapped_mapq_to_zero(&mut self) {
        if self.is_unmapped() && self.inner.mapping_quality().is_none() {
            *self.inner.mapping_quality_mut() = Some(MappingQuality::MIN);
        }
    }

    pub fn qname(&self) -> &[u8] {
        self.inner.name().map(|n| n.as_ref()).unwrap_or(b"*")
    }

    pub fn seq_len(&self) -> usize {
        self.inner.sequence().len()
    }

    pub fn insert_size(&self) -> i64 {
        i64::from(self.inner.template_length())
    }

    pub fn cigar(&self) -> CigarStringView<'_> {
        CigarStringView::borrowed(&self.cigar_cache, self.pos().max(0) as u64)
    }

    /// BAM-encoded CIGAR operations (`len << 4 | op`), as htslib stores them.
    pub fn raw_cigar(&self) -> Vec<u32> {
        self.cigar_cache.iter().map(Cigar::encode).collect()
    }

    pub fn seq(&self) -> Seq<'_> {
        Seq {
            seq_packed: &self.seq_packed,
            seq_len: self.inner.sequence().len(),
        }
    }

    pub fn qual(&self) -> &[u8] {
        self.inner.quality_scores().as_ref()
    }

    /// Base qualities with one value per base. A record stored without
    /// qualities (`*` in SAM) gets 0xFF for every base: that is what htslib
    /// returns, and what samtools and pysam then count.
    pub fn qual_or_missing(&self) -> Cow<'_, [u8]> {
        let qual = self.qual();
        if qual.is_empty() && self.seq_len() > 0 {
            Cow::Owned(vec![0xFF; self.seq_len()])
        } else {
            Cow::Borrowed(qual)
        }
    }

    pub fn aux(&self, tag: &[u8]) -> Result<Aux, io::Error> {
        if tag.len() != 2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "aux tag must be 2 bytes",
            ));
        }
        let tag = Tag::new(tag[0], tag[1]);
        match self.inner.data().get(&tag) {
            Some(Value::Int8(v)) => Ok(Aux::I8(*v)),
            Some(Value::Int16(v)) => Ok(Aux::I16(*v)),
            Some(Value::Int32(v)) => Ok(Aux::I32(*v)),
            Some(Value::UInt8(v)) => Ok(Aux::U8(*v)),
            Some(Value::UInt16(v)) => Ok(Aux::U16(*v)),
            Some(Value::UInt32(v)) => Ok(Aux::U32(*v)),
            Some(_) => Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "non-integer aux tag",
            )),
            None => Err(io::Error::new(io::ErrorKind::NotFound, "aux tag not found")),
        }
    }

    /// Whether the record has the aux tag, whatever the type of its value.
    pub fn has_aux(&self, tag: &[u8]) -> bool {
        match tag {
            [a, b] => self.inner.data().get(&Tag::new(*a, *b)).is_some(),
            _ => false,
        }
    }

    pub fn is_paired(&self) -> bool {
        self.inner.flags().is_segmented()
    }

    pub fn is_reverse(&self) -> bool {
        self.inner.flags().is_reverse_complemented()
    }

    pub fn is_first_in_template(&self) -> bool {
        self.inner.flags().is_first_segment()
    }

    pub fn is_unmapped(&self) -> bool {
        self.inner.flags().is_unmapped()
    }

    pub fn is_mate_unmapped(&self) -> bool {
        self.inner.flags().is_mate_unmapped()
    }

    pub fn is_secondary(&self) -> bool {
        self.inner.flags().is_secondary()
    }

    pub fn is_supplementary(&self) -> bool {
        self.inner.flags().is_supplementary()
    }

    pub fn is_quality_check_failed(&self) -> bool {
        self.inner.flags().is_qc_fail()
    }
}
fn pack_ascii_sequence(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len().div_ceil(2));
    pack_ascii_sequence_into(seq, &mut out);
    out
}

fn pack_ascii_sequence_into(seq: &[u8], out: &mut Vec<u8>) {
    // Full htslib `seq_nt16_table` mapping (the inverse of the `=ACMGRSVTWYHKDBN`
    // decode table), so IUPAC ambiguity codes round-trip through SAM/CRAM packing
    // and produce samtools-identical CHK checksums. Unknown bytes fall back to N.
    const TABLE: [u8; 256] = {
        let mut t = [15u8; 256];
        let symbols = b"=ACMGRSVTWYHKDBN";
        let mut code = 0usize;
        while code < symbols.len() {
            let upper = symbols[code];
            t[upper as usize] = code as u8;
            // Map the lowercase variant of each letter to the same code.
            if upper.is_ascii_uppercase() {
                t[upper.to_ascii_lowercase() as usize] = code as u8;
            }
            code += 1;
        }
        t
    };
    out.clear();
    for chunk in seq.chunks(2) {
        let l = TABLE[chunk[0] as usize];
        let r = chunk.get(1).map(|b| TABLE[*b as usize]).unwrap_or(0);
        out.push((l << 4) | r);
    }
}

pub(crate) fn alignment_to_record(
    header: &noodles::sam::Header,
    alignment: &dyn AlignmentRecord,
) -> Result<Record> {
    let mut record = Record::new();
    record.fill_from_alignment(header, alignment)?;
    Ok(record)
}

/// Export for writer tests that need BAM bytes from a SAM line.
pub(crate) fn record_buf_for_writer(record: &Record) -> &RecordBuf {
    &record.inner
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn packs_all_iupac_codes_losslessly() {
        // The full set of IUPAC symbols, in htslib 4-bit code order, must pack
        // and decode back unchanged (the inverse of the `=ACMGRSVTWYHKDBN` table).
        let seq = b"=ACMGRSVTWYHKDBN".to_vec();
        let packed = pack_ascii_sequence(&seq);
        let view = Seq {
            seq_packed: &packed,
            seq_len: seq.len(),
        };
        assert_eq!(view.as_bytes(), seq);
        for code in 0u8..16 {
            assert_eq!(view.encoded_base(code as usize), code);
        }
    }

    #[test]
    fn has_aux_finds_tags_of_any_type() {
        use noodles::sam::alignment::record_buf::Data;
        let data: Data = [
            (Tag::new(b'S', b'A'), Value::from("chr1,100,+,50M,255,0;")),
            (Tag::new(b'N', b'H'), Value::from(1u8)),
        ]
        .into_iter()
        .collect();
        let mut record = Record::new();
        record.set_buf(RecordBuf::builder().set_data(data).build(), Vec::new());
        assert!(record.has_aux(b"SA"));
        assert!(record.aux(b"SA").is_err(), "aux() only reads integer tags");
        assert!(record.has_aux(b"NH"));
        assert!(!record.has_aux(b"XS"));
        assert!(!record.has_aux(b"SAX"));
    }

    #[test]
    fn packs_lowercase_like_uppercase() {
        assert_eq!(
            pack_ascii_sequence(b"acgtnmrn"),
            pack_ascii_sequence(b"ACGTNMRN")
        );
    }

    #[test]
    fn packs_odd_length_trailing_nibble_is_zero() {
        // Odd-length sequences leave the final low nibble as 0 (`=`), matching
        // the BAM 4-bit packing layout.
        let packed = pack_ascii_sequence(b"A");
        assert_eq!(packed, vec![0b0001_0000]);
    }

    /// A BAM record whose reference IDs point past the header is an error
    /// naming the record, not an unchecked index.
    #[test]
    fn fill_from_bam_rejects_reference_id_beyond_header() {
        use noodles::sam;
        use noodles::sam::alignment::io::Write as _;
        use noodles::sam::header::record::value::map::{Map, ReferenceSequence};
        use std::num::NonZero;

        let header = |n: usize| {
            let mut builder = sam::Header::builder();
            for i in 0..n {
                builder = builder.add_reference_sequence(
                    format!("chr{i}"),
                    Map::<ReferenceSequence>::new(NonZero::new(100).unwrap()),
                );
            }
            builder.build()
        };
        let three_refs = header(3);

        // Encode with a header that defines the IDs, then decode the raw record.
        let encode = |tid: usize, mtid: usize| {
            let buf = RecordBuf::builder()
                .set_name("read1")
                .set_reference_sequence_id(tid)
                .set_mate_reference_sequence_id(mtid)
                .build();
            let mut writer = noodles_bam::io::Writer::new(Vec::new());
            writer.write_header(&three_refs).unwrap();
            writer.write_alignment_record(&three_refs, &buf).unwrap();
            let bytes = writer.into_inner().finish().unwrap();
            let mut reader = noodles_bam::io::Reader::new(&bytes[..]);
            reader.read_header().unwrap();
            let mut raw = noodles_bam::Record::default();
            reader.read_record(&mut raw).unwrap();
            raw
        };

        let mut record = Record::new();
        record.fill_from_bam(&three_refs, &encode(2, 2)).unwrap();
        assert_eq!((record.tid(), record.mtid()), (2, 2));

        let err = record
            .fill_from_bam(&header(2), &encode(2, 0))
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("read1") && err.contains("reference ID 2"),
            "{err}"
        );

        let err = record
            .fill_from_bam(&header(2), &encode(0, 2))
            .unwrap_err()
            .to_string();
        assert!(err.contains("mate reference ID 2"), "{err}");
    }
}
