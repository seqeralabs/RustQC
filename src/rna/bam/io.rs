//! BAM/SAM/CRAM readers with a rust-htslib-compatible API.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::BufRead;
use std::num::NonZero;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, OnceLock};

use super::align_header::Header;
use super::align_record::Record;
use super::md_nm::{CramTagState, CramTags};
use anyhow::{Context, Result};
use noodles::bam as noodles_bam;
use noodles::bgzf;
use noodles::bgzf::io::Read as _;
use noodles::bgzf::io::Seek as _;
use noodles::core::region::Interval;
use noodles::core::Region;
use noodles::cram as noodles_cram;
use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles::csi::BinningIndex;
use noodles::fasta as noodles_fasta;
use noodles::sam as noodles_sam;

/// Alignment file format, as read from the file's first bytes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlignmentFormat {
    /// BGZF-compressed data starting with `BAM\1`.
    Bam,
    /// Starts with `CRAM`.
    Cram,
    /// Anything else, read as SAM text (BGZF-compressed when it starts with
    /// the gzip magic bytes).
    Sam {
        /// The SAM text is BGZF-compressed.
        compressed: bool,
    },
}

/// Detect the format of an alignment file from its magic bytes, whatever its
/// name, as htslib does.
pub fn detect_format(path: &Path) -> Result<AlignmentFormat> {
    use std::io::Read as _;
    let open = || {
        File::open(path)
            .with_context(|| format!("failed to open alignment file {}", path.display()))
    };
    // Each input is opened several times, which a pipe cannot be. Checked
    // before opening, as opening a FIFO with no writer blocks.
    let metadata = std::fs::metadata(path)
        .with_context(|| format!("failed to open alignment file {}", path.display()))?;
    anyhow::ensure!(
        metadata.is_file(),
        "{} is not a regular file: RustQC reads each input more than once, so it \
         cannot read from a pipe or process substitution",
        path.display()
    );
    let mut magic = Vec::with_capacity(4);
    open()?
        .take(4)
        .read_to_end(&mut magic)
        .with_context(|| format!("failed to read {}", path.display()))?;
    ensure_not_truncated(path, &magic)?;
    if magic == b"CRAM" {
        return Ok(AlignmentFormat::Cram);
    }
    if !magic.starts_with(&[0x1f, 0x8b]) {
        return Ok(AlignmentFormat::Sam { compressed: false });
    }
    let mut inner = Vec::with_capacity(4);
    flate2::read::MultiGzDecoder::new(open()?)
        .take(4)
        .read_to_end(&mut inner)
        .with_context(|| format!("failed to decompress {}", path.display()))?;
    ensure_not_truncated(path, &inner)?;
    Ok(if inner == b"BAM\x01" {
        AlignmentFormat::Bam
    } else {
        AlignmentFormat::Sam { compressed: true }
    })
}

/// No SAM, BAM or CRAM file is shorter than four bytes; htslib fails on such
/// a file instead of reading it as an empty SAM.
fn ensure_not_truncated(path: &Path, magic: &[u8]) -> Result<()> {
    anyhow::ensure!(
        magic.len() == 4,
        "{} is empty or truncated: no alignment data to read",
        path.display()
    );
    Ok(())
}

fn store_record(record: &mut Record, loaded: Record) -> Result<()> {
    *record = loaded;
    Ok(())
}

/// Fetch target for indexed readers.
#[derive(Debug, Clone, Copy)]
pub enum FetchDefinition {
    /// Unmapped reads stored after mapped reads in the BAM file.
    Unmapped,
}

/// Fetch target accepted by [`IndexedReader::fetch`].
#[derive(Debug, Clone, Copy)]
pub enum FetchTarget {
    /// Reference sequence ID.
    Tid(u32),
    /// Unmapped reads bucket.
    Unmapped,
}

impl From<u32> for FetchTarget {
    fn from(value: u32) -> Self {
        Self::Tid(value)
    }
}

impl From<FetchDefinition> for FetchTarget {
    fn from(value: FetchDefinition) -> Self {
        match value {
            FetchDefinition::Unmapped => Self::Unmapped,
        }
    }
}

/// Trait mirroring `rust_htslib::bam::Read`.
pub trait Read {
    /// Read the next record into `record`.
    fn read(&mut self, record: &mut Record) -> Option<Result<()>>;
}

/// FASTA indexes built in memory for references that have no `.fai`, keyed by path.
///
/// Building one means reading the whole FASTA, so it is done once per process
/// rather than once per worker. Only the index (a few bytes per contig) is kept.
static BUILT_FASTA_INDEXES: OnceLock<Mutex<HashMap<PathBuf, noodles_fasta::fai::Index>>> =
    OnceLock::new();

fn built_fasta_index(path: &Path) -> Result<noodles_fasta::fai::Index> {
    let key = std::fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf());
    let mut indexes = BUILT_FASTA_INDEXES
        .get_or_init(|| Mutex::new(HashMap::new()))
        .lock()
        .unwrap_or_else(|e| e.into_inner());
    if let Some(index) = indexes.get(&key) {
        return Ok(index.clone());
    }
    let index = noodles_fasta::fs::index(path)
        .with_context(|| format!("failed to index reference FASTA {}", path.display()))?;
    indexes.insert(key, index.clone());
    Ok(index)
}

/// Compressed reference FASTAs that can't be read at random (plain gzip, or bgzip
/// without `.fai` + `.gzi`), decompressed once per process to a temporary file,
/// keyed by the original path.
///
/// Readers then load one contig at a time from the temporary copy, as for an
/// uncompressed FASTA, instead of each reader holding the whole genome (#285).
static DECOMPRESSED_FASTAS: OnceLock<Mutex<HashMap<PathBuf, PathBuf>>> = OnceLock::new();

fn decompressed_fasta(path: &Path) -> Result<PathBuf> {
    use std::io::Write as _;

    let key = std::fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf());
    // Held while decompressing, so readers opened at the same time wait for one copy.
    let mut copies = DECOMPRESSED_FASTAS
        .get_or_init(|| Mutex::new(HashMap::new()))
        .lock()
        .unwrap_or_else(|e| e.into_inner());
    if let Some(copy) = copies.get(&key) {
        return Ok(copy.clone());
    }

    let name = path.file_stem().unwrap_or_default().to_string_lossy();
    let copy = std::env::temp_dir().join(format!(
        "rustqc-{}-{}-{name}",
        std::process::id(),
        copies.len()
    ));
    log::warn!(
        "Reference FASTA {} has no .fai and .gzi index, so it is decompressed once to {} \
         (removed at the end of the run). Compress it with bgzip and index it with \
         samtools faidx to skip this.",
        path.display(),
        copy.display()
    );
    let written = (|| -> std::io::Result<()> {
        let mut input =
            flate2::read::MultiGzDecoder::new(std::io::BufReader::new(File::open(path)?));
        let mut output = std::io::BufWriter::new(File::create(&copy)?);
        std::io::copy(&mut input, &mut output)?;
        output.flush()
    })();
    if let Err(e) = written {
        let _ = std::fs::remove_file(&copy);
        return Err(e).with_context(|| {
            format!(
                "failed to decompress reference FASTA {} to {} (TMPDIR sets where)",
                path.display(),
                copy.display()
            )
        });
    }
    copies.insert(key, copy.clone());
    Ok(copy)
}

/// Remove the temporary reference copies made for compressed FASTAs without
/// indexes. Call it when no reader needs them any more, at the end of a run.
#[doc(hidden)]
pub fn remove_decompressed_references() {
    if let Some(copies) = DECOMPRESSED_FASTAS.get() {
        let mut copies = copies.lock().unwrap_or_else(|e| e.into_inner());
        for (_, copy) in copies.drain() {
            let _ = std::fs::remove_file(copy);
        }
    }
}

/// Open a reference repository that loads sequences lazily.
///
/// A contig is read from disk only when a CRAM slice (or the MD/NM tag
/// generator) first asks for it. [`IndexedReader::fetch`] clears the cache
/// before moving to the next reference, so each worker holds only the contig it
/// is working on, rather than a copy of the whole genome.
///
/// Uses the `.fai` next to the FASTA (and the `.gzi` for bgzipped references).
/// An uncompressed FASTA without a `.fai` is indexed in memory. A compressed FASTA
/// without its indexes cannot be read at random, so it is first decompressed to a
/// temporary file (once per process), which is then read like an uncompressed one.
fn load_fasta_repository(path: &Path) -> Result<noodles_fasta::Repository> {
    use noodles_fasta::repository::adapters::IndexedReader;

    if let Ok(reader) = noodles_fasta::io::indexed_reader::Builder::default().build_from_path(path)
    {
        return Ok(noodles_fasta::Repository::new(IndexedReader::new(reader)));
    }

    let compressed = matches!(
        path.extension().and_then(|ext| ext.to_str()),
        Some("gz" | "bgz")
    );
    let path = if compressed {
        decompressed_fasta(path)?
    } else {
        path.to_path_buf()
    };
    let reader = noodles_fasta::io::indexed_reader::Builder::default()
        .set_index(built_fasta_index(&path)?)
        .build_from_path(&path)
        .with_context(|| format!("failed to open reference FASTA {}", path.display()))?;
    Ok(noodles_fasta::Repository::new(IndexedReader::new(reader)))
}

/// BGZF input stream of a BAM reader.
///
/// Inflation is either done inline on the reading thread (the default), or by
/// noodles' multithreaded BGZF reader, which reads raw blocks on a helper
/// thread and inflates them on a pool of `workers` threads. The latter is the
/// counterpart of `hts_set_threads` in htslib, which the dupRadar counting
/// loop relied on to keep inflation off its worker threads.
enum BgzfInput {
    Inline(bgzf::io::Reader<File>),
    Threaded {
        reader: Box<bgzf::io::MultithreadedReader<File>>,
        workers: usize,
    },
}

impl BgzfInput {
    fn open(path: &Path) -> Result<Self> {
        let file = File::open(path)
            .with_context(|| format!("failed to open BAM file {}", path.display()))?;
        Ok(Self::Inline(bgzf::io::Reader::new(file)))
    }

    /// Switch to `threads` decompression threads (0 = inline), continuing from
    /// the current virtual position so a header that was already read is kept.
    fn set_threads(&mut self, path: &Path, threads: usize) -> Result<()> {
        // A single-threaded build cannot start noodles' helper threads, so it
        // inflates inline instead.
        let threads = if cfg!(all(target_family = "wasm", not(target_feature = "atomics"))) {
            0
        } else {
            threads
        };
        let current = match self {
            Self::Inline(_) => 0,
            Self::Threaded { workers, .. } => *workers,
        };
        if current == threads {
            return Ok(());
        }
        let position = bgzf::io::Read::virtual_position(&*self);
        let file = File::open(path)
            .with_context(|| format!("failed to open BAM file {}", path.display()))?;
        *self = match NonZero::new(threads) {
            Some(workers) => {
                let mut reader = Box::new(bgzf::io::MultithreadedReader::with_worker_count(
                    workers, file,
                ));
                reader
                    .seek_to_virtual_position(position)
                    .context("failed to resume BAM reading with decompression threads")?;
                Self::Threaded {
                    reader,
                    workers: threads,
                }
            }
            None => {
                let mut reader = bgzf::io::Reader::new(file);
                reader
                    .seek_to_virtual_position(position)
                    .context("failed to resume BAM reading without decompression threads")?;
                Self::Inline(reader)
            }
        };
        Ok(())
    }
}

impl std::io::Read for BgzfInput {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        match self {
            Self::Inline(r) => std::io::Read::read(r, buf),
            Self::Threaded { reader, .. } => std::io::Read::read(reader, buf),
        }
    }
}

impl bgzf::io::Read for BgzfInput {
    fn virtual_position(&self) -> bgzf::VirtualPosition {
        match self {
            Self::Inline(r) => bgzf::io::Read::virtual_position(r),
            Self::Threaded { reader, .. } => bgzf::io::Read::virtual_position(&**reader),
        }
    }
}

impl bgzf::io::Seek for BgzfInput {
    fn seek_to_virtual_position(
        &mut self,
        pos: bgzf::VirtualPosition,
    ) -> std::io::Result<bgzf::VirtualPosition> {
        match self {
            Self::Inline(r) => r.seek_to_virtual_position(pos),
            Self::Threaded { reader, .. } => reader.seek_to_virtual_position(pos),
        }
    }

    fn seek_with_index(
        &mut self,
        index: &bgzf::gzi::Index,
        pos: std::io::SeekFrom,
    ) -> std::io::Result<u64> {
        match self {
            Self::Inline(r) => r.seek_with_index(index, pos),
            Self::Threaded { reader, .. } => reader.seek_with_index(index, pos),
        }
    }
}

fn open_bam_reader(path: &Path) -> Result<noodles_bam::io::Reader<BgzfInput>> {
    Ok(noodles_bam::io::Reader::from(BgzfInput::open(path)?))
}

/// Path of the `ext` index next to an alignment file: `x.bam.bai`, or else
/// `x.bai` (Picard's naming) if only that exists, like htslib.
fn index_path(path: &Path, ext: &str) -> PathBuf {
    let mut appended = path.as_os_str().to_os_string();
    appended.push(".");
    appended.push(ext);
    let appended = PathBuf::from(appended);
    let replaced = path.with_extension(ext);
    if !appended.exists() && replaced.exists() {
        replaced
    } else {
        appended
    }
}

/// Read the `.bai` (or, failing that, `.csi`) index next to a BAM file.
fn read_bam_index(path: &Path) -> Result<Box<dyn BinningIndex>> {
    let sibling = |ext: &str| index_path(path, ext);
    match noodles_bam::bai::fs::read(sibling("bai")) {
        Ok(index) => Ok(Box::new(index)),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            let index = noodles::csi::fs::read(sibling("csi"))
                .with_context(|| format!("failed to read BAM index for {}", path.display()))?;
            Ok(Box::new(index))
        }
        Err(e) => {
            Err(e).with_context(|| format!("failed to read BAM index for {}", path.display()))
        }
    }
}

fn cram_container_query_index(path: &Path) -> Result<noodles_cram::crai::Index> {
    let index_path = index_path(path, "crai");
    let mut index = noodles_cram::crai::fs::read(&index_path)
        .with_context(|| format!("failed to read CRAM index {}", index_path.display()))?;
    // noodles decodes the whole container for each CRAI slice entry.
    // Keep one entry per reference/container, preserving other references'
    // queries and all physical records, including repeated read names.
    let mut seen = HashSet::new();
    index.retain(|entry| seen.insert((entry.reference_sequence_id(), entry.offset())));
    Ok(index)
}

/// Owned iterator over decoded CRAM records. Boxed so the `query` and
/// `query_unmapped` iterators (which have distinct concrete types) can share one
/// field on the indexed cursor.
type CramRecordIter<'a> =
    Box<dyn Iterator<Item = std::io::Result<noodles_sam::alignment::RecordBuf>> + 'a>;

/// Self-referential holder for a sequential CRAM reader plus its streaming record
/// iterator.
///
/// noodles' `Records` iterator borrows the reader and header, so it cannot sit
/// next to them in a plain struct. ouroboros makes that borrow sound, letting us
/// stream one container at a time instead of collecting every record up front.
#[ouroboros::self_referencing]
struct CramReaderCursor {
    reader: noodles_cram::io::Reader<File>,
    header: noodles_sam::Header,
    #[borrows(mut reader, header)]
    #[not_covariant]
    iter: noodles_cram::io::reader::Records<'this, 'this, File>,
}

/// Self-referential holder for an indexed CRAM reader plus the iterator from its
/// most recent `fetch`. Rebuilt on each fetch via `into_heads`; before the first
/// fetch the iterator is empty.
#[ouroboros::self_referencing]
struct CramIndexedCursor {
    reader: noodles_cram::io::IndexedReader<File>,
    header: noodles_sam::Header,
    #[borrows(mut reader, header)]
    #[not_covariant]
    iter: CramRecordIter<'this>,
}

enum ReaderBackend {
    Bam {
        reader: noodles_bam::io::Reader<BgzfInput>,
        header: Header,
        scratch: noodles_bam::Record,
    },
    Sam {
        reader: noodles_sam::io::Reader<Box<dyn BufRead>>,
        header: Header,
        scratch: noodles_sam::Record,
    },
    Cram {
        cursor: CramReaderCursor,
        header: Header,
    },
}

/// Sequential alignment file reader (BAM/SAM/CRAM).
pub struct Reader {
    backend: ReaderBackend,
    source_path: PathBuf,
    cram_reference: Option<PathBuf>,
    decompression_threads: usize,
    cram_tags: CramTagState,
}

impl Reader {
    /// Open an alignment file, detecting the format from its contents.
    pub fn from_path<P: AsRef<Path>>(path: P) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let backend = match detect_format(&path)? {
            AlignmentFormat::Sam { compressed } => Self::open_sam(&path, compressed)?,
            AlignmentFormat::Cram => Self::open_cram(&path, noodles_fasta::Repository::default())?,
            AlignmentFormat::Bam => Self::open_bam(&path)?,
        };
        Ok(Self {
            backend,
            source_path: path,
            cram_reference: None,
            decompression_threads: 0,
            cram_tags: CramTagState::default(),
        })
    }

    fn open_bam(path: &Path) -> Result<ReaderBackend> {
        let mut reader = open_bam_reader(path)?;
        let header =
            Header::from_noodles(reader.read_header().context("failed to read BAM header")?);
        Ok(ReaderBackend::Bam {
            reader,
            header,
            scratch: noodles_bam::Record::default(),
        })
    }

    fn open_sam(path: &Path, compressed: bool) -> Result<ReaderBackend> {
        let compression = if compressed {
            noodles_sam::io::CompressionMethod::Bgzf
        } else {
            noodles_sam::io::CompressionMethod::None
        };
        let mut reader = noodles_sam::io::reader::Builder::default()
            .set_compression_method(compression)
            .build_from_path(path)
            .with_context(|| format!("failed to open SAM file {}", path.display()))?;
        let header =
            Header::from_noodles(reader.read_header().context("failed to read SAM header")?);
        Ok(ReaderBackend::Sam {
            reader,
            header,
            scratch: noodles_sam::Record::default(),
        })
    }

    fn open_cram(path: &Path, repository: noodles_fasta::Repository) -> Result<ReaderBackend> {
        let file = File::open(path)
            .with_context(|| format!("failed to open CRAM file {}", path.display()))?;
        let mut reader = noodles_cram::io::reader::Builder::default()
            .set_reference_sequence_repository(repository)
            .build_from_reader(file);
        let sam_header = reader.read_header().context("failed to read CRAM header")?;
        let header = Header::from_noodles(sam_header.clone());
        let cursor = CramReaderCursorBuilder {
            reader,
            header: sam_header,
            iter_builder: |reader, header| reader.records(header),
        }
        .build();
        Ok(ReaderBackend::Cram { cursor, header })
    }

    /// Set the reference FASTA for CRAM decoding.
    pub fn set_reference<P: AsRef<Path>>(&mut self, path: P) -> Result<()> {
        let path = path.as_ref().to_path_buf();
        self.cram_reference = Some(path.clone());
        if self.is_cram() {
            let repository = load_fasta_repository(&path)?;
            self.cram_tags.set_repository(repository.clone());
            self.backend = Self::open_cram(&self.source_path, repository)?;
        }
        Ok(())
    }

    pub(crate) fn is_cram(&self) -> bool {
        matches!(self.backend, ReaderBackend::Cram { .. })
    }

    /// Choose which of `NM`/`MD` to regenerate on CRAM input (default: none).
    ///
    /// htslib rebuilds these while decoding CRAM; noodles does not, so the
    /// reader does it for the tags requested here, skipping records that already
    /// have them. It needs the reference set with [`Reader::set_reference`] and
    /// has no effect on BAM/SAM input.
    pub fn set_cram_tags(&mut self, tags: CramTags) {
        self.cram_tags.set_tags(tags);
    }

    /// Enable BGZF decompression threads (BAM only).
    ///
    /// With `threads > 0` the BAM is inflated by noodles' multithreaded BGZF
    /// reader: one helper thread reads raw blocks and `threads` threads inflate
    /// them, so inflation no longer runs on the calling thread (as with
    /// `hts_set_threads`). `0` inflates inline. Other formats ignore this.
    pub fn set_threads(&mut self, threads: usize) -> Result<()> {
        self.decompression_threads = threads;
        if let ReaderBackend::Bam { reader, .. } = &mut self.backend {
            reader.get_mut().set_threads(&self.source_path, threads)?;
        }
        Ok(())
    }

    /// Return the SAM/BAM header.
    pub fn header(&self) -> &Header {
        match &self.backend {
            ReaderBackend::Bam { header, .. }
            | ReaderBackend::Sam { header, .. }
            | ReaderBackend::Cram { header, .. } => header,
        }
    }
}

impl Read for Reader {
    fn read(&mut self, record: &mut Record) -> Option<Result<()>> {
        match &mut self.backend {
            ReaderBackend::Bam {
                reader,
                header,
                scratch,
            } => match reader.read_record(scratch) {
                Ok(0) => None,
                Ok(_) => Some(record.fill_from_bam(header.noodles_header(), scratch)),
                Err(e) => Some(Err(e.into())),
            },
            ReaderBackend::Sam {
                reader,
                header,
                scratch,
            } => match reader.read_record(scratch) {
                Ok(0) => None,
                Ok(_) => Some(record.fill_from_alignment(header.noodles_header(), scratch)),
                Err(e) => Some(Err(e.into())),
            },
            ReaderBackend::Cram { cursor, header } => {
                match cursor.with_iter_mut(|iter| iter.next()) {
                    Some(Ok(mut buf)) => {
                        self.cram_tags.apply(&mut buf, header.noodles_header());
                        Some(store_record(record, Record::from_buf(buf, None)))
                    }
                    Some(Err(e)) => Some(Err(e.into())),
                    None => None,
                }
            }
        }
    }
}

/// Lazy streaming cursor for indexed BAM reads.
///
/// Mirrors the chunk state machine in `noodles_csi::io::Query` so records are
/// decoded one at a time directly from the BGZF stream, instead of buffering an
/// entire reference sequence (or all unmapped reads) in memory. This matters
/// because dupRadar fetches one chromosome per worker thread concurrently, so
/// the old buffering cost scaled as reference size times thread count.
enum BamCursor {
    /// No active fetch, or the current fetch has been exhausted.
    Done,
    /// Streaming the mapped records of a single reference via its index chunks.
    Region {
        chunks: std::vec::IntoIter<Chunk>,
        /// End virtual position of the chunk currently being read; `None` means
        /// the next chunk still needs to be seeked to.
        chunk_end: Option<bgzf::VirtualPosition>,
        reference_sequence_id: usize,
    },
    /// Streaming records with no reference from a seeked position to end of file.
    Unmapped,
}

// One per open file, so the size gap costs nothing worth a Box.
#[allow(clippy::large_enum_variant)]
enum IndexedBackend {
    Bam {
        reader: noodles_bam::io::Reader<BgzfInput>,
        index: Box<dyn BinningIndex>,
        header: Header,
        scratch: noodles_bam::Record,
        cursor: BamCursor,
    },
    Cram {
        /// `None` only transiently while a fetch rebuilds the cursor.
        cursor: Option<CramIndexedCursor>,
        header: Header,
    },
}

/// Indexed alignment file reader (BAM/CRAM with .bai/.csi/.crai).
pub struct IndexedReader {
    backend: IndexedBackend,
    source_path: PathBuf,
    cram_reference: Option<PathBuf>,
    /// Lazily loaded reference sequences, cleared on every `fetch`.
    cram_repository: Option<noodles_fasta::Repository>,
    decompression_threads: usize,
    cram_tags: CramTagState,
}

impl IndexedReader {
    /// Open an indexed BAM or CRAM file (SAM input cannot be read by region).
    pub fn from_path<P: AsRef<Path>>(path: P) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let format = detect_format(&path)?;
        anyhow::ensure!(
            !matches!(format, AlignmentFormat::Sam { .. }),
            "{} is SAM, which cannot be read by region",
            path.display()
        );
        let backend = if format == AlignmentFormat::Cram {
            let mut reader = noodles_cram::io::indexed_reader::Builder::default()
                .set_index(cram_container_query_index(&path)?)
                .build_from_path(&path)
                .with_context(|| format!("failed to open indexed CRAM {}", path.display()))?;
            let sam_header = reader
                .read_header()
                .context("failed to read indexed CRAM header")?;
            let header = Header::from_noodles(sam_header.clone());
            let cursor = CramIndexedCursorBuilder {
                reader,
                header: sam_header,
                iter_builder: |_reader, _header| Box::new(std::iter::empty()) as CramRecordIter,
            }
            .build();
            IndexedBackend::Cram {
                cursor: Some(cursor),
                header,
            }
        } else {
            let index = read_bam_index(&path)?;
            let mut reader = open_bam_reader(&path)
                .with_context(|| format!("failed to open indexed BAM {}", path.display()))?;
            let header = Header::from_noodles(
                reader
                    .read_header()
                    .context("failed to read indexed BAM header")?,
            );
            IndexedBackend::Bam {
                reader,
                index,
                header,
                scratch: noodles_bam::Record::default(),
                cursor: BamCursor::Done,
            }
        };
        Ok(Self {
            backend,
            source_path: path,
            cram_reference: None,
            cram_repository: None,
            decompression_threads: 0,
            cram_tags: CramTagState::default(),
        })
    }

    /// Records on each reference and unplaced unmapped records, from the BAM
    /// index metadata (what `samtools idxstats` reports). `None` for CRAM or an
    /// index without that metadata.
    pub fn index_record_counts(&self) -> Option<(Vec<u64>, u64)> {
        let IndexedBackend::Bam { index, .. } = &self.backend else {
            return None;
        };
        // htslib writes the metadata pseudo-bin only for references with records.
        let per_reference: Vec<u64> = index
            .reference_sequences()
            .map(|rs| {
                rs.metadata()
                    .map_or(0, |m| m.mapped_record_count() + m.unmapped_record_count())
            })
            .collect();
        let unplaced = index.unplaced_unmapped_record_count().unwrap_or(0);
        (per_reference.iter().any(|&n| n > 0)).then_some((per_reference, unplaced))
    }

    /// Set the reference FASTA for CRAM decoding.
    pub fn set_reference<P: AsRef<Path>>(&mut self, path: P) -> Result<()> {
        let path = path.as_ref().to_path_buf();
        self.cram_reference = Some(path.clone());
        let cram_path = self.source_path.clone();
        if let IndexedBackend::Cram { cursor, header } = &mut self.backend {
            let repository = load_fasta_repository(&path)?;
            self.cram_tags.set_repository(repository.clone());
            self.cram_repository = Some(repository.clone());
            let mut reader = noodles_cram::io::indexed_reader::Builder::default()
                .set_reference_sequence_repository(repository)
                .set_index(cram_container_query_index(&cram_path)?)
                .build_from_path(&cram_path)?;
            let sam_header = reader.read_header()?;
            *header = Header::from_noodles(sam_header.clone());
            *cursor = Some(
                CramIndexedCursorBuilder {
                    reader,
                    header: sam_header,
                    iter_builder: |_reader, _header| Box::new(std::iter::empty()) as CramRecordIter,
                }
                .build(),
            );
        }
        Ok(())
    }

    /// Choose which of `NM`/`MD` to regenerate on CRAM input (default: none).
    ///
    /// See [`Reader::set_cram_tags`].
    pub fn set_cram_tags(&mut self, tags: CramTags) {
        self.cram_tags.set_tags(tags);
    }

    /// Enable BGZF decompression threads (BAM only).
    ///
    /// With `threads > 0` the reader inflates BGZF blocks on `threads` helper
    /// threads (plus one that reads raw blocks), so inflation stays off the
    /// calling thread. This mirrors the per-reader thread pool of
    /// `hts_set_threads`. The helper threads are started on the next fetch and
    /// are restarted at every index-chunk seek. `0` inflates inline. CRAM is
    /// unaffected.
    pub fn set_threads(&mut self, threads: usize) -> Result<()> {
        self.decompression_threads = threads;
        if let IndexedBackend::Bam { reader, .. } = &mut self.backend {
            reader.get_mut().set_threads(&self.source_path, threads)?;
        }
        Ok(())
    }

    /// Seek to a reference ID or the unmapped read bucket.
    pub fn fetch<T: Into<FetchTarget>>(&mut self, target: T) -> Result<()> {
        // Each fetch moves to a new reference, so drop the sequences loaded for
        // the previous one: a worker then holds one contig at a time.
        if let Some(repository) = &self.cram_repository {
            repository.clear();
        }
        match target.into() {
            FetchTarget::Tid(tid) => self.fetch_tid(tid),
            FetchTarget::Unmapped => self.fetch_unmapped(),
        }
    }

    fn fetch_tid(&mut self, tid: u32) -> Result<()> {
        match &mut self.backend {
            IndexedBackend::Bam { index, cursor, .. } => {
                // Resolve the chunks covering the whole reference straight from
                // the index and stream them lazily, rather than buffering every
                // record on the reference in memory.
                let chunks = index
                    .query(tid as usize, Interval::from(..))
                    .with_context(|| format!("failed to query index for tid {tid}"))?;
                *cursor = BamCursor::Region {
                    chunks: chunks.into_iter(),
                    chunk_end: None,
                    reference_sequence_id: tid as usize,
                };
                Ok(())
            }
            IndexedBackend::Cram { cursor, header } => {
                // Rebuild the cursor with a fresh region query. noodles' query
                // iterator borrows the reader, so we recover the owned reader via
                // `into_heads` and stream container-by-container from there.
                let region = region_for_tid(header, tid);
                let heads = cursor.take().expect("CRAM cursor present").into_heads();
                *cursor = Some(
                    CramIndexedCursorTryBuilder {
                        reader: heads.reader,
                        header: heads.header,
                        iter_builder: |reader, header| -> Result<CramRecordIter> {
                            let mut query = reader
                                .query(header, &region)
                                .with_context(|| format!("failed to query CRAM tid {tid}"))?;
                            // `Query::records` clones every record; move them out instead.
                            let mut buf = noodles_sam::alignment::RecordBuf::default();
                            Ok(Box::new(std::iter::from_fn(move || {
                                match query.read_record_buf(&mut buf) {
                                    Ok(0) => None,
                                    Ok(_) => Some(Ok(std::mem::take(&mut buf))),
                                    Err(e) => Some(Err(e)),
                                }
                            })))
                        },
                    }
                    .try_build()?,
                );
                Ok(())
            }
        }
    }

    fn fetch_unmapped(&mut self) -> Result<()> {
        let source_path = self.source_path.clone();
        let threads = self.decompression_threads;
        match &mut self.backend {
            IndexedBackend::Bam {
                reader,
                index,
                cursor,
                ..
            } => {
                // Seek to the last linear-index window of the last reference and
                // stream from there, keeping only records with no reference
                // (htslib's HTS_IDX_NOCOOR). Placed unmapped mates in that window
                // belong to their reference's fetch.
                match index.last_first_record_start_position() {
                    Some(pos) => {
                        reader
                            .get_mut()
                            .seek_to_virtual_position(pos)
                            .context("failed to seek to unmapped BAM reads")?;
                    }
                    None => {
                        // The index carries no metadata pseudo-bin, so there is
                        // no recorded unmapped offset. Reopen and stream from the
                        // first record, relying on the per-record no-reference filter.
                        let mut fresh = open_bam_reader(&source_path).with_context(|| {
                            format!("failed to reopen indexed BAM {}", source_path.display())
                        })?;
                        fresh
                            .read_header()
                            .context("failed to read indexed BAM header")?;
                        fresh.get_mut().set_threads(&source_path, threads)?;
                        *reader = fresh;
                    }
                }
                *cursor = BamCursor::Unmapped;
                Ok(())
            }
            IndexedBackend::Cram { cursor, .. } => {
                let heads = cursor.take().expect("CRAM cursor present").into_heads();
                *cursor = Some(
                    CramIndexedCursorTryBuilder {
                        reader: heads.reader,
                        header: heads.header,
                        iter_builder: |reader, header| -> Result<CramRecordIter> {
                            // With no unplaced CRAI entry, noodles seeks EOF
                            // and reports a truncated container instead of an empty query.
                            if reader
                                .index()
                                .iter()
                                .all(|entry| entry.reference_sequence_id().is_some())
                            {
                                return Ok(Box::new(std::iter::empty()));
                            }
                            // The unplaced reads' slice can also hold placed records
                            // (multi-reference slice); keep only those with no reference.
                            let query = reader
                                .query_unmapped(header)
                                .context("failed to query unmapped CRAM reads")?
                                .filter(|result| {
                                    result.as_ref().map_or(true, |record| {
                                        record.reference_sequence_id().is_none()
                                    })
                                });
                            Ok(Box::new(query))
                        },
                    }
                    .try_build()?,
                );
                Ok(())
            }
        }
    }
}

impl Read for IndexedReader {
    fn read(&mut self, record: &mut Record) -> Option<Result<()>> {
        match &mut self.backend {
            IndexedBackend::Bam {
                reader,
                header,
                scratch,
                cursor,
                ..
            } => loop {
                // Take ownership of the cursor each iteration so `reader` can be
                // mutated (seek/read) and the new state written back without
                // fighting the borrow checker. Early returns leave the cursor as
                // `Done`, which is the correct exhausted state.
                match std::mem::replace(cursor, BamCursor::Done) {
                    BamCursor::Done => return None,
                    BamCursor::Unmapped => match reader.read_record(scratch) {
                        Ok(0) => return None,
                        Ok(_) => {
                            *cursor = BamCursor::Unmapped;
                            if scratch.reference_sequence_id().is_none() {
                                return Some(
                                    record.fill_from_bam(header.noodles_header(), scratch),
                                );
                            }
                            // Placed record before the unplaced tail: skip and continue.
                        }
                        Err(e) => return Some(Err(e.into())),
                    },
                    BamCursor::Region {
                        mut chunks,
                        chunk_end,
                        reference_sequence_id,
                    } => match chunk_end {
                        None => {
                            let chunk = chunks.next()?;
                            if let Err(e) = reader.get_mut().seek_to_virtual_position(chunk.start())
                            {
                                return Some(Err(anyhow::Error::new(e)
                                    .context("failed to seek to BAM index chunk")));
                            }
                            *cursor = BamCursor::Region {
                                chunks,
                                chunk_end: Some(chunk.end()),
                                reference_sequence_id,
                            };
                        }
                        Some(end) => {
                            if reader.get_mut().virtual_position() >= end {
                                // Reached the end of this chunk; advance to the next.
                                *cursor = BamCursor::Region {
                                    chunks,
                                    chunk_end: None,
                                    reference_sequence_id,
                                };
                                continue;
                            }
                            match reader.read_record(scratch) {
                                Ok(0) => {
                                    *cursor = BamCursor::Region {
                                        chunks,
                                        chunk_end: None,
                                        reference_sequence_id,
                                    };
                                }
                                Ok(_) => {
                                    *cursor = BamCursor::Region {
                                        chunks,
                                        chunk_end: Some(end),
                                        reference_sequence_id,
                                    };
                                    // A chunk may begin with a few records from a
                                    // neighbouring reference; keep only ours.
                                    let on_reference = match scratch.reference_sequence_id() {
                                        Some(Ok(id)) => id == reference_sequence_id,
                                        Some(Err(e)) => return Some(Err(e.into())),
                                        None => false,
                                    };
                                    if on_reference {
                                        return Some(
                                            record.fill_from_bam(header.noodles_header(), scratch),
                                        );
                                    }
                                }
                                Err(e) => return Some(Err(e.into())),
                            }
                        }
                    },
                }
            },
            IndexedBackend::Cram { cursor, header } => {
                let cursor = cursor.as_mut()?;
                match cursor.with_iter_mut(|iter| iter.next()) {
                    Some(Ok(mut buf)) => {
                        self.cram_tags.apply(&mut buf, header.noodles_header());
                        Some(store_record(record, Record::from_buf(buf, None)))
                    }
                    Some(Err(e)) => Some(Err(e.into())),
                    None => None,
                }
            }
        }
    }
}

fn region_for_tid(header: &Header, tid: u32) -> Region {
    // Query the whole reference sequence by name. Building the `Region` directly
    // (rather than formatting and re-parsing `name:start-end`) avoids mangling
    // reference names that contain `:` or `-` (e.g. HLA contigs) and preserves
    // non-UTF-8 names byte-for-byte.
    Region::new(header.tid2name(tid).to_vec(), ..)
}

#[cfg(test)]
mod tests {
    use std::num::NonZero;
    use std::sync::atomic::{AtomicU64, Ordering};

    use noodles::core::Position;
    use noodles::fasta;
    use noodles::sam::alignment::io::Write as _;
    use noodles::sam::alignment::record::cigar::{op::Kind, Op};
    use noodles::sam::alignment::record::Flags;
    use noodles::sam::alignment::RecordBuf;
    use noodles::sam::header::record::value::map::ReferenceSequence;
    use noodles::sam::header::record::value::Map;
    use noodles::{cram, sam};

    use super::{
        detect_format, index_path, AlignmentFormat, FetchTarget, IndexedReader, Read, Reader,
    };
    use crate::rna::bam::{index, Record};

    static COUNTER: AtomicU64 = AtomicU64::new(0);

    fn temp_path(suffix: &str) -> std::path::PathBuf {
        let id = COUNTER.fetch_add(1, Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "rustqc_cram_test_{}_{id}_{suffix}",
            std::process::id()
        ))
    }

    #[test]
    fn test_index_found_with_replaced_extension() {
        let dir = temp_path("picard_index");
        std::fs::create_dir_all(&dir).unwrap();
        let bam = dir.join("x.bam");
        std::fs::copy("tests/data/test.bam", &bam).unwrap();
        std::fs::copy("tests/data/test.bam.bai", dir.join("x.bai")).unwrap();
        assert_eq!(index_path(&bam, "bai"), dir.join("x.bai"));
        assert_eq!(index_path(&bam, "csi"), dir.join("x.bam.csi"));
        let opened = IndexedReader::from_path(&bam);
        std::fs::remove_dir_all(&dir).ok();
        assert!(opened.is_ok(), "{:?}", opened.err());
    }

    fn count_records(path: &std::path::Path) -> usize {
        let mut reader = Reader::from_path(path).unwrap();
        let mut record = Record::new();
        let mut n = 0;
        while let Some(r) = reader.read(&mut record) {
            r.unwrap();
            n += 1;
        }
        n
    }

    #[test]
    fn test_format_comes_from_contents_not_name() {
        let sam = std::fs::read("tests/data/test.sam").unwrap();
        let bgzf_sam = {
            let mut w = noodles::bgzf::io::Writer::new(Vec::new());
            std::io::Write::write_all(&mut w, &sam).unwrap();
            w.finish().unwrap()
        };
        let cases = [
            (
                std::fs::read("tests/data/test.bam").unwrap(),
                "a.sam",
                AlignmentFormat::Bam,
            ),
            (
                sam.clone(),
                "b.BAM",
                AlignmentFormat::Sam { compressed: false },
            ),
            (bgzf_sam, "c.bam", AlignmentFormat::Sam { compressed: true }),
            (
                std::fs::read("tests/data/cram31/test.cram").unwrap(),
                "d.CRAM",
                AlignmentFormat::Cram,
            ),
        ];
        let expected = count_records(std::path::Path::new("tests/data/test.sam"));
        for (bytes, name, format) in cases {
            let path = temp_path(name);
            std::fs::write(&path, bytes).unwrap();
            assert_eq!(detect_format(&path).unwrap(), format, "{name}");
            if format != AlignmentFormat::Cram {
                assert_eq!(count_records(&path), expected, "{name}");
            }
            std::fs::remove_file(path).unwrap();
        }
        assert!(IndexedReader::from_path("tests/data/test.sam").is_err());
    }

    #[test]
    fn test_empty_or_truncated_input_is_an_error() {
        let empty_bgzf = noodles::bgzf::io::Writer::new(Vec::new()).finish().unwrap();
        for (bytes, name) in [
            (&b""[..], "empty.bam"),
            (b"@H", "short.sam"),
            (&empty_bgzf, "eof.bam"),
        ] {
            let path = temp_path(name);
            std::fs::write(&path, bytes).unwrap();
            let err = detect_format(&path).unwrap_err().to_string();
            assert!(err.contains("empty or truncated"), "{name}: {err}");
            std::fs::remove_file(path).unwrap();
        }
    }

    // Writes a tiny reference-backed CRAM file and streams it back through the
    // ouroboros-backed sequential `Reader`, verifying the records come through in
    // order rather than being buffered or dropped.
    #[test]
    fn streams_cram_records_sequentially() {
        let reference = b"ACGTACGTACGT".to_vec();
        let cram_path = temp_path("seq.cram");
        let fasta_path = temp_path("ref.fa");

        std::fs::write(&fasta_path, b">ref0\nACGTACGTACGT\n").unwrap();

        let repository = fasta::Repository::new(vec![fasta::Record::new(
            fasta::record::Definition::new("ref0", None),
            fasta::record::Sequence::from(reference.clone()),
        )]);

        let header = sam::Header::builder()
            .add_reference_sequence(
                "ref0",
                Map::<ReferenceSequence>::new(NonZero::new(reference.len()).unwrap()),
            )
            .build();

        let expected = [(b"r1".to_vec(), 0i64), (b"r2".to_vec(), 4i64)];
        let records: Vec<RecordBuf> = expected
            .iter()
            .map(|(name, start_zero)| {
                let start = Position::new(*start_zero as usize + 1).unwrap();
                RecordBuf::builder()
                    .set_name(&name[..])
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(start)
                    .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect())
                    .set_sequence(b"ACGT".to_vec().into())
                    .set_quality_scores(vec![30u8; 4].into())
                    .build()
            })
            .collect();

        {
            let mut writer = cram::io::writer::Builder::default()
                .set_reference_sequence_repository(repository)
                .build_from_path(&cram_path)
                .unwrap();
            writer.write_header(&header).unwrap();
            for record in &records {
                writer.write_alignment_record(&header, record).unwrap();
            }
            writer.try_finish(&header).unwrap();
        }

        let mut reader = Reader::from_path(&cram_path).unwrap();
        reader.set_reference(&fasta_path).unwrap();

        let mut record = Record::new();
        let mut got = Vec::new();
        while let Some(result) = reader.read(&mut record) {
            result.unwrap();
            got.push((record.qname().to_vec(), record.pos()));
        }

        let _ = std::fs::remove_file(&cram_path);
        let _ = std::fs::remove_file(&fasta_path);

        assert_eq!(got, expected.to_vec());
    }

    // ------------------------------------------------------------------------
    // Reference repository: one lazily loaded repository per FASTA, shared by
    // every reader, so the genome is never held once per thread.
    // ------------------------------------------------------------------------

    const TWO_CONTIG_FASTA: &[u8] = b">chrA\nACGTACGTAC\nGTAC\n>chrB\nTTTTGGGG\n";

    fn sequence(repository: &fasta::Repository, name: &[u8]) -> Vec<u8> {
        repository
            .get(name)
            .unwrap()
            .unwrap()
            .as_ref()
            .as_ref()
            .to_vec()
    }

    #[test]
    fn reference_repository_loads_contigs_on_demand() {
        let fasta_path = temp_path("lazy.fa");
        std::fs::write(&fasta_path, TWO_CONTIG_FASTA).unwrap();

        let repository = super::load_fasta_repository(&fasta_path).unwrap();
        // Nothing is read until a contig is asked for.
        assert!(repository.is_empty());
        assert_eq!(sequence(&repository, b"chrB"), b"TTTTGGGG");
        assert_eq!(repository.len(), 1);
        assert_eq!(sequence(&repository, b"chrA"), b"ACGTACGTACGTAC");
        assert_eq!(repository.len(), 2);

        // A second repository for the same FASTA reuses the index built for
        // the first, and still reads the sequences correctly.
        let again = super::load_fasta_repository(&fasta_path).unwrap();
        assert!(again.is_empty());
        assert_eq!(sequence(&again, b"chrA"), b"ACGTACGTACGTAC");

        let _ = std::fs::remove_file(&fasta_path);
    }

    /// A worker fetches its references one after another; it should only ever
    /// hold the reference sequence of the current fetch.
    #[test]
    fn cram_fetch_holds_one_reference_sequence_at_a_time() {
        let dir = std::path::Path::new("tests/data/unmapped_sweep");
        let mut reader = IndexedReader::from_path(dir.join("single_ref_slices.cram")).unwrap();
        reader.set_reference(dir.join("sweep.fa")).unwrap();
        let mut record = Record::new();
        for tid in 0..2u32 {
            reader.fetch(tid).unwrap();
            let mut n = 0;
            while let Some(result) = reader.read(&mut record) {
                result.unwrap();
                n += 1;
            }
            assert!(n > 0, "tid {tid} returned no records");
            let held = reader.cram_repository.as_ref().unwrap().len();
            assert_eq!(
                held, 1,
                "after reading tid {tid}, {held} sequences are held"
            );
        }
    }

    #[test]
    fn reference_repository_uses_existing_fai() {
        let fasta_path = temp_path("indexed.fa");
        std::fs::write(&fasta_path, TWO_CONTIG_FASTA).unwrap();
        let mut fai_path = fasta_path.clone().into_os_string();
        fai_path.push(".fai");
        let index = fasta::fs::index(&fasta_path).unwrap();
        fasta::fai::fs::write(&fai_path, &index).unwrap();

        let repository = super::load_fasta_repository(&fasta_path).unwrap();
        assert_eq!(sequence(&repository, b"chrA"), b"ACGTACGTACGTAC");
        assert_eq!(sequence(&repository, b"chrB"), b"TTTTGGGG");

        let _ = std::fs::remove_file(&fasta_path);
        let _ = std::fs::remove_file(&fai_path);
    }

    /// A plain-gzip FASTA is decompressed once to a temporary file, then read one
    /// contig at a time like an uncompressed FASTA (#285).
    #[test]
    fn gzipped_reference_is_decompressed_once_and_read_lazily() {
        use std::io::Write as _;
        let fasta_path = temp_path("plain.fa.gz");
        let mut encoder = flate2::write::GzEncoder::new(
            std::fs::File::create(&fasta_path).unwrap(),
            flate2::Compression::default(),
        );
        encoder.write_all(TWO_CONTIG_FASTA).unwrap();
        encoder.finish().unwrap();

        let first = super::load_fasta_repository(&fasta_path).unwrap();
        assert!(
            first.is_empty(),
            "nothing is loaded until a contig is asked for"
        );
        assert_eq!(sequence(&first, b"chrB"), b"TTTTGGGG");
        assert_eq!(first.len(), 1);

        let copy = super::decompressed_fasta(&fasta_path).unwrap();
        assert_eq!(std::fs::read(&copy).unwrap(), TWO_CONTIG_FASTA);
        // A second reader reuses the same copy.
        let second = super::load_fasta_repository(&fasta_path).unwrap();
        assert_eq!(super::decompressed_fasta(&fasta_path).unwrap(), copy);
        assert_eq!(sequence(&second, b"chrA"), b"ACGTACGTACGTAC");
        assert!(matches!(second.get(b"chrZ"), Some(Err(_))));

        super::remove_decompressed_references();
        assert!(!copy.exists());
        let _ = std::fs::remove_file(&fasta_path);
    }

    #[test]
    fn reference_repository_missing_contig_is_an_error() {
        let fasta_path = temp_path("missing.fa");
        std::fs::write(&fasta_path, TWO_CONTIG_FASTA).unwrap();

        let repository = super::load_fasta_repository(&fasta_path).unwrap();
        // An error rather than `None`, which noodles-cram would panic on.
        assert!(matches!(repository.get(b"chrZ"), Some(Err(_))));

        let _ = std::fs::remove_file(&fasta_path);
    }

    // ------------------------------------------------------------------------
    // Unmapped sweep: htslib's HTS_IDX_NOCOOR returns exactly the records with
    // no reference (tid -1). A placed unmapped mate (0x4 with a tid) belongs
    // to its reference's fetch, so the sweep must not return it again.
    // ------------------------------------------------------------------------

    const CONTIG_LEN: usize = 100_000;

    /// Two mapped reads on chr1; on chr2, a mapped read whose unmapped mate is
    /// placed at its position in chr2's last 16 kb linear-index window; two
    /// unplaced reads (no reference) at the end.
    fn sweep_world() -> (sam::Header, Vec<RecordBuf>) {
        let header: sam::Header = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{CONTIG_LEN}\n@SQ\tSN:chr2\tLN:{CONTIG_LEN}\n"
        )
        .parse()
        .unwrap();
        let rec = |name: &str, flags: u16, tid: Option<usize>, start: Option<usize>| {
            let mut builder = RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::from(flags))
                .set_sequence(b"AAAA".to_vec().into())
                .set_quality_scores(vec![30u8; 4].into());
            if let (Some(tid), Some(start)) = (tid, start) {
                let start = Position::new(start).unwrap();
                builder = builder
                    .set_reference_sequence_id(tid)
                    .set_alignment_start(start);
                if flags & 0x1 != 0 {
                    builder = builder
                        .set_mate_reference_sequence_id(tid)
                        .set_mate_alignment_start(start);
                }
                if flags & 0x4 == 0 {
                    builder = builder
                        .set_mapping_quality(
                            sam::alignment::record::MappingQuality::new(60).unwrap(),
                        )
                        .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect());
                }
            }
            builder.build()
        };
        let records = vec![
            rec("r0", 0x0, Some(0), Some(1_001)),
            rec("r1", 0x0, Some(0), Some(1_201)),
            rec("r2", 0x1 | 0x8 | 0x40, Some(1), Some(99_001)),
            rec("r3", 0x1 | 0x4 | 0x80, Some(1), Some(99_001)),
            rec("u1", 0x4, None, None),
            rec("u2", 0x4, None, None),
        ];
        (header, records)
    }

    /// Fetch each reference, then the unmapped bucket; return (fetch, read name)
    /// for every record returned.
    fn fetch_everything(
        path: &std::path::Path,
        fasta: Option<&std::path::Path>,
    ) -> Vec<(String, String)> {
        let mut reader = IndexedReader::from_path(path).unwrap();
        if let Some(fasta) = fasta {
            reader.set_reference(fasta).unwrap();
        }
        let mut got = Vec::new();
        let mut record = Record::new();
        let targets = [
            ("tid 0", FetchTarget::Tid(0)),
            ("tid 1", FetchTarget::Tid(1)),
            ("unmapped", FetchTarget::Unmapped),
        ];
        for (label, target) in targets {
            reader.fetch(target).unwrap();
            while let Some(result) = reader.read(&mut record) {
                result.unwrap();
                got.push((
                    label.to_string(),
                    String::from_utf8(record.qname().to_vec()).unwrap(),
                ));
            }
        }
        got
    }

    fn assert_sweep(got: &[(String, String)]) {
        let swept: Vec<&str> = got
            .iter()
            .filter(|(label, _)| label == "unmapped")
            .map(|(_, name)| name.as_str())
            .collect();
        assert_eq!(
            swept,
            ["u1", "u2"],
            "unmapped sweep must return only the unplaced records; all fetches: {got:?}"
        );
    }

    fn assert_each_record_once(got: &[(String, String)]) {
        let mut names: Vec<&str> = got.iter().map(|(_, name)| name.as_str()).collect();
        names.sort_unstable();
        assert_eq!(
            names,
            ["r0", "r1", "r2", "r3", "u1", "u2"],
            "each record must be fetched exactly once; all fetches: {got:?}"
        );
    }

    #[test]
    fn bam_unmapped_sweep_returns_only_unplaced_records() {
        let (header, records) = sweep_world();
        let bam_path = temp_path("sweep.bam");
        {
            let mut writer = noodles::bam::io::writer::Builder
                .build_from_path(&bam_path)
                .unwrap();
            writer.write_header(&header).unwrap();
            for record in &records {
                writer.write_alignment_record(&header, record).unwrap();
            }
            writer.try_finish().unwrap();
        }
        let bai_path = std::path::PathBuf::from(format!("{}.bai", bam_path.display()));
        index::build(&bam_path, Some(&bai_path), index::Type::Bai, 14).unwrap();

        let got = fetch_everything(&bam_path, None);
        let _ = std::fs::remove_file(&bam_path);
        let _ = std::fs::remove_file(&bai_path);
        assert_sweep(&got);
        assert_each_record_once(&got);
    }

    /// samtools-written CRAMs of the same records (see the fixture README).
    #[test]
    fn cram_unmapped_sweep_returns_only_unplaced_records() {
        let dir = std::path::Path::new("tests/data/unmapped_sweep");
        let fasta = dir.join("sweep.fa");

        let got = fetch_everything(&dir.join("single_ref_slices.cram"), Some(&fasta));
        assert_sweep(&got);
        assert_each_record_once(&got);

        let got = fetch_everything(&dir.join("multi_ref_slice.cram"), Some(&fasta));
        assert_sweep(&got);
        assert_each_record_once(&got);
    }
    #[test]
    fn cram_same_reference_multi_slice_container_is_read_once() {
        let dir = std::path::Path::new("tests/data/unmapped_sweep");
        let got = fetch_everything(
            &dir.join("same_reference_multi_slice.cram"),
            Some(&dir.join("sweep.fa")),
        );
        let mut names: Vec<_> = got.iter().map(|(_, name)| name.as_str()).collect();
        names.sort_unstable();
        assert_eq!(
            names,
            ["r0", "r0", "r1", "r1", "u1", "u2"],
            "each physical record, including repeated names, must be fetched once: {got:?}"
        );
        assert_sweep(&got);
    }
    #[test]
    fn cram_unmapped_sweep_with_no_unplaced_reads_is_empty() {
        let dir = std::path::Path::new("tests/data/unmapped_sweep");
        let got = fetch_everything(&dir.join("placed_only.cram"), Some(&dir.join("sweep.fa")));
        let swept: Vec<_> = got
            .iter()
            .filter(|(target, _)| target == "unmapped")
            .collect();
        assert!(
            swept.is_empty(),
            "no unplaced records should be returned: {got:?}"
        );
        let mut names: Vec<_> = got.iter().map(|(_, name)| name.as_str()).collect();
        names.sort_unstable();
        assert_eq!(names, ["r0", "r1", "r2", "r3"]);
    }
}
