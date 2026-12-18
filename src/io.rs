//! Shared I/O and numeric utilities.
//!
//! Provides [`open_reader`] which returns a buffered reader that transparently
//! handles `.gz` (gzip) compressed files by detecting the gzip magic bytes.
//! Also provides [`median`] for computing the median of an `f64` slice.

use crate::fs::File;
use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use std::io::{BufRead, BufReader, Read, Seek};
use std::path::Path;
use std::time::Duration;

/// Gzip magic bytes: the first two bytes of any gzip-compressed file.
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// Open a file and return a buffered reader, transparently decompressing gzip.
///
/// Detection is based on the file's magic bytes (first two bytes), not the
/// file extension. This means renamed `.gz` files without the extension are
/// still handled correctly.
///
/// # Arguments
/// * `path` - Path to the file (plain-text or gzip-compressed)
///
/// # Returns
/// A boxed [`BufRead`] implementation suitable for line-by-line iteration.
pub fn open_reader<P: AsRef<Path>>(path: P) -> Result<Box<dyn BufRead>> {
    let path = path.as_ref();
    let mut file =
        File::open(path).with_context(|| format!("Failed to open file: {}", path.display()))?;

    // Read the first two bytes to check for gzip magic number
    let mut magic = [0u8; 2];
    let bytes_read = file
        .read(&mut magic)
        .with_context(|| format!("Failed to read from file: {}", path.display()))?;

    // Seek back to the beginning so the reader starts from byte 0
    file.seek(std::io::SeekFrom::Start(0))
        .with_context(|| format!("Failed to seek in file: {}", path.display()))?;

    if bytes_read >= 2 && magic == GZIP_MAGIC {
        log::debug!("Detected gzip compression: {}", path.display());
        // Multi-member gzip (bgzip, or `cat a.gz b.gz`) is common for GTF and
        // BED files; GzDecoder would stop after the first member.
        let decoder = MultiGzDecoder::new(file);
        Ok(Box::new(BufReader::new(decoder)))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

// ============================================================
// Hashing helpers
// ============================================================

/// FNV-1a offset basis constant.
pub const FNV1A_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;

/// Remove a file an earlier run left where this run writes nothing. A file
/// that does not exist is not an error; `what` names the file in errors.
pub fn remove_stale_file(path: &Path, what: &str) -> Result<()> {
    match crate::fs::remove_file(path) {
        Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
            Err(e).with_context(|| format!("Failed to remove stale {what}: {}", path.display()))
        }
        _ => Ok(()),
    }
}

/// FNV-1a prime constant.
const FNV1A_PRIME: u64 = 0x0000_0100_0000_01b3;

/// FNV-1a hash of a byte slice.
///
/// A fast, non-cryptographic hash used throughout RustQC for hashing
/// read names, position keys, and fragment identifiers without heap
/// allocation.
#[inline(always)]
pub fn fnv1a(bytes: &[u8]) -> u64 {
    let mut hash = FNV1A_OFFSET;
    fnv1a_update(&mut hash, bytes);
    hash
}

/// FNV-1a streaming update: mix additional bytes into an existing hash state.
#[inline(always)]
pub fn fnv1a_update(hash: &mut u64, bytes: &[u8]) {
    for &b in bytes {
        *hash ^= b as u64;
        *hash = hash.wrapping_mul(FNV1A_PRIME);
    }
}

// ============================================================
// Formatting helpers
// ============================================================

/// Format a `u64` with comma-separated thousands (e.g. `1,234,567`).
pub fn format_with_commas(n: u64) -> String {
    let s = n.to_string();
    let bytes = s.as_bytes();
    let len = bytes.len();
    if len <= 3 {
        return s;
    }
    let mut result = String::with_capacity(len + (len - 1) / 3);
    for (i, &b) in bytes.iter().enumerate() {
        if i > 0 && (len - i).is_multiple_of(3) {
            result.push(',');
        }
        result.push(b as char);
    }
    result
}

/// Format a count with SI suffixes (e.g. "1.5K", "48.2M", "2.3G").
///
/// Used for compact human-readable counts in progress messages and summaries.
pub fn format_count(n: u64) -> String {
    // Repeated division by 1000, as the former `number_prefix` crate did, so the
    // output stays byte-identical (including "1000.0K" just below a boundary
    // and the long names for prefixes above T, e.g. "1.0Peta").
    const SUFFIXES: [&str; 8] = ["K", "M", "G", "T", "Peta", "Exa", "Zetta", "Yotta"];
    let mut amount = n as f64;
    let mut idx = 0;
    while amount >= 1000.0 && idx < SUFFIXES.len() {
        amount /= 1000.0;
        idx += 1;
    }
    if idx == 0 {
        format!("{amount}")
    } else {
        format!("{amount:.1}{}", SUFFIXES[idx - 1])
    }
}

/// Format a percentage string (e.g. "(83.3%)").
pub fn format_pct(n: u64, total: u64) -> String {
    if total == 0 {
        return "(0.0%)".to_string();
    }
    format!("({:.1}%)", n as f64 / total as f64 * 100.0)
}

/// Format a duration as human-friendly mm:ss or h:mm:ss.
///
/// - Under 60s: `"45.2s"`
/// - Under 1h: `"1:23"`
/// - Over 1h: `"1:02:34"`
pub fn format_duration(d: Duration) -> String {
    let total_secs = d.as_secs_f64();
    if total_secs < 60.0 {
        return format!("{total_secs:.1}s");
    }
    let total_secs = d.as_secs();
    let hours = total_secs / 3600;
    let minutes = (total_secs % 3600) / 60;
    let seconds = total_secs % 60;
    if hours > 0 {
        format!("{hours}:{minutes:02}:{seconds:02}")
    } else {
        format!("{minutes}:{seconds:02}")
    }
}

// ============================================================
// Numeric helpers
// ============================================================

/// Compute the median of an `f64` slice.
///
/// Returns `0.0` for an empty slice.  A sorted copy is made internally so
/// the input is not modified.
///
/// # Arguments
/// * `values` - Slice of `f64` values.
pub fn median(values: &[f64]) -> f64 {
    if values.is_empty() {
        return 0.0;
    }
    let mut sorted: Vec<f64> = values.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let n = sorted.len();
    if n.is_multiple_of(2) {
        (sorted[n / 2 - 1] + sorted[n / 2]) / 2.0
    } else {
        sorted[n / 2]
    }
}

/// Run `op` on a rayon pool of `threads` threads with stacks big enough for
/// reading alignments.
///
/// A single-threaded build (wasm without atomics, as biowasm builds tools)
/// cannot start threads, so there `op` runs on the calling thread.
pub fn with_pool<R: Send>(
    threads: usize,
    op: impl FnOnce() -> R + Send,
) -> std::result::Result<R, rayon::ThreadPoolBuildError> {
    #[cfg(all(target_family = "wasm", not(target_feature = "atomics")))]
    {
        let _ = threads;
        Ok(op())
    }
    #[cfg(not(all(target_family = "wasm", not(target_feature = "atomics"))))]
    Ok(rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .stack_size(crate::rna::bam::READER_THREAD_STACK_SIZE)
        .build()?
        .install(op))
}

/// A unit of work for [`run_parallel`].
pub type Task<'a, T> = Box<dyn FnOnce() -> T + Send + 'a>;

/// Run each task on its own thread (one after another in a single-threaded
/// build) and return the results in task order.
pub fn run_parallel<T: Send>(tasks: Vec<Task<'_, T>>) -> Result<Vec<T>> {
    #[cfg(all(target_family = "wasm", not(target_feature = "atomics")))]
    {
        Ok(tasks.into_iter().map(|task| task()).collect())
    }
    #[cfg(not(all(target_family = "wasm", not(target_feature = "atomics"))))]
    std::thread::scope(|s| {
        let handles: Vec<_> = tasks.into_iter().map(|task| s.spawn(task)).collect();
        handles
            .into_iter()
            .map(|h| {
                h.join()
                    .map_err(|_| anyhow::anyhow!("worker thread panicked"))
            })
            .collect()
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;

    /// Helper to create a temporary plain-text file.
    fn write_temp_plain(name: &str, content: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir();
        let path = dir.join(name);
        std::fs::write(&path, content).unwrap();
        path
    }

    /// Helper to create a temporary gzip-compressed file.
    fn write_temp_gz(name: &str, content: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir();
        let path = dir.join(name);
        let file = File::create(&path).unwrap();
        let mut encoder = GzEncoder::new(file, Compression::default());
        encoder.write_all(content.as_bytes()).unwrap();
        encoder.finish().unwrap();
        path
    }

    #[test]
    fn test_open_reader_reads_every_gzip_member() {
        // bgzip writes many gzip members; all of them must be read.
        let path = std::env::temp_dir().join(format!(
            "rustqc_test_multi_member_{}.gz",
            std::process::id()
        ));
        let mut bytes = Vec::new();
        for part in ["line 1\nline 2\n", "line 3\n", "line 4\n"] {
            let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
            encoder.write_all(part.as_bytes()).unwrap();
            bytes.extend(encoder.finish().unwrap());
        }
        std::fs::write(&path, bytes).unwrap();
        let lines: Vec<String> = open_reader(&path)
            .unwrap()
            .lines()
            .map(|l| l.unwrap())
            .collect();
        std::fs::remove_file(&path).ok();
        assert_eq!(lines, ["line 1", "line 2", "line 3", "line 4"]);
    }

    #[test]
    fn test_fnv1a_deterministic() {
        // Same input always produces the same hash
        let hash1 = fnv1a(b"test_read_name");
        let hash2 = fnv1a(b"test_read_name");
        assert_eq!(hash1, hash2);
        // Different inputs produce different hashes
        let hash3 = fnv1a(b"other_read_name");
        assert_ne!(hash1, hash3);
    }

    #[test]
    fn test_fnv1a_streaming_matches_oneshot() {
        // Streaming update should match one-shot hash
        let oneshot = fnv1a(b"hello world");
        let mut streaming = FNV1A_OFFSET;
        fnv1a_update(&mut streaming, b"hello ");
        fnv1a_update(&mut streaming, b"world");
        assert_eq!(oneshot, streaming);
    }

    #[test]
    fn test_format_with_commas() {
        assert_eq!(format_with_commas(0), "0");
        assert_eq!(format_with_commas(999), "999");
        assert_eq!(format_with_commas(1000), "1,000");
        assert_eq!(format_with_commas(1234567), "1,234,567");
    }

    #[test]
    fn test_format_count_small() {
        assert_eq!(format_count(0), "0");
        assert_eq!(format_count(42), "42");
        assert_eq!(format_count(999), "999");
    }

    #[test]
    fn test_format_count_thousands() {
        assert_eq!(format_count(1000), "1.0K");
        assert_eq!(format_count(1500), "1.5K");
        assert_eq!(format_count(50000), "50.0K");
    }

    #[test]
    fn test_format_count_millions() {
        assert_eq!(format_count(1_000_000), "1.0M");
        assert_eq!(format_count(48_200_000), "48.2M");
        assert_eq!(format_count(50_000_000), "50.0M");
    }

    #[test]
    fn test_format_count_billions() {
        assert_eq!(format_count(1_000_000_000), "1.0G");
        assert_eq!(format_count(5_000_000_000), "5.0G");
    }

    #[test]
    fn test_format_pct() {
        assert_eq!(format_pct(833, 1000), "(83.3%)");
        assert_eq!(format_pct(0, 0), "(0.0%)");
        assert_eq!(format_pct(1000, 1000), "(100.0%)");
    }

    #[test]
    fn test_format_duration_seconds() {
        assert_eq!(format_duration(Duration::from_secs_f64(0.5)), "0.5s");
        assert_eq!(format_duration(Duration::from_secs_f64(45.2)), "45.2s");
        assert_eq!(format_duration(Duration::from_secs_f64(59.9)), "59.9s");
    }

    #[test]
    fn test_format_duration_minutes() {
        assert_eq!(format_duration(Duration::from_secs(60)), "1:00");
        assert_eq!(format_duration(Duration::from_secs(83)), "1:23");
        assert_eq!(format_duration(Duration::from_secs(3599)), "59:59");
    }

    #[test]
    fn test_format_duration_hours() {
        assert_eq!(format_duration(Duration::from_secs(3600)), "1:00:00");
        assert_eq!(format_duration(Duration::from_secs(3754)), "1:02:34");
    }

    #[test]
    fn test_open_reader_plain() {
        let content = "line1\nline2\nline3\n";
        let path = write_temp_plain("rustqc_test_io_plain.txt", content);
        let reader = open_reader(&path).unwrap();
        let lines: Vec<String> = reader.lines().map(|l| l.unwrap()).collect();
        assert_eq!(lines, vec!["line1", "line2", "line3"]);
    }

    #[test]
    fn test_open_reader_gzip() {
        let content = "line1\nline2\nline3\n";
        let path = write_temp_gz("rustqc_test_io_gzip.txt.gz", content);
        let reader = open_reader(&path).unwrap();
        let lines: Vec<String> = reader.lines().map(|l| l.unwrap()).collect();
        assert_eq!(lines, vec!["line1", "line2", "line3"]);
    }

    #[test]
    fn test_open_reader_empty_file() {
        let path = write_temp_plain("rustqc_test_io_empty.txt", "");
        let reader = open_reader(&path).unwrap();
        let lines: Vec<String> = reader.lines().map(|l| l.unwrap()).collect();
        assert!(lines.is_empty());
    }

    #[test]
    fn test_open_reader_nonexistent() {
        let result = open_reader("/nonexistent/path/file.txt");
        assert!(result.is_err());
    }

    /// Outputs recorded from the `number_prefix`-based implementation.
    #[test]
    fn format_count_matches_previous_implementation() {
        let expected: &[(u64, &str)] = &[
            (1, "1"),
            (999, "999"),
            (1000, "1.0K"),
            (1001, "1.0K"),
            (1023, "1.0K"),
            (1024, "1.0K"),
            (1049, "1.0K"),
            (1050, "1.1K"),
            (1500000, "1.5M"),
            (999949, "999.9K"),
            (999950, "1000.0K"),
            (999999, "1000.0K"),
            (1000000, "1.0M"),
            (48249999, "48.2M"),
            (999999999, "1000.0M"),
            (1000000000, "1.0G"),
            (2345678901, "2.3G"),
            (999999999999, "1000.0G"),
            (1000000000000, "1.0T"),
            (123456789012345, "123.5T"),
            (999999999999999, "1000.0T"),
            (1000000000000000, "1.0Peta"),
            (5000000000000000000, "5.0Exa"),
            (999999999999999999, "1.0Exa"),
            (1000000000000000000, "1.0Exa"),
            (9999999999999999999, "10.0Exa"),
            (18446744073709551614, "18.4Exa"),
            (18446744073709551615, "18.4Exa"),
            (2036926837, "2.0G"),
            (84, "84"),
            (766, "766"),
            (1912905468, "1.9G"),
            (116596, "116.6K"),
            (33157405088, "33.2G"),
            (3357789809241, "3.4T"),
            (1995182226865, "2.0T"),
            (260624399685684478, "260.6Peta"),
            (454562603303418579, "454.6Peta"),
            (35798964542550148, "35.8Peta"),
            (499640733700003005, "499.6Peta"),
            (343148540, "343.1M"),
            (351558713279893, "351.6T"),
            (45, "45"),
            (1194, "1.2K"),
            (149311, "149.3K"),
            (307660992237927, "307.7T"),
            (6086349, "6.1M"),
            (31, "31"),
            (1185, "1.2K"),
            (47, "47"),
            (113, "113"),
            (32335595, "32.3M"),
            (4564827, "4.6M"),
            (40675731226, "40.7G"),
            (16833016139, "16.8G"),
            (35, "35"),
            (13688422, "13.7M"),
            (121865393317989, "121.9T"),
            (15237005362569, "15.2T"),
            (195714230720, "195.7G"),
            (385181814460165, "385.2T"),
            (8363010680443622, "8.4Peta"),
            (276550212241847, "276.6T"),
            (100, "100"),
            (29, "29"),
            (1889, "1.9K"),
            (893619, "893.6K"),
            (34242770685, "34.2G"),
        ];
        for &(n, want) in expected {
            assert_eq!(format_count(n), want, "format_count({n})");
        }
    }
}
