//! bigWig writing (UCSC `bedClip` + `bedGraphToBigWig` equivalent) via the
//! `bigtools` crate. Intervals are already clipped to each chromosome during
//! accumulation, so no separate clip step is needed.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use bigtools::beddata::BedParserStreamingIterator;
use bigtools::{BigWigWrite, Value};

use super::accumulator::{scaled_depth, GenomeCovResult, TrackAccum};
use crate::config::BigwigTrack;

/// Output file name for a track, matching nf-core/rnaseq.
pub fn track_file_name(sample_name: &str, track: BigwigTrack) -> String {
    match track {
        BigwigTrack::Combined => format!("{sample_name}.bigWig"),
        BigwigTrack::Forward => format!("{sample_name}.forward.bigWig"),
        BigwigTrack::Reverse => format!("{sample_name}.reverse.bigWig"),
    }
}

/// Write every track in `result` to `outdir`.
///
/// Returns each track with its path and whether it was written: a track with
/// no intervals is skipped, as a bigWig cannot hold an empty track.
pub fn write_bigwig_tracks(
    outdir: &Path,
    sample_name: &str,
    result: &GenomeCovResult,
    scale: f32,
    bga: bool,
    threads: usize,
) -> Result<Vec<(BigwigTrack, PathBuf, bool)>> {
    std::fs::create_dir_all(outdir).with_context(|| {
        format!(
            "Failed to create bigwig output directory: {}",
            outdir.display()
        )
    })?;
    result
        .tracks
        .iter()
        .map(|track| {
            let path = outdir.join(track_file_name(sample_name, track.track));
            let written = write_track(&path, track, &result.chrom_sizes, scale, bga, threads)?;
            Ok((track.track, path, written))
        })
        .collect()
}

fn write_track(
    path: &Path,
    track: &TrackAccum,
    chrom_sizes: &[(String, u64)],
    scale: f32,
    bga: bool,
    threads: usize,
) -> Result<bool> {
    let mut intervals = track.intervals(chrom_sizes, bga).peekable();
    if intervals.peek().is_none() {
        return Ok(false);
    }

    let mut cache: HashMap<u32, f32> = HashMap::new();
    let values = intervals.map(move |(tid, start, end, depth)| {
        let value = *cache
            .entry(depth)
            .or_insert_with(|| scaled_depth(depth, scale));
        (chrom_sizes[tid].0.as_str(), Value { start, end, value })
    });
    let data = BedParserStreamingIterator::wrap_infallible_iter(values, true);

    let runtime = if threads <= 1 {
        tokio::runtime::Builder::new_current_thread().build()
    } else {
        tokio::runtime::Builder::new_multi_thread()
            .worker_threads(threads)
            .build()
    }
    .context("Failed to create tokio runtime for bigWig writing")?;

    let sizes: HashMap<String, u32> = chrom_sizes
        .iter()
        .map(|(name, size)| (name.clone(), (*size).min(u64::from(u32::MAX)) as u32))
        .collect();
    BigWigWrite::create_file(path, sizes)
        .with_context(|| format!("Failed to create bigWig: {}", path.display()))?
        .write(data, runtime)
        .map_err(|e| anyhow::anyhow!("Failed to write bigWig to {}: {e}", path.display()))?;
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::BigwigConfig;
    use crate::Strandedness;
    use bigtools::BigWigRead;

    fn scratch(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("rustqc-bigwig-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        dir.join(name)
    }

    fn empty_result(bga: bool) -> GenomeCovResult {
        let config = BigwigConfig {
            bga,
            ..Default::default()
        };
        let mut acc = super::super::GenomeCovAccum::new(&config, Strandedness::Unstranded);
        acc.finish();
        acc.into_result(vec![("chr1".to_string(), 100)])
    }

    #[test]
    fn test_empty_track_is_skipped() {
        let dir = scratch("empty");
        let out = write_bigwig_tracks(&dir, "s", &empty_result(false), 1.0, false, 1).unwrap();
        assert_eq!(out.len(), 1);
        assert!(!out[0].2);
        assert!(!out[0].1.exists());
    }

    #[test]
    fn test_bga_writes_zeros_where_bg_leaves_gaps() {
        let dir = scratch("bga");
        let out = write_bigwig_tracks(&dir, "s", &empty_result(true), 1.0, true, 1).unwrap();
        assert!(out[0].2);
        let mut reader = BigWigRead::open_file(&out[0].1).unwrap();
        let values = reader.values("chr1", 0, 100).unwrap();
        assert!(values.iter().all(|&v| v == 0.0));
    }
}
