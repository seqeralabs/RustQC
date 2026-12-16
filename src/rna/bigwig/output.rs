//! bigWig track output (UCSC `bedClip` + `bedGraphToBigWig` equivalent).
//! Intervals are already clipped to each chromosome during accumulation, so
//! no separate clip step is needed.

use std::cell::RefCell;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use rustc_hash::FxHashMap;

use super::accumulator::{scaled_depth, GenomeCovResult, TrackAccum};
use super::writer::write_bigwig;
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
/// no intervals is skipped, as a bigWig cannot hold an empty track, and any
/// file left at its path by an earlier run is removed.
pub fn write_bigwig_tracks(
    outdir: &Path,
    sample_name: &str,
    result: &GenomeCovResult,
    scale: f32,
    bga: bool,
) -> Result<Vec<(BigwigTrack, PathBuf, bool)>> {
    std::fs::create_dir_all(outdir).with_context(|| {
        format!(
            "Failed to create bigwig output directory: {}",
            outdir.display()
        )
    })?;
    // Each track is written by its own single-threaded writer, so write them
    // side by side (at most three, like the dupRadar plot threads).
    std::thread::scope(|s| {
        let handles: Vec<_> = result
            .tracks
            .iter()
            .map(|track| {
                s.spawn(move || {
                    let path = outdir.join(track_file_name(sample_name, track.track));
                    let written = write_track(&path, track, &result.chrom_sizes, scale, bga)?;
                    Ok((track.track, path, written))
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("bigWig writer thread panicked"))
            .collect()
    })
}

fn write_track(
    path: &Path,
    track: &TrackAccum,
    chrom_sizes: &[(String, u64)],
    scale: f32,
    bga: bool,
) -> Result<bool> {
    // Scaling formats each value like bedtools, so cache it per depth.
    let cache: RefCell<FxHashMap<u32, f32>> = RefCell::default();
    let intervals = track
        .intervals(chrom_sizes, bga)
        .map(|(tid, start, end, depth)| {
            let value = *cache
                .borrow_mut()
                .entry(depth)
                .or_insert_with(|| scaled_depth(depth, scale));
            (tid, start, end, value)
        });
    let written = write_bigwig(path, chrom_sizes, intervals)
        .with_context(|| format!("Failed to write bigWig: {}", path.display()))?;
    if !written {
        match std::fs::remove_file(path) {
            Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
                return Err(e)
                    .with_context(|| format!("Failed to remove stale bigWig: {}", path.display()));
            }
            _ => {}
        }
    }
    Ok(written)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::BigwigConfig;
    use crate::Strandedness;

    fn scratch(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("rustqc-bigwig-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        dir.join(name)
    }

    #[test]
    fn test_empty_track_is_skipped() {
        let mut acc =
            super::super::GenomeCovAccum::new(&BigwigConfig::default(), Strandedness::Unstranded);
        acc.finish();
        let result = acc.into_result(vec![("chr1".to_string(), 100)]);
        let dir = scratch("empty");
        let out = write_bigwig_tracks(&dir, "s", &result, 1.0, false).unwrap();
        assert_eq!(out.len(), 1);
        assert!(!out[0].2);
        assert!(!out[0].1.exists());

        // A bigWig left by an earlier run must not survive next to the new outputs.
        std::fs::write(&out[0].1, b"stale").unwrap();
        let out = write_bigwig_tracks(&dir, "s", &result, 1.0, false).unwrap();
        assert!(!out[0].2);
        assert!(!out[0].1.exists(), "stale bigWig was not removed");
    }
}
