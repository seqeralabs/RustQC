//! Genome-wide coverage bigWig tracks.
//!
//! Reimplements `bedtools genomecov` + UCSC `bedClip` + `bedGraphToBigWig`
//! (the nf-core/rnaseq bigWig steps) in the single streaming pass over the BAM.
//! Writing needs the `bigwig` cargo feature.

pub mod accumulator;
#[cfg(feature = "bigwig")]
pub mod output;

pub use accumulator::{GenomeCovAccum, GenomeCovResult};
#[cfg(feature = "bigwig")]
pub use output::write_bigwig_tracks;
