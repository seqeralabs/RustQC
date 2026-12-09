//! Genome-wide coverage bigWig tracks.
//!
//! Reimplements `bedtools genomecov` + UCSC `bedClip` + `bedGraphToBigWig`
//! (the nf-core/rnaseq bigWig steps) in the single streaming pass over the BAM.

#[doc(hidden)]
pub mod accumulator;
pub mod output;
pub mod writer;

pub use accumulator::{GenomeCovAccum, GenomeCovResult};
pub use output::write_bigwig_tracks;
