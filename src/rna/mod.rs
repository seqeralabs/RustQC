//! RNA-Seq quality control and analysis modules.
//!
//! Contains dupRadar duplication rate analysis, featureCounts-compatible output,
//! and RSeQC tool reimplementations.

pub mod bam;
pub mod bam_flags;
pub mod bigwig;
pub mod dupradar;
pub mod featurecounts;
pub(crate) mod fonts;
pub mod preseq;
pub mod qualimap;
pub mod rng;
pub mod rseqc;
