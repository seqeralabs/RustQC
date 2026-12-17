//! RNA-Seq quality control and analysis modules.
//!
//! Contains dupRadar duplication rate analysis, featureCounts-compatible output,
//! and RSeQC tool reimplementations.

#[doc(hidden)]
pub mod bam;
#[doc(hidden)]
pub mod bam_flags;
pub mod bigwig;
pub mod dupradar;
pub mod featurecounts;
pub(crate) mod fonts;
pub(crate) mod plot_file;
pub mod preseq;
pub mod qualimap;
#[doc(hidden)]
pub mod rng;
pub mod rseqc;
