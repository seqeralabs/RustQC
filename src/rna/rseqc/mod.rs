//! RSeQC reimplementations.
//!
//! Standalone reimplementations of selected RSeQC Python quality control scripts
//! for RNA-Seq data analysis.

#[doc(hidden)]
pub mod accumulators;
#[doc(hidden)]
pub mod common;
pub mod plots;

pub mod bam_stat;
pub mod flagstat;
pub mod gene_body_coverage;
pub mod idxstats;
pub mod infer_experiment;
pub mod inner_distance;
pub mod junction_annotation;
pub mod junction_saturation;
mod pileup;
pub mod read_distribution;
pub mod read_duplication;
pub mod read_gc;
pub mod split_bam;
pub mod stats;
mod stats_coverage;
pub mod tin;
