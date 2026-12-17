//! RustQC — fast quality control tools for sequencing data.
//!
//! RustQC is primarily a CLI (`rustqc rna ...`) that runs a single-pass
//! RNA-Seq QC pipeline (dupRadar, featureCounts, 11 RSeQC tools, Qualimap,
//! bigWig coverage tracks, preseq, samtools-style outputs). The same analysis
//! modules are also exposed as a library so they can be embedded into other
//! Rust programs.
//!
//! # Adding RustQC as a dependency
//!
//! ```toml
//! [dependencies]
//! rustqc = "0.2"
//! ```
//!
//! The library uses [noodles](https://crates.io/crates/noodles) for BAM/SAM/CRAM I/O
//! (pure Rust, no htslib dependency). It has no C or C++ build dependencies.
//!
//! # Modules
//!
//! - [`gtf`] — GTF gene-annotation parsing into [`gtf::Gene`] / [`gtf::Transcript`] / [`gtf::Exon`].
//! - [`config`] — configuration types that mirror the CLI's YAML config file.
//! - [`summary`] — serializable types for the JSON run summary.
//! - [`rna`] — the RNA-Seq analysis modules:
//!   - [`rna::dupradar`], [`rna::featurecounts`], [`rna::qualimap`],
//!     [`rna::bigwig`], [`rna::preseq`], [`rna::rseqc`].
//!
//! [`Strandedness`] lives at the crate root because it is used across most
//! analysis modules.
//!
//! # Stability
//!
//! Everything shown in these docs follows semantic versioning. The config
//! and GTF types are `#[non_exhaustive]`, so new fields and enum variants
//! can be added in minor releases: build them through `serde` or the
//! library's own parsers rather than struct literals, and match their
//! enums with a wildcard arm.
//!
//! Some items are `pub` only so the `rustqc` binary and the integration
//! tests can reach them, and are hidden from these docs: the BAM
//! compatibility layer (`rna::bam`), the single-pass counting loop and the
//! per-read accumulators that feed it, and the `io` and `cpu` helpers.
//! Hidden items are **not** covered by semver and can change in any
//! release.
//!
//! The full single-pass RNA-Seq pipeline (the `run_rna` orchestrator that
//! the binary uses) is not exposed as a library entry point; library
//! consumers drive individual analyses themselves. See issue
//! [#72](https://github.com/seqeralabs/RustQC/issues/72).
//!
//! # Examples
//!
//! Parse a GTF file and inspect the first gene:
//!
//! ```no_run
//! use rustqc::gtf;
//!
//! let genes = gtf::parse_gtf("genes.gtf", &[]).unwrap();
//! if let Some((gene_id, gene)) = genes.iter().next() {
//!     println!("{gene_id}: {} transcripts", gene.transcripts.len());
//! }
//! ```
//!
//! Use the [`Strandedness`] enum (also accepted by `serde` for YAML configs):
//!
//! ```
//! use rustqc::Strandedness;
//!
//! let s = Strandedness::Reverse;
//! assert_eq!(s.to_string(), "reverse");
//! ```

use clap::ValueEnum;
use serde::Deserialize;

pub mod config;
#[doc(hidden)]
pub mod cpu;
#[doc(hidden)]
pub mod fs;
pub mod gtf;
#[doc(hidden)]
pub mod io;
pub mod rna;
pub mod summary;

/// Library strandedness protocol.
///
/// Determines how read strand is interpreted relative to the gene annotation
/// strand during counting. Accepted CLI values: `unstranded`, `forward`, `reverse`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, ValueEnum, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Strandedness {
    /// Count reads on either strand (library is not strand-specific).
    #[default]
    Unstranded,
    /// Forward stranded: read 1 maps to the transcript strand.
    Forward,
    /// Reverse stranded: read 2 maps to the transcript strand (e.g. dUTP).
    Reverse,
}

impl std::fmt::Display for Strandedness {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Strandedness::Unstranded => write!(f, "unstranded"),
            Strandedness::Forward => write!(f, "forward"),
            Strandedness::Reverse => write!(f, "reverse"),
        }
    }
}
