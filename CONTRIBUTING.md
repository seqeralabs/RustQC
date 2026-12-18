# Contributing to RustQC

Thanks for your interest in contributing to RustQC! This document covers how to get started.

## Getting started

### Prerequisites

You need a working Rust toolchain (stable); nothing else. BAM/SAM/CRAM I/O is handled by the pure-Rust [noodles](https://crates.io/crates/noodles) crate, and plot fonts are bundled, so no htslib, cmake, C++ compiler or fontconfig is required.

### Building

```bash
cargo build              # debug build
cargo build --release    # optimized release build
```

### Running tests

```bash
cargo test               # all tests (unit + integration)
cargo test --lib         # unit tests only
cargo test --test integration_test  # integration tests only
cargo test test_name     # single test by name substring
```

### Linting and formatting

Both are enforced in CI and must pass before merging:

```bash
cargo fmt                # auto-format code
cargo fmt --check        # check formatting without changes
cargo clippy --all-targets -- -D warnings  # lint with warnings as errors
```

### Pre-commit hooks

The repository includes a [pre-commit](https://pre-commit.com/) configuration
that runs formatting and linting checks before each commit.
We recommend [prek](https://github.com/j178/prek) (a fast Rust rewrite of pre-commit):

```bash
brew install prek   # or: cargo install prek
prek install
```

This runs `cargo fmt --check` and `cargo clippy -- -D warnings` automatically
on every commit, plus basic file hygiene checks. If a hook fails, fix the issue
and re-stage your changes.

To run all hooks manually:

```bash
prek run --all-files
```

## Project structure

RustQC is both a **library and a binary crate** with a nested module structure. `src/lib.rs` declares the library modules (`config`, `cpu`, `gtf`, `io`, `rna`, `summary`); `src/main.rs` declares the binary-only modules (`cli`, `ui`, `citations`) and uses the library through `rustqc::`.

```
src/
  lib.rs                         Library root (config, cpu, gtf, io, rna, summary)
  main.rs                        Binary entry point, `run_rna` pipeline, dispatches subcommands
  cli.rs                         CLI argument parsing (clap derive)
  ui.rs                          Terminal UI: styled output, progress bars
  citations.rs                   CITATIONS.md generation
  config.rs                      YAML configuration loading (serde)
  cpu.rs                         CPU feature detection and binary target identification
  io.rs                          Shared I/O utilities (gzip-transparent file reading)
  gtf.rs                         GTF annotation file parser
  summary.rs                     Machine-readable JSON summary output
  rna/
    mod.rs                       Declares all submodules (bam, bam_flags, bigwig, dupradar,
                                   featurecounts, fonts, preseq, qualimap, rng, rseqc)
    bam_flags.rs                 BAM flag constants
    bam/                         BAM/SAM/CRAM layer on noodles with a rust-htslib-shaped API
    fonts.rs                     Bundled DejaVu Sans for plot text
    dupradar/
      mod.rs                     Re-exports counting, dupmatrix, fitting, plots
      counting.rs                BAM read counting engine (4-mode counting)
      dupmatrix.rs               Duplication matrix construction and TSV output
      fitting.rs                 Logistic regression via IRLS
      plots.rs                   Plot generation (density scatter, boxplot, histogram)
    featurecounts/
      mod.rs                     Re-exports output
      output.rs                  featureCounts-format output and biotype counting
    preseq.rs                    preseq lc_extrap library complexity extrapolation
    bigwig/
      mod.rs                     Re-exports accumulator, output and writer
      accumulator.rs             bedtools genomecov streaming coverage accumulation
      output.rs                  Per-track bigWig output (file names, scaling)
      writer.rs                  bigWig file writer (bedGraphToBigWig layout and zoom levels)
    rng.rs                       MT19937 + libstdc++ binomial port for preseq bootstrap
    qualimap/
      mod.rs                     Re-exports accumulator, coverage, index, output, plots, report
      accumulator.rs             Gene body coverage accumulator
      coverage.rs                Coverage computation logic
      format.rs                  Plain number formatting for Qualimap text/HTML output
      index.rs                   Transcript interval index for coverage lookups
      output.rs                  Qualimap-compatible output file generation
      plots.rs                   Gene body coverage plot generation
      report.rs                  HTML/text report generation
    rseqc/
      mod.rs                     Re-exports all RSeQC modules + common helpers
      accumulators.rs            Shared RSeQC accumulator infrastructure (read dispatch)
      common.rs                  Shared junction/intron extraction, from_genes builders
      plots.rs                   RSeQC native plot generation (PNG/SVG)
      bam_stat.rs                Basic BAM alignment statistics
      flagstat.rs                samtools flagstat-compatible output
      idxstats.rs                samtools idxstats-compatible output
      infer_experiment.rs        Library strandedness inference
      gene_body_coverage.rs      geneBody_coverage 5'->3' profile
      inner_distance.rs          Inner distance for paired-end reads
      junction_annotation.rs     Splice junction classification
      junction_saturation.rs     Junction saturation analysis
      pileup.rs                  pysam pileup() coverage rules shared by TIN and geneBody_coverage
      read_distribution.rs       Read distribution across genomic features
      read_gc.rs                 Read GC distribution
      read_duplication.rs        Position- and sequence-based duplication histograms
      split_bam.rs               split_bam (BED12 classification)
      stats.rs                   samtools stats full output (SN + all histogram sections)
      stats_coverage.rs          COV section of samtools stats
      tin.rs                     TIN (Transcript Integrity Number) analysis
tests/
  integration_test.rs            Integration tests (run the binary, compare to reference outputs)
  data/                          Test BAM/GTF input files
  expected/                      R-generated reference outputs
  create_test_data.R             R script to regenerate test data
```

Inter-module access uses `crate::` paths (e.g., `use crate::gtf::Gene;`).

## Making changes

1. Fork the repository and create a branch from `main`.
2. Make your changes, following the code style below.
3. Add or update tests as appropriate.
4. Run `cargo fmt`, `cargo clippy --all-targets -- -D warnings`, and `cargo test` locally (or use `prek run --all-files` for fmt + clippy).
5. Open a pull request against `main`.

## Code style

The project uses **default rustfmt** (no config file) and **default clippy** with `-D warnings`. See [AGENTS.md](AGENTS.md) for detailed style guidelines, but the key points are:

- **Error handling**: Use `anyhow::Result` with `.context()` / `bail!()` / `ensure!()`. No custom error types. No `unwrap()` or `expect()` in production code.
- **Documentation**: Every source file needs `//!` module docs. All public items need `///` doc comments.
- **Imports**: Three groups -- crate-internal, third-party, std -- each as single `use` statements.
- **Naming**: Standard Rust conventions -- `CamelCase` types, `snake_case` functions/variables, `SCREAMING_SNAKE_CASE` constants.
- **Derives**: `#[derive(Debug)]` on all structs. Add `Clone`, `Default`, `Deserialize` only as needed.
- **Collections**: `IndexMap` when insertion order matters (gene ordering), `HashMap` otherwise.

## Test data

Test reference data in `tests/expected/` is generated by `tests/create_test_data.R` using R's dupRadar package. Do not edit these files by hand. If test inputs change, re-run the R script to regenerate references.

Benchmark reference outputs and reproduction scripts are in the [RustQC-benchmarks](https://github.com/seqeralabs/RustQC-benchmarks) Nextflow pipeline.

## Numerical accuracy

RustQC aims to match the output of the original tools exactly:

- **dupRadar**: Float formatting follows R conventions (15 significant digits, `NA` for NaN, trailing-zero trimming). Integration tests verify this against R reference output with tight tolerances.
- **RSeQC**: Output formats replicate Python RSeQC conventions. Validation is done by comparing against reference outputs from RSeQC 5.0.4.

## CI

All pull requests must pass five checks (`.github/workflows/ci.yml`):

1. `cargo test --release` on `linux-x86_64`, `linux-x86_64-v3` and `macos-aarch64`
2. `cargo fmt --check`
3. `cargo clippy --all-targets -- -D warnings`, then `cargo doc --no-deps --lib` with `RUSTDOCFLAGS=-D warnings`
4. `cargo check` on the MSRV toolchain (`rust-version` in `Cargo.toml`)
5. `cargo audit`

## Releasing

Releases are triggered via **workflow dispatch** on `main` (GitHub Actions UI or `gh workflow run release`);
the workflow refuses to release from any other branch.
The workflow builds all binary variants and Docker images, and only creates the tag, GitHub release,
and crates.io publish after all builds pass.

To prepare a release:

1. Set `version` in `Cargo.toml` to the release version. Between releases `main` carries a
   `-dev` version (for example `1.0.1-dev`): drop the suffix. The Release workflow refuses a
   `-dev` version.
2. Run `cargo update --package rustqc` to sync `Cargo.lock`.
3. Add a new section to `CHANGELOG.md` following the existing format, or put the date on the
   one already there.
4. Commit and push to `main`.
5. Once the `:dev` image of that commit is published, run the **Full-size test on Seqera Platform**
   workflow in [RustQC-benchmarks](https://github.com/seqeralabs/RustQC-benchmarks/actions) and
   check that it passes (it compares RustQC with the upstream tools on a whole-transcriptome sample).
6. Trigger the **Release** workflow via GitHub Actions.
7. Once it has finished, bump `version` on `main` to the next `-dev` version (for example
   `1.0.2-dev`) and run `cargo update --package rustqc` again.

## Reporting issues

Please open a [GitHub issue](https://github.com/seqeralabs/RustQC/issues) with:

- What you expected to happen
- What actually happened
- Steps to reproduce (SAM/BAM/CRAM/GTF files or minimal examples if possible)
- Your OS and Rust version (`rustc --version`)

## License

By contributing, you agree that your contributions will be licensed under the [GNU General Public License v3.0 or later](LICENSE).
