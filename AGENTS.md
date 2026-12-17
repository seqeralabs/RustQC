# AGENTS.md — RustQC

> Fast quality control tools for sequencing data, written in Rust. The
> **`rustqc rna`** command runs all RNA-Seq QC analyses in a single pass:
>
> - **dupRadar** duplicate rate analysis (reimplementation of
>   [dupRadar](https://github.com/ssayols/dupRadar))
> - **featureCounts**-compatible gene-level read counting with biotype summaries
> - **11 RSeQC tools** integrated as built-in analyses: bam_stat, infer_experiment,
>   read_duplication, read_distribution, junction_annotation, junction_saturation,
>   inner_distance, TIN, geneBody_coverage, read_GC and split_bam (reimplementations of [RSeQC](https://rseqc.sourceforge.net/);
>   split_bam only runs when a BED file is given)
> - **preseq** library complexity extrapolation (reimplementation of
>   [preseq](https://github.com/smithlabcode/preseq) `lc_extrap`)
> - **samtools-compatible** flagstat, idxstats, and full stats output
> - **Gene body coverage** profiling with Qualimap-compatible output
> - **bigWig** genome coverage tracks (bedtools `genomecov` + UCSC `bedClip` /
>   `bedGraphToBigWig`; nf-core/rnaseq's three files by default)
>
> Library + binary crate (`rustqc`): `src/lib.rs` exposes the analysis modules and `src/main.rs`
> is the CLI. Rust edition 2021.

## Build / Lint / Test Commands

```bash
# Build
cargo build              # debug build
cargo build --release    # optimized release build (LTO, strip, opt-level 3)

# Format (enforced in CI — default rustfmt, no config file)
cargo fmt                # auto-format
cargo fmt --check        # check only (CI uses this)

# Lint (enforced in CI — default clippy, warnings are errors)
cargo clippy --all-targets -- -D warnings
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --lib   # docs.rs build, no broken links

# Pre-commit hooks (runs fmt --check + clippy + file hygiene)
# Install: brew install prek (or cargo install prek)
prek install          # set up git hooks
prek run --all-files  # run all hooks manually

# Test — all unit + integration tests
cargo test               # debug mode
cargo test --release     # release mode (CI uses this)

# Run a single test by name (substring match)
cargo test test_dup_rate_calculation
cargo test test_dup_matrix_exact_match -- --nocapture   # with stdout

# Run only unit tests (skip integration tests)
cargo test --lib

# Run only integration tests
cargo test --test integration_test

# Run a specific integration test
cargo test --test integration_test test_intercept_slope_match
```

## Project Structure

```
src/
  lib.rs            — Library root: exposes config, cpu, fs, gtf, io, rna, summary and `Strandedness`
  main.rs           — Binary entry point: `run_rna` pipeline orchestrator, dispatches subcommands
  cli.rs            — CLI argument parsing (clap derive, subcommand structure; binary only)
  ui.rs             — Terminal UI: styled output, progress bars, verbosity (binary only)
  web.rs            — Browser entry point and console/indicatif stand-ins (binary, wasm only)
  citations.rs      — CITATIONS.md generation (binary only)
  config.rs         — YAML configuration loading (serde), nested tool configs
  cpu.rs            — CPU feature detection and binary target identification
  io.rs             — Shared I/O utilities (gzip-transparent file reading, thread pool helpers)
  fs/               — Every file read or written: `std::fs` natively, blob-URL inputs and
                      in-memory outputs in the browser build (web.rs)
  gtf.rs            — GTF annotation file parser (with configurable attribute extraction)
  summary.rs        — Machine-readable JSON summary output
  rna/
    mod.rs          — Declares all submodules (bam, bam_flags, bigwig, dupradar, featurecounts, fonts, preseq, qualimap, rng, rseqc)
    bam_flags.rs    — BAM flag constants
    bam/            — BAM/SAM/CRAM layer on noodles with a rust-htslib-shaped API
                      (align_header, align_record, cigar, io, md_nm, writer)
    fonts.rs        — Bundled DejaVu Sans for plot text
    plot_file.rs    — `write_png` / `write_svg`: every plot is written through these
    dupradar/
      mod.rs        — Re-exports counting, dupmatrix, fitting, plots
      counting.rs   — BAM read counting engine (largest module)
      dupmatrix.rs  — Duplication matrix construction & TSV output
      fitting.rs    — Logistic regression via IRLS
      plots.rs      — Plot generation: density scatter, boxplot, histogram
    featurecounts/
      mod.rs        — Re-exports output
      output.rs     — featureCounts-format output & biotype counting
    preseq.rs       — preseq lc_extrap library complexity extrapolation
    bigwig/
      mod.rs        — Re-exports accumulator, output and writer
      accumulator.rs — Streaming bedtools genomecov coverage (memory bounded by read span)
      output.rs     — Per-track bigWig output (file names, bedtools-style scaling)
      writer.rs     — bigWig writer following UCSC bedGraphToBigWig (trees, zlib sections, zooms)
    rng.rs          — MT19937 + libstdc++ binomial port for preseq bootstrap reproducibility
    qualimap/
      mod.rs        — Re-exports all Qualimap modules
      accumulator.rs — Gene body coverage accumulation logic
      coverage.rs   — Per-base coverage computation
      format.rs     — Plain number formatting for Qualimap text/HTML output
      index.rs      — Transcript index for coverage profiling
      output.rs     — Qualimap-compatible output file generation
      plots.rs      — Gene body coverage plot generation (PNG/SVG)
      report.rs     — Qualimap HTML report generation
    rseqc/
      mod.rs                — Re-exports all RSeQC modules + common helpers
      accumulators.rs       — Shared RSeQC accumulator infrastructure (read dispatch)
      common.rs             — Shared junction/intron extraction, from_genes builders
      bam_stat.rs           — bam_stat.py reimplementation
      flagstat.rs           — samtools flagstat-compatible output
      idxstats.rs           — samtools idxstats-compatible output
      infer_experiment.rs   — infer_experiment.py reimplementation
      inner_distance.rs     — inner_distance.py reimplementation
      junction_annotation.rs — junction_annotation.py reimplementation
      junction_saturation.rs — junction_saturation.py reimplementation
      pileup.rs             — pysam pileup() coverage rules shared by TIN and geneBody_coverage
      plots.rs              — RSeQC plot generation (duplication, junctions, etc.)
      read_distribution.rs  — read_distribution.py reimplementation
      gene_body_coverage.rs — geneBody_coverage.py reimplementation (5'->3' profile)
      read_duplication.rs   — read_duplication.py reimplementation
      read_gc.rs            — read_GC.py reimplementation (GC distribution)
      split_bam.rs          — split_bam.py reimplementation (BED12 classification)
      stats.rs              — samtools stats full output (SN + all histogram sections)
      stats_coverage.rs     — COV section of samtools stats
      tin.rs                — TIN (Transcript Integrity Number) analysis
web/                 — Browser build script and notes (see web/README.md); the page
                       itself is docs/src/content/docs/run.mdx
tests/
  integration_test.rs  — Integration tests that run the binary and compare against
                         R dupRadar and upstream-tool reference outputs
  infer_sampling.rs, preseq_output.rs — further integration test targets
  data/                — Test BAM/GTF input files
  expected/            — R-generated reference outputs
  create_test_data.R   — R script to regenerate test data + references
  create_*_test_data.sh — regenerate upstream-tool parity fixtures (bigwig, split_bam,
                         gene_body_pileup, qualimap_sa)
scripts/
  benchmark_per_tool.py — per-tool speed/memory benchmark (docs: usage/performance)
  benchmark_all.py      — whole benchmark on one Linux node: RustQC, scaling and upstream tools, resumable
  update_docs_plots.py  — copies a release's plots from the benchmark run into docs/public
  update_docs_benchmarks.py — benchmark_all.py results to docs/src/data/full-benchmark.json and the CPU scaling SVGs
  compare_outputs.py    — benchmark_all.py results: each RustQC output against the upstream tool's
  gene_body_bed.py      — BED of RustQC's geneBody transcripts, for the upstream docs plot
```

Nested module structure — `src/lib.rs` declares the library modules (`config`, `cpu`, `gtf`,
`io`, `rna`, `summary`); `src/main.rs` declares the binary-only modules (`cli`, `ui`,
`citations`) and imports the library through `use rustqc::{...}`. The `rna` module contains
sub-modules for each tool group. Inside library modules, access other modules with `crate::`
paths (e.g., `use crate::rna::dupradar::counting::GeneCounts;`); in `main.rs`, `cli.rs` and
`ui.rs` library items come through `rustqc::`. `pub` items in the library are API surface.

The CLI uses a single subcommand:

- `rustqc rna <BAM>... [--gtf <GTF>] [--tools <TOOLS>] [OPTIONS]`

With no `--tools`, this runs all analyses and needs a GTF (`--gtf`):
dupRadar duplicate rate analysis, featureCounts-compatible gene counting,
the RSeQC-equivalent tools (bam_stat, infer_experiment, read_duplication,
read_distribution, junction_annotation, junction_saturation, inner_distance,
TIN, geneBody_coverage, read_GC, and split_bam when `--split-bam-bed` is given), preseq library complexity extrapolation, samtools-compatible outputs
(flagstat, idxstats, stats), gene body coverage profiling with
Qualimap-compatible output, and nf-core/rnaseq-compatible bigWig coverage
tracks. The GTF parser extracts transcript-level
structure (exons + CDS features) to derive all data needed by every tool.

`--tools a,b` (repeatable; `config::Tool`, names = config section names) runs
only those tools, and `--gtf` is then required only if one of them uses the
annotation (`Tool::needs_gtf`; bam_stat, read_duplication, read_gc, split_bam,
preseq, flagstat, idxstats, samtools_stats and bigwig do not). Precedence:
`--tools` replaces `rna.tools` in the config; a tool list overrides the
`enabled` toggles (`RnaConfig::select_tools`); `--skip-*` flags apply last.
Deselected tools must cost nothing per read: without dupradar/featurecounts,
`count_reads(count_genes = false)` skips gene overlap, counting and mate
pairing, and the GTF is not parsed unless a selected tool needs it.

Individual tools can be disabled via the YAML config file (each has an `enabled`
toggle). Tool-specific parameters (e.g., `--min-intron`, `--inner-distance-lower-bound`)
are available as CLI flags and in the config file.

Multiple BAM files can be passed as positional arguments and are processed in parallel
(`--threads` is split between them). Within one BAM, `--threads` also parallelises the read
counting pass.

## Code Style

### Formatting

- **Default `rustfmt`** — no `rustfmt.toml` exists. Do not create one.
- 4-space indentation, ~100 char line width.
- Trailing commas on all multi-line constructs.
- Chained method calls break to new line with indent.

### Imports

Three groups (crate-internal, third-party, std), though blank-line separation
between groups is not strictly enforced. Each `use` is a single statement:

```rust
use crate::gtf::Gene;
use anyhow::{Context, Result};
use indexmap::IndexMap;
use log::{debug, info};
use std::collections::HashMap;
```

Localized `use` inside function bodies is acceptable for narrow imports
(e.g., `use std::io::Write;`).

### Naming

| Kind              | Convention             | Examples                                              |
| ----------------- | ---------------------- | ----------------------------------------------------- |
| Types / Structs   | `CamelCase`            | `GeneCounts`, `DupMatrix`, `FitResult`                |
| Functions/Methods | `snake_case`           | `count_reads`, `build_index`, `format_float`          |
| Constants         | `SCREAMING_SNAKE_CASE` | `BAM_FDUP`, `DENSITY_COLORS`, `SCALE`                 |
| Modules           | `snake_case`           | `dupmatrix`, `counting`, `bam_stat`, `inner_distance` |
| Variables/Fields  | `snake_case`           | `gene_counts`, `dup_rate_multi`, `is_dup`             |
| Type aliases      | `CamelCase`            | `MateBufferKey`                                       |

### Error Handling

- **`anyhow::Result<T>`** for all fallible functions. No custom error types.
- Propagate with `?` operator.
- Add context with `.context("msg")` or `.with_context(|| format!(...))`.
- Use `anyhow::bail!()` for early error returns.
- Use `anyhow::ensure!()` for precondition checks.
- **`unwrap()` / `expect()`** are restricted to test code only. In production code,
  `unwrap()` is acceptable only when a prior guard makes it provably safe (add a comment).

### Documentation

- **Every source file** starts with `//!` module doc comment (2-4 lines).
- **All public items** (structs, fields, functions, methods) get `///` doc comments.
- Complex functions include `# Arguments` and `# Returns` sections.
- Inline `//` comments explain complex logic, domain-specific behavior, and
  references to R equivalents.
- Long files use section dividers: `// ===` for major sections, `// ---` for sub-sections.

### Types and Derives

- `#[derive(Debug)]` on all structs.
- Add `Clone`, `Default`, `Deserialize` as needed — keep derives minimal.
- Public structs expose `pub` fields. Private helper structs keep fields private.
- Numeric conventions: `u64` for counts/positions, `f64` for metrics, `u8` for flags.
- `IndexMap` when insertion order matters (gene ordering); `HashMap` for unordered lookups.

### Clippy

- Default clippy settings with `-D warnings` (deny all warnings).
- Targeted `#[allow(...)]` annotations are acceptable with justification:
  - `#[allow(dead_code)]` for fields kept for API completeness.
  - `#[allow(clippy::too_many_arguments)]` when refactoring would reduce clarity.

### Tests

- **Unit tests** co-located in each source file inside `#[cfg(test)] mod tests { use super::*; ... }`.
- **Integration tests** in `tests/integration_test.rs` — run the binary as a subprocess
  and compare output against R reference files in `tests/expected/`.
- Test naming: `test_<description_in_snake_case>`.
- Use `assert_eq!` with descriptive messages for exact comparisons.
- Use `assert!((val - expected).abs() < tolerance)` for float comparisons.
- No dev-dependencies — tests use only std + crate dependencies.

## CI Pipeline

GitHub Actions (`.github/workflows/ci.yml`) runs on push to `main` and all PRs:

1. **Test** (matrix: `linux-x86_64`, `linux-x86_64-v3`, `macos-aarch64`) — `cargo build --release`, then `cargo test --release`
2. **Formatting** — `cargo fmt --check`
3. **Clippy** — `cargo clippy --all-targets -- -D warnings`, then `cargo doc --no-deps --lib` with `RUSTDOCFLAGS=-D warnings`
4. **MSRV check** — `cargo check` on the toolchain in `rust-version` (`Cargo.toml`)
5. **Security audit** — `cargo audit`

All five must pass. Actions are pinned by commit hash (`dtolnay/rust-toolchain`, `Swatinem/rust-cache`).

## Release Process

Releases are triggered via **workflow dispatch** on `main` (GitHub Actions UI or `gh workflow run release`);
the workflow refuses to release from any other branch.
The workflow (`.github/workflows/release.yml`) does the following:

1. Reads the version from `Cargo.toml` and validates it matches `Cargo.lock` and has no tag yet.
2. Builds all binary variants (8 targets) and Docker images (baseline + 3 SIMD).
3. Only after all builds pass: creates a git tag, GitHub release (with changelog from `CHANGELOG.md`), and uploads binary artifacts.
4. Publishes to crates.io as the final step.

To prepare a release:

1. Set `version` in `Cargo.toml` to the release version. Between releases `main` carries a
   `-dev` version (for example `1.0.1-dev`): drop the suffix. The Release workflow refuses a
   `-dev` version.
2. Run `cargo update --package rustqc` to sync `Cargo.lock`.
3. Add a new section to `CHANGELOG.md` following the existing format, or put the date on the
   one already there.
4. Per-tool benchmark (on the Apple M1 Pro laptop, about 40 minutes): rerun
   `scripts/benchmark_per_tool.py --keep-warmup-output` with the release build
   and update `docs/src/data/per-tool-benchmarks.json` from its results. Then run
   `scripts/update_docs_plots.py WORKDIR/out_warmup`, so every RustQC plot in the docs
   and the example Qualimap report (`docs/public/examples/qualimap/`) come from the
   release, and look over the tool pages.
5. Whole-workflow benchmark (on AWS, about 16 hours), from the release commit:
   - Start a Seqera Studio (VS Code image) on an AWS Cloud compute environment with
     an `m5d.8xlarge` (32 vCPUs, local NVMe SSDs), clone RustQC at the release commit.
   - `python3 scripts/benchmark_all.py start --workdir /tmp/rustqc-benchmark --compare v<previous>`;
     the work folder must be on the local SSD. `watch` reattaches to the progress view,
     and `start` again resumes after an interruption.
   - Download `WORKDIR/rustqc-benchmark-results.tar.gz` when it finishes, then stop the Studio.
   - `python3 scripts/update_docs_benchmarks.py RESULTS` updates `docs/src/data/full-benchmark.json`
     and redraws `docs/public/benchmarks/cpu_scaling_{light,dark}.svg`.
   - `python3 scripts/compare_outputs.py RESULTS` compares every output with the upstream
     tools; make `docs/src/content/docs/usage/accuracy.mdx`, `AccuracyOverview.astro` and
     the tool pages' comparison sections agree with it.
   - Update the numbers written in prose and the README images (see the notes on the
     whole-workflow benchmark below).
6. Commit and push to `main`.
7. Trigger the Release workflow via GitHub Actions.
8. Once it has finished, bump `version` on `main` to the next `-dev` version (for example
   `1.0.2-dev`) and run `cargo update --package rustqc` again.

## Key Dependencies

| Crate                  | Purpose                               |
| ---------------------- | ------------------------------------- |
| `clap` v4              | CLI argument parsing (derive)         |
| `noodles`              | BAM/SAM/CRAM file I/O (pure Rust)     |
| `plotters`             | Chart generation (PNG + SVG)          |
| `serde`                | YAML config deserialization           |
| `serde_ignored`        | Warnings for unknown config keys      |
| `anyhow`               | Error handling                        |
| `log`                  | Logging facade                        |
| `env_logger`           | Log output backend                    |
| `indexmap`             | Insertion-order-preserving maps       |
| `coitrees`             | Cache-oblivious interval trees        |
| `rayon`                | Data parallelism                      |
| `rand` / `rand_chacha` | Reproducible random sampling          |
| `flate2`               | Gzip decompression (annotation files) |

## Duplicate Marking Validation

RustQC verifies that BAM files have been processed by a duplicate-marking tool before
running the RNA duplication analysis. This is implemented in two layers:

1. **Pre-flight `@PG` header check** (`counting::verify_duplicates_marked`): Parses the
   BAM header text for `@PG` lines and checks the `ID:` and `PN:` fields against
   `KNOWN_DUP_MARKERS` (Picard MarkDuplicates, samblaster, sambamba, biobambam, etc.).
   Exits with `anyhow::bail!()` if no known tool is found.
2. **Post-hoc zero-duplicates check**: After counting, if `total_dup == 0` with
   `total_mapped > 0`, bails with an error — catches cases where the header is present
   but duplicates weren't actually flagged.

Both checks are skipped when `--skip-dup-check` is passed (stored as `RnaArgs.skip_dup_check`,
forwarded to `count_reads()` as the `skip_dup_check: bool` parameter), and when dupRadar
is not running (only dupRadar needs duplicate-marked input).

## Notes for Agents

- RustQC also builds for the browser (`wasm64-unknown-unknown`, nightly, `./web/build.sh`;
  see `web/README.md`; it runs on the docs site's `/run/` page). To keep that build working, library and binary code must:
  open and create files through `crate::fs` (`rustqc::fs` in the binary), never
  `std::fs` (tests may use `std::fs`); write plots with `rna::plot_file::{write_png,
  write_svg}`, not plotters' path-based backends; get threads from
  `io::with_pool` / `io::run_parallel` rather than `ThreadPoolBuilder` or
  `std::thread`; and use noodles' reader-based constructors (`build_from_reader`,
  `bai::io::Reader`) rather than its `fs` helpers or `build_from_path`.
  Check with `cargo +nightly build --release --target wasm64-unknown-unknown -Z build-std=panic_abort,std`.

- A `.pre-commit-config.yaml` is provided for local git hooks (fmt, clippy, file hygiene).
  Use [prek](https://github.com/j178/prek) (`prek install`) or the original
  [pre-commit](https://pre-commit.com/) to activate them.
- The crate is both a library (`src/lib.rs`, published to crates.io/docs.rs) and a binary (`src/main.rs`).
- Release builds use aggressive optimization (`lto = true`, `codegen-units = 1`, `strip = true`).
- Test data is generated by `tests/create_test_data.R` — do not modify `tests/expected/` by hand.
- Float output formatting must match R's behavior (15 significant digits, "NA" for NaN, trailing-zero trimming).
- The pipeline processes BAM files which can be very large — performance matters.
- System dependencies needed for building: none beyond the Rust toolchain. noodles handles BAM/SAM/CRAM I/O, `src/rna/rng.rs` ports the C++ RNG that preseq's bootstrap needs, and plot text uses plotters' `ab_glyph` backend with DejaVu Sans bundled in `assets/fonts/` (registered in `src/rna/fonts.rs`), all in pure Rust.
- The whole-workflow benchmark (upstream tools one after another, RustQC thread scaling) comes
  from `scripts/benchmark_all.py` on one AWS instance; `scripts/update_docs_benchmarks.py`
  writes its results to `docs/src/data/full-benchmark.json`, which the homepage chart,
  Benchmark Details, the CPU scaling table and the tool pages' run-time tables read, and
  draws the CPU scaling chart (`docs/public/benchmarks/cpu_scaling_{light,dark}.svg`). The
  headline numbers are also written out in prose (homepage card, introduction, Benchmark
  Details, performance page, README caption) and in the README images
  `docs/public/benchmarks/benchmark_{light,dark}.png` (screenshots of `BenchmarkChart`);
  update those by hand when the benchmark is rerun.
- The per-tool charts in `docs/src/content/docs/usage/performance.mdx` and the changelog
  pages read `docs/src/data/per-tool-benchmarks.json`, from `scripts/benchmark_per_tool.py`
  run locally; the performance page documents the inputs and how to run it. The GM12878 BAM is GRCh37, so use the GRCh37 Ensembl GTF (not
  GENCODE), check that the `.bai` covers every record, and keep the BAM on a local SSD.
- The tool pages show each RustQC plot next to the upstream tool's plot for the same
  GM12878 BAM (`docs/public/benchmarks/large/`). `scripts/update_docs_plots.py` refreshes
  the RustQC side for each release. The upstream side changes only when nf-core/rnaseq
  moves to a new tool version; RSeQC's geneBody_coverage plot is drawn from a BED of
  RustQC's transcripts (`scripts/gene_body_bed.py`), and its read_GC plot from
  `read_GC.py`'s R script rendered at 1024×1024 like the others.
- The YAML config mirrors the CLI subcommand hierarchy: all RNA-Seq settings live
  under a top-level `rna:` key. `rna.tools` is the config form of `--tools`.
  When adding a tool, add a `Tool` variant (named after its config section) and
  handle it in `select_tools` / `enabled_tools`. Within `rna:`, output toggles are nested under
  `dupradar:` and `featurecounts:` keys. Each output file can be individually
  enabled/disabled (all default to `true`).
- Under `rna:`, there are sections for each of the 11 RSeQC tools (`bam_stat:`,
  `infer_experiment:`, `read_duplication:`, `read_distribution:`, `junction_annotation:`,
  `junction_saturation:`, `inner_distance:`, `tin:`, `split_bam:`, `gene_body_coverage:`,
  `read_gc:`). Each has an `enabled: bool` toggle
  and tool-specific parameter overrides. CLI flags take precedence over config values.
  `split_bam:` also has `bed` (required for it to run) and `write_bams`; its BED
  chromosomes match alignment reference names, not GTF-mapped names.
- `split_bam` parity fixtures (`tests/data/split_bam_test.*`, `tests/expected/split_bam/`)
  are generated by `tests/create_split_bam_test_data.sh` with RSeQC 5.0.4; do not edit by hand.
- `gene_body_coverage` samples 100 percentile positions per representative transcript
  using a direct port of RSeQC's `mystat.percentile_list`, including Python's
  round-half-to-even. Do not replace that with `f64::round` — it shifts sampled
  positions by a base and changes bin counts.
- `read_gc` follows upstream `readGC` filters: skip unmapped/QC-fail/below-MAPQ,
  but keep secondary alignments and duplicates. Bins follow Python's `%4.2f`
  (ties to even), which Rust's `{:.2}` reproduces; do not bin with `f64::round`.
- RSeQC 5.0.4 parity fixtures for these two (`tests/data/test_genes.bed`,
  `tests/data/read_gc/test.dna.bam`, `tests/expected/rseqc/`) came from upstream
  runs (`geneBody_coverage.py` on `tests/data/test.bam`, `read_GC.py -q 30`); do not edit by hand.
- samtools parity fixtures (`tests/expected/samtools/`, inputs in `tests/data/samtools_stats/`)
  come from samtools 1.25, the version nf-core/rnaseq uses; regenerate them with the commands
  in `tests/expected/samtools/README.md`, do not edit by hand.
- Under `rna:`, there are also sections for `preseq:`, `qualimap:`, `bigwig:`,
  `flagstat:`, `idxstats:`, and `samtools_stats:`. Each has an `enabled: bool` toggle.
  `bigwig:` mirrors `bedtools genomecov` options: `tracks` (`combined`/`forward`/`reverse`;
  unset = combined, plus forward/reverse for stranded libraries, labels swapped for
  reverse-stranded ones), `split` (`-split`, default true), `du` (`-du`, default true),
  `scale`, `bga`, `read_end` (`5p`/`3p`), `fragment_size` (`-fs`); CLI `--bigwig-*`
  and `--skip-bigwig`. The defaults must keep producing nf-core/rnaseq's files.
- The bigWig parity fixtures `tests/expected/bigwig/<bam>.<case>.bedGraph` (and
  `tests/data/bigwig_edge.bam`, from `bigwig_edge.sam`) are real bedtools 2.31.1
  `genomecov` output, regenerated by `tests/create_bigwig_test_data.sh`; do not edit
  by hand. The bigWig writer's zoom levels follow UCSC `bbiWriteZoomLevels` (f32
  summaries, first level from the average interval size); keep them that way so
  `bigWigSummary` and genome browsers give the same answers as for UCSC's files.
  Preseq has additional parameters: `max_extrap`, `step_size`, `n_bootstraps`,
  `confidence_level`, `seed`, `max_terms`, `defects`. TIN has `sample_size` and
  `min_coverage`.
- The `featurecounts/output.rs` module produces featureCounts-compatible output files (counts TSV,
  summary, biotype counts, and MultiQC files). These are generated in the same pass as
  the dupRadar analysis — no separate featureCounts run is needed.
- The GTF parser (`gtf.rs`) accepts extra attribute names to extract (e.g., `gene_biotype`,
  `gene_type`) and stores them in `Gene.attributes`. The biotype attribute name is
  configurable via `--biotype-attribute` CLI flag or `featurecounts.biotype_attribute`
  in the YAML config.
- GENCODE GTFs use `gene_type` while Ensembl GTFs use `gene_biotype`. The tool
  auto-detects which is present and falls back gracefully with a warning if neither is found.
- GTF annotation files can be provided plain or gzip-compressed (`.gz`).
  Detection is based on file magic bytes, not the file extension. The shared `io` module
  (`src/io.rs`) provides an `open_reader()` helper that transparently handles both formats.
