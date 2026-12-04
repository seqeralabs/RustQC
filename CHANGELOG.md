# RustQC Changelog

## [Unreleased]

### Features

- Add `--tools` to run only the named tools, for example `--tools samtools_stats,flagstat,idxstats` ([#173](https://github.com/seqeralabs/RustQC/issues/173))
  - Names are the config section names; also settable as `rna.tools` in the config file. A tool list overrides the `enabled` toggles, and `--skip-*` flags still apply
  - `--gtf` is now only required when a selected tool uses the annotation
  - Deselected tools cost nothing: without `dupradar` or `featurecounts`, the gene-overlap lookup, gene counting and mate pairing are skipped, and samtools `stats` counters are only collected when `samtools_stats` runs
  - The duplicate-marking check now only runs when dupRadar runs
- Add RSeQC `geneBody_coverage` and `read_GC`, validated against RSeQC 5.0.4 (#127, #134)
- Add bigWig genome coverage tracks in the existing BAM streaming pass, matching `bedtools genomecov` + UCSC `bedClip` + `bedGraphToBigWig` ([#112](https://github.com/seqeralabs/RustQC/issues/112), [#114](https://github.com/seqeralabs/RustQC/pull/114))
  - By default writes nf-core/rnaseq's files: `{sample}.bigWig` (`-split -bg`), plus `{sample}.forward.bigWig` / `{sample}.reverse.bigWig` (`-split -du -strand +/-`, swapped for reverse-stranded libraries) for stranded libraries
  - Options for `-split`, `-du`, `-strand` (track selection), `-scale`, `-bga`, `-5`/`-3` and `-fs`, under `rna.bigwig` in the config and as `--bigwig-*` flags; `--skip-bigwig` turns the tracks off
  - Pure-Rust bigWig writer with `bedGraphToBigWig`'s file layout, zoom levels and zoom summaries; no C dependencies

### Bug fixes

- Fix a stack overflow when reading CRAM 3.1 files written with samtools' default codecs using more than one thread (#151)

### Other changes

- Match the tool versions of the next nf-core/rnaseq release: samtools 1.25 and Subread featureCounts 2.1.1 (were 1.22.1 and 2.0.6)
  - `samtools stats`: the `COV` coverage distribution no longer wraps long spliced alignments around samtools' coverage buffer; *reads duplicated* and *bases duplicated* leave out secondary and supplementary records; pairs with TLEN 0 are left out of the insert size average and standard deviation
  - `flagstat`, `idxstats` and the featureCounts counts and summaries are unchanged; the featureCounts header now names v2.1.1
- Migrate BAM/SAM/CRAM I/O from rust-htslib to pure-Rust [noodles](https://crates.io/crates/noodles) (#113)
- Simplify build requirements: no cmake or htslib system libraries needed
- Bump MSRV to Rust 1.99 (required by noodles 0.121)

## [Version 0.2.1](https://github.com/seqeralabs/RustQC/releases/tag/v0.2.1) - 2026-04-09

### Bug fixes

- Fix SIMD builds by scoping rustflags to target triple with explicit `--target` (#90, #91)

### Other changes

- Trigger releases via workflow dispatch instead of tag push (#92)

## [Version 0.2.0](https://github.com/seqeralabs/RustQC/releases/tag/v0.2.0) - 2026-04-09

### Features

- Ship SIMD-optimized binaries with CPU detection and upgrade hints (#81)
- Write `CITATIONS.md` with upstream tool versions (#87)
- Add XDG config discovery and deep-merge support (#88)

### Bug fixes

- Replace header-based duplicate check with flag-based detection (#84)
- Use `.log` extension for junction_annotation output (#80)

### Other changes

- Bump docker/login-action from 4.0.0 to 4.1.0 (#78)
- Bump vite from 7.3.1 to 7.3.2 in docs (#77)
- Bump defu from 6.1.4 to 6.1.6 in docs (#74)

## [Version 0.1.1](https://github.com/seqeralabs/RustQC/releases/tag/v0.1.1) - 2026-04-02

### Bug fixes

- Fix featureCounts summary to use gene-level stats; add biotype summary (#66)
- Fix inner_distance histogram to include overflow bucket in bulk cutoff loop (#67)

### Other changes

- Add crates.io publishing to release workflow (#62)
- Documentation fixes (#70)

## [Version 0.1.0](https://github.com/seqeralabs/RustQC/releases/tag/v0.1.0) - 2026-04-01

Initial release of RustQC -- fast quality control tools for sequencing data, written in Rust.

A single `rustqc rna` command runs 15 QC analyses in one pass over the BAM file, producing output that is format- and numerically identical to the upstream tools and fully compatible with [MultiQC](https://multiqc.info/).

### Tools

- **dupRadar** -- PCR duplicate rate vs. expression analysis with density scatter plots, boxplots, and expression histograms. 14-column duplication matrix with logistic-regression model fitting matching the [R dupRadar](https://github.com/ssayols/dupRadar) package.
- **featureCounts** -- Gene-level read counting with assignment summary, compatible with [Subread featureCounts](http://subread.sourceforge.net/). Includes per-biotype read counting and MultiQC integration.
- **RSeQC** (8 tools) -- [RSeQC](https://rseqc.sourceforge.net/)-compatible implementations of bam_stat, infer_experiment, read_duplication, read_distribution, junction_annotation, junction_saturation, inner_distance, and TIN (Transcript Integrity Number). Includes native plot generation (PNG + SVG) with no R dependency.
- **preseq** -- Library complexity extrapolation (`lc_extrap`) matching [preseq](http://smithlabresearch.org/software/preseq/) v3.2.0, including C++ RNG FFI for reproducible bootstrap sampling.
- **Qualimap rnaseq** -- Gene body coverage profiling, read genomic origin, junction analysis, and transcript coverage bias matching [Qualimap](http://qualimap.conesalab.org/).
- **samtools** -- flagstat, idxstats, and full stats output (SN section + all histogram sections) matching [samtools](http://www.htslib.org/).

### Features

- Single static binary with no runtime dependencies
- SAM, BAM, and CRAM input support (auto-detected)
- Multi-threaded alignment processing with htslib thread pool
- GTF annotation support (gzip-compressed files accepted)
- YAML configuration for output control, chromosome name mapping, and tool parameters
- Multiple BAM file support via positional arguments
- `--sample-name` flag to override BAM-derived sample name in output filenames
- Per-tool seed flags (`--tin-seed`, `--junction-saturation-seed`, `--preseq-seed`) for reproducible results
- Docker container at `ghcr.io/seqeralabs/rustqc`
- Cross-platform builds (Linux x86_64/aarch64, macOS x86_64/aarch64)
