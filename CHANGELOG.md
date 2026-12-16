# RustQC Changelog

## [Version 1.0.0](https://github.com/seqeralabs/RustQC/releases/tag/v1.0.0) - 2026-12-04

RustQC 1.0 adds bigWig coverage tracks and three more RSeQC tools, and its results now match the upstream tools that the next nf-core/rnaseq release uses: samtools 1.25, Subread featureCounts 2.1.1, RSeQC 5.0.4, Qualimap 2.3, preseq 3.2.0 and dupRadar 1.38.0. It is also pure Rust now: building it needs only a Rust toolchain, and the Linux binary needs only the standard C libraries.

### Upgrading from 0.2

- More output files by default
  - bigWig coverage tracks, `geneBody_coverage` and `read_GC` run by default and write new files. Turn them off with `--skip-bigwig`, `--skip-gene-body-coverage` and `--skip-read-gc`, or with `enabled: false` in the config file.
- Some numbers change
  - Several outputs now match the upstream tools more exactly, so values can differ from RustQC 0.2. The largest changes are TIN (about 2% higher, now the same as `tin.py`), `samtools stats` and the Qualimap 5'-3' bias. See "Closer match to the upstream tools" below.
- Same output at any thread count
  - Output files are now the same whatever `--threads` you use, apart from timestamps.
- Building from source
  - `cargo install rustqc` now needs Rust 1.99 or newer, and no longer needs cmake, a C++ compiler, htslib or fontconfig.

### New features

- bigWig coverage tracks ([#114], [#112])
  - Written in the same pass over the BAM file as everything else. By default you get nf-core/rnaseq's files: `{sample}.bigWig`, plus `{sample}.forward.bigWig` and `{sample}.reverse.bigWig` for stranded libraries.
  - The tracks match `bedtools genomecov` followed by UCSC `bedClip` and `bedGraphToBigWig`, so genome browsers and `bigWigSummary` show the same values.
  - `--bigwig-*` flags and the `rna.bigwig` config section give the `genomecov` options (`-split`, `-du`, `-strand`, `-scale`, `-bga`, `-5`/`-3`, `-fs`).
- RSeQC `geneBody_coverage` and `read_GC` ([#134], [#238])
  - Both give the same results as RSeQC 5.0.4, and MultiQC shows them as RSeQC output.
- RSeQC `split_bam` ([#191])
  - `--split-bam-bed rRNA.bed` counts the reads that overlap the regions in a BED file, the reads that don't, and the unmapped or QC-failed reads, for example to measure rRNA content. The counts are identical to `split_bam.py`.
  - `--split-bam-write-bams` also writes the three BAM files, as `split_bam.py` does.
- featureCounts `-M` and `-O` ([#191])
  - `--count-multi-mapping` and `--count-multi-overlapping` count multi-mapping and multi-overlapping reads, as Subread featureCounts' `-M` and `-O` do.
- Run only the tools you need with `--tools` ([#222], [#173])
  - For example, `--tools samtools_stats,flagstat,idxstats`. Tools you leave out cost no time.
  - `--gtf` is only required when a selected tool needs the annotation.
- `--cram-decode-md` ([#210])
  - Like htslib, RustQC fills in the `NM` and `MD` tags when it reads CRAM, so `samtools stats` mismatch counts and `split_bam` BAM files are the same as for BAM input. `--cram-decode-md auto|always|never` controls this, as htslib's `decode_md` option does.
- Use RustQC as a Rust library ([#101])
  - Add `rustqc` to your `Cargo.toml` to call the analyses from your own Rust code. See the [library docs](https://seqeralabs.github.io/RustQC/usage/library/).

### Closer match to the upstream tools

- samtools `stats` and `flagstat` match samtools 1.25 ([#198], [#224])
  - The coverage (`COV`), GC-depth (`GCD`) and error-rate figures had small differences on some inputs. They now match exactly.
  - samtools 1.25 itself changed three things, and RustQC follows: long spliced reads no longer wrap around in the coverage distribution, duplicated reads and bases leave out secondary and supplementary records, and pairs with an insert size of 0 are left out of the insert size average.
  - `flagstat` now fills in the QC-failed column, which was always 0.
- TIN matches `tin.py` ([#194], [#195])
  - TIN was about 2% lower than RSeQC's, and some transcripts came out as 0. It now applies the same base-quality, overlapping-mate and read-depth rules as `tin.py`, and rows come out in the same order.
- featureCounts matches Subread featureCounts 2.1.1 ([#193], [#206], [#224])
  - The Chr, Start, End and Strand columns now list each gene's exons in the same order as Subread, so the whole counts file is identical.
  - Supplementary and QC-failed records are counted, and mates are paired, the same way as in Subread. This also applies to dupRadar's paired-end counting.
- Qualimap matches Qualimap 2.3 ([#204])
  - The 5'-3' bias is calculated as Qualimap does it, numbers are formatted the same way (`60%` rather than `60.0%`), and reads are selected the same way.
- dupRadar's MultiQC files match the nf-core module ([#203])
  - `_dup_intercept_mqc.txt` and `_duprateExpDensCurve_mqc.txt` now have the same layout as the nf-core dupradar module's files, so they show the same way in an nf-core/rnaseq MultiQC report.
- `junction_saturation` uses RSeQC's sampling points ([#201])
- Plots ([#211], [#212], [#234])
  - Plot text uses a bundled DejaVu Sans font, so plots look the same on every system. Text is a little larger, and bold titles are now bold.
  - Some y-axes repeated a label or showed `0` on every tick. They now show the correct values.
  - Pie chart labels no longer overlap, and the boxes on the dupRadar density plot sit inside the plot instead of below it.

### Bug fixes

- Fix a crash (stack overflow) when reading CRAM 3.1 files with more than one thread ([#220], [#151])
- preseq writes `{sample}.preseq_skipped.txt` with the reason when it cannot estimate library complexity, instead of writing nothing ([#215])
- `--infer-experiment-sample-size` now limits the number of reads `infer_experiment` uses; before, it was ignored ([#216])
- Clearer errors when no reads are assigned to genes ([#217])
  - A GTF file with no usable genes (empty, GFF3, no `exon` features or no `gene_id`) now gives an error that says what is wrong with it.
  - "Chromosome name mismatch" is only reported when no chromosome names match. Otherwise the error points to the annotation, genome assembly or strandedness.
- A `chromosome_mapping` that maps two GTF names to the same alignment name is now rejected when the config file loads ([#205])
- With several input files, each Qualimap report goes in its own `<sample>.qualimap/` folder. Before, the reports overwrote each other in `qualimap/` ([#228], [#236])

### Installation and performance

- Pure Rust ([#118], [#211])
  - BAM, SAM and CRAM reading moved from htslib (C) to [noodles](https://crates.io/crates/noodles), the preseq random number generator was ported to Rust, and plot text no longer uses fontconfig or FreeType.
  - Building from source needs only a Rust toolchain (1.99 or newer, [#223]). On Linux, the binary needs only the standard C libraries.
- Linux release binaries run on older systems ([#102], [#97])
  - They are built on Ubuntu 22.04, so they run on Linux distributions with glibc 2.35 or newer.
- Faster and smaller ([#118], [#209], [#139], [#140], [#239])
  - Peak memory is about 30% lower than RustQC 0.2 on our benchmark BAM, and run time is the same or a little faster.
  - Output files are written through buffers, which makes small runs up to 3.7× faster.
  - GTF parsing is faster, which helps most with full-genome annotations.
  - `infer_experiment` stops comparing a read with transcripts that end before it, so it uses about 40% less CPU time on a full-genome annotation.

[#97]: https://github.com/seqeralabs/RustQC/issues/97
[#101]: https://github.com/seqeralabs/RustQC/pull/101
[#102]: https://github.com/seqeralabs/RustQC/pull/102
[#112]: https://github.com/seqeralabs/RustQC/issues/112
[#114]: https://github.com/seqeralabs/RustQC/pull/114
[#118]: https://github.com/seqeralabs/RustQC/pull/118
[#134]: https://github.com/seqeralabs/RustQC/pull/134
[#139]: https://github.com/seqeralabs/RustQC/pull/139
[#140]: https://github.com/seqeralabs/RustQC/pull/140
[#151]: https://github.com/seqeralabs/RustQC/issues/151
[#173]: https://github.com/seqeralabs/RustQC/issues/173
[#191]: https://github.com/seqeralabs/RustQC/pull/191
[#193]: https://github.com/seqeralabs/RustQC/pull/193
[#194]: https://github.com/seqeralabs/RustQC/pull/194
[#195]: https://github.com/seqeralabs/RustQC/pull/195
[#198]: https://github.com/seqeralabs/RustQC/pull/198
[#201]: https://github.com/seqeralabs/RustQC/pull/201
[#203]: https://github.com/seqeralabs/RustQC/pull/203
[#204]: https://github.com/seqeralabs/RustQC/pull/204
[#205]: https://github.com/seqeralabs/RustQC/pull/205
[#206]: https://github.com/seqeralabs/RustQC/pull/206
[#209]: https://github.com/seqeralabs/RustQC/pull/209
[#210]: https://github.com/seqeralabs/RustQC/pull/210
[#211]: https://github.com/seqeralabs/RustQC/pull/211
[#212]: https://github.com/seqeralabs/RustQC/pull/212
[#215]: https://github.com/seqeralabs/RustQC/pull/215
[#216]: https://github.com/seqeralabs/RustQC/pull/216
[#217]: https://github.com/seqeralabs/RustQC/pull/217
[#220]: https://github.com/seqeralabs/RustQC/pull/220
[#222]: https://github.com/seqeralabs/RustQC/pull/222
[#223]: https://github.com/seqeralabs/RustQC/pull/223
[#224]: https://github.com/seqeralabs/RustQC/pull/224
[#228]: https://github.com/seqeralabs/RustQC/pull/228
[#234]: https://github.com/seqeralabs/RustQC/pull/234
[#236]: https://github.com/seqeralabs/RustQC/pull/236
[#238]: https://github.com/seqeralabs/RustQC/pull/238
[#239]: https://github.com/seqeralabs/RustQC/pull/239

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
