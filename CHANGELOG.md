# RustQC Changelog

## [Version 1.0.1](https://github.com/seqeralabs/RustQC/releases/tag/v1.0.1) - Unreleased

### New features

- RustQC runs in the browser: the docs site's [Run in your browser](https://seqeralabs.github.io/RustQC/run/) page runs `rustqc rna` on files from your computer, which are never uploaded, and gives the same output files as the command line ([#297], [#272])

### Bug fixes

- A gzipped reference FASTA without its indexes is no longer loaded whole by every reader ([#293], [#285])
  - RustQC decompresses it once to a temporary file in `$TMPDIR` and removes it at the end of the run. On the GM12878 benchmark BAM with `-t 8` and a bgzipped reference without indexes, peak memory drops from 29.6 GB to 5.8 GB.
  - A reference compressed with plain `gzip`, which 1.0.0 rejected, now works too.
- dupRadar's `_intercept_slope.txt` prints the intercept and slope with 15 significant digits, as R's `paste()` does and as the `_mqc` file already did ([#292], [#279])
- inner_distance counts a pair whose mates are on different chromosomes at the same mate as RSeQC, so `inner_distance.txt` lists it in the same place and the same pairs fall inside `--inner-distance-sample-size` ([#292], [#279])
- preseq with `defects: true` redraws a bootstrap replicate that has fewer than 4 usable terms, as upstream preseq does, instead of keeping it ([#290], [#286])

### Other changes

- Between releases, `main` carries a `-dev` version (now `1.0.1-dev`), so `:dev` images and source builds don't report a released version. The Release workflow refuses to release a `-dev` version ([#295], [#294])
- A test checks that the gene body fixture gives the same output at every thread count ([#291])
- Lower peak memory: read_duplication keys its maps with two `u64`s instead of a `u128`, and per-thread results are merged into the largest map. On the GM12878 benchmark BAM with every tool and `-t 8`, peak memory drops from 11.6 GB to 10.6 GB ([#297])
- Library API: `ReadDupAccum`'s `seq_dup` and `pos_dup` fields are no longer public ([#297])

[#272]: https://github.com/seqeralabs/RustQC/pull/272
[#279]: https://github.com/seqeralabs/RustQC/issues/279
[#285]: https://github.com/seqeralabs/RustQC/issues/285
[#286]: https://github.com/seqeralabs/RustQC/issues/286
[#290]: https://github.com/seqeralabs/RustQC/pull/290
[#291]: https://github.com/seqeralabs/RustQC/pull/291
[#292]: https://github.com/seqeralabs/RustQC/pull/292
[#293]: https://github.com/seqeralabs/RustQC/pull/293
[#294]: https://github.com/seqeralabs/RustQC/issues/294
[#295]: https://github.com/seqeralabs/RustQC/pull/295
[#297]: https://github.com/seqeralabs/RustQC/pull/297

**Full Changelog**: https://github.com/seqeralabs/RustQC/compare/v1.0.0...v1.0.1

## [Version 1.0.0](https://github.com/seqeralabs/RustQC/releases/tag/v1.0.0) - 2026-12-18

RustQC 1.0 adds bigWig coverage tracks and three more RSeQC tools, and its results now match the upstream tools that the next nf-core/rnaseq release uses: samtools 1.25, Subread featureCounts 2.1.1, RSeQC 5.0.4, Qualimap 2.3, preseq 3.2.0 and dupRadar 1.38.0.

A default run also takes less than half the time it did in v0.2, even with the new tools switched on. It is also pure Rust now: building it needs only a Rust toolchain, and the Linux binary needs only the standard C libraries.

Massive thank you to @rhassaine who drove much of the work in this release. Also to new contributors @NicoDeVeaux and @BenjaminDEMAILLE. Project is maintained by @ewels.

### Upgrading from 0.2

- More output files by default
  - bigWig coverage tracks, `geneBody_coverage` and `read_GC` run by default and write new files. Turn them off with `--skip-bigwig`, `--skip-gene-body-coverage` and `--skip-read-gc`, or with `enabled: false` in the config file.
- Some numbers change
  - Several outputs now match the upstream tools more exactly, so values can differ from RustQC 0.2. The largest changes are TIN (about 2% higher, now the same as `tin.py`), `samtools stats` and the Qualimap 5'-3' bias. See "Closer match to the upstream tools" below.
- Faster
  - A default run takes less than half the time and CPU of RustQC 0.2.1, with about the same peak memory, so jobs sized for 0.2 still fit. See "Installation and performance" below.
- Same output at any thread count
  - Output files are now the same whatever `--threads` you use, apart from timestamps.
- Building from source
  - `cargo install rustqc` now needs Rust 1.99 or newer, and no longer needs cmake, a C++ compiler, htslib or fontconfig.
- `--json-summary` takes its path after `=`
  - Write `--json-summary=summary.json` or `-j=summary.json`. In 0.2, `-j a.bam b.bam` took the first BAM file as the summary path and overwrote it.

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
  - Public structs and enums are `#[non_exhaustive]` and internal items are hidden from the docs, so later 1.x releases can add fields and variants without breaking your code ([#256]).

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
- Qualimap matches Qualimap 2.3 ([#204], [#207], [#249])
  - The 5'-3' bias is calculated as Qualimap does it, numbers are formatted the same way (`60%` rather than `60.0%`), and reads are selected the same way.
  - An infinite 5'-3' bias is written as `inf` instead of `∞`, which MultiQC reads as infinity.
  - A proper pair with a supplementary alignment (an `SA` tag, for example from STAR's `--chimOutType WithinBAM`) is grouped with its supplementary record, as Qualimap does. This only changes results for BAMs with chimeric alignments.
- dupRadar's MultiQC files match the nf-core module ([#203])
  - `_dup_intercept_mqc.txt` and `_duprateExpDensCurve_mqc.txt` now have the same layout as the nf-core dupradar module's files, so they show the same way in an nf-core/rnaseq MultiQC report.
- `junction_saturation` uses RSeQC's sampling points ([#201])
- `junction_annotation` names chromosomes after the BAM, as RSeQC does ([#265])
  - With `chromosome_mapping` or `chromosome_prefix`, the junction files printed the GTF's chromosome names (for example `chr6` for a BAM's `6`).
- preseq rejects the same bootstrap draws as preseq 3.2.0 ([#266])
  - On small or sparse libraries, RustQC kept some bootstrap draws that preseq rejects, which shifted the estimates and confidence intervals. They now match.
- preseq's interpolated `lc_extrap` rows match preseq 3.2.0 on large libraries ([#268])
  - Rows below the library's total read count could differ by a few reads (about 1e-7 relative) on libraries of tens of millions of reads.
- `read_duplication` ignores `=` and `X` CIGAR operations, as RSeQC does ([#258])
  - They only appear in BAMs that use them instead of `M`, for example from minimap2 `--eqx`.
- Plots ([#211], [#212], [#234])
  - Plot text uses a bundled DejaVu Sans font, so plots look the same on every system. Text is a little larger, and bold titles are now bold.
  - Some y-axes repeated a label or showed `0` on every tick. They now show the correct values.
  - Pie chart labels no longer overlap, and the boxes on the dupRadar density plot sit inside the plot instead of below it.

### Bug fixes

- Fix a crash (stack overflow) when reading CRAM 3.1 files with more than one thread ([#220], [#151])
- With CRAM input, unmapped reads in the `split_bam` BAM files get MAPQ 0, as samtools gives them. Before, they got 255 ([#230])
- preseq writes `{sample}.preseq_skipped.txt` with the reason when it cannot estimate library complexity, instead of writing nothing ([#215])
- `--infer-experiment-sample-size` now limits the number of reads `infer_experiment` uses; before, it was ignored ([#216])
- Clearer errors when no reads are assigned to genes ([#217])
  - A GTF file with no usable genes (empty, GFF3, no `exon` features or no `gene_id`) now gives an error that says what is wrong with it.
  - "Chromosome name mismatch" is only reported when no chromosome names match. Otherwise the error points to the annotation, genome assembly or strandedness.
- A `chromosome_mapping` that maps two GTF names to the same alignment name is now rejected when the config file loads ([#205])
- With several input files, each Qualimap report goes in its own `<sample>.qualimap/` folder. Before, the reports overwrote each other in `qualimap/` ([#228], [#236])
- Gzipped GTF and BED files are read to the end ([#251])
  - Files compressed with `bgzip`, or made by joining gzip files, were cut off after their first block, about 64 KiB of text.
- Reads stored without base qualities (`*` in SAM) no longer crash `samtools stats` ([#259])
  - They are counted as samtools does, as quality 255. A SAM record whose `QUAL` and `SEQ` lengths differ is now an error.
- A SAM read flagged as mapped but at position 0 is treated as unmapped, as samtools does ([#262])
  - Before, several tools used a wrapped-around position for it. A BED12 line in `split_bam` whose blocks overflow is now an error.
- Malformed input gives a clear error before the BAM is read ([#252])
  - BAM records that refer to a reference missing from the header, GTF lines with a start of 0 or a coordinate too large for BAM, and out-of-range tool settings are rejected up front. For example, a preseq step size of 0 used to hang the run after the BAM pass.
  - With `--paired`, records without the paired flag are counted and reported once per BAM.
- On macOS, the user config is read from `$XDG_CONFIG_HOME/rustqc/rustqc.yml` (default `~/.config/rustqc/rustqc.yml`), as the docs say ([#253])
  - `~/Library/Application Support/rustqc/rustqc.yml`, which earlier versions read instead, is still loaded, just below it in priority.
- File names with quotes or backslashes no longer break the generated R scripts, and the Qualimap report HTML-escapes them ([#254])
  - `--sample-name` rejects an empty name, `.`, `..`, and names containing `/` or `\`.
- `--tin-seed` and `tin.seed` never changed the output, because TIN is deterministic. They are still accepted, but the flag is now hidden ([#258])
- Unknown config keys give a warning, and `--paired=false` / `--flat-output=false` override the config file ([#280])
- An empty BAM, or `--paired` on single-end reads, no longer fails the whole sample ([#273])
- Biotype outputs are written when the featureCounts counts and summary files are turned off ([#277])
- preseq writes `preseq_skipped.txt` where upstream preseq gives an error, instead of a curve of `NaN` values, and `defects: true` now works ([#275])
- Unsorted BAM files are detected: TIN, `geneBody_coverage` and bigWig are skipped with a warning instead of giving wrong numbers, and `samtools stats` reports `is sorted: 0` ([#274])
- The alignment format is read from the file contents, not the extension ([#283])
- An index named `sample.bai` (Picard's default) or `sample.crai` is found, so these files no longer run on one thread ([#288])
- An empty or fully commented-out config file, or an empty section such as `rna:`, no longer erases the settings from lower-priority config files ([#288])
- CRAM input without `--reference` fails at the start even when `REF_PATH` is set. RustQC never read `REF_PATH`, so these runs failed later ([#288])

### Installation and performance

- Pure Rust ([#118], [#211])
  - BAM, SAM and CRAM reading moved from htslib (C) to [noodles](https://crates.io/crates/noodles), the preseq random number generator was ported to Rust, and plot text no longer uses fontconfig or FreeType.
  - Building from source needs only a Rust toolchain (1.99 or newer, [#223]). On Linux, the binary needs only the standard C libraries.
- Linux release binaries run on older systems ([#102], [#97])
  - They are built on Ubuntu 22.04, so they run on Linux distributions with glibc 2.35 or newer.
- Faster ([#118], [#209], [#139], [#140], [#239])
  - On our 200M-alignment benchmark BAM, a default run takes 1m 50s instead of 4m 53s with 0.2.1 and uses about half the CPU time, even though it now runs three more tools. Peak memory is about the same (Apple M1 Pro, 8 threads).
  - Each tool on its own is faster too. The simple counters (`bam_stat`, `flagstat`, `idxstats`, `samtools_stats`) take about half the time and a fifth of the memory or less, and TIN and `junction_annotation` are about three times faster.
  - On a 32 vCPU AWS instance, the default run takes 2m 56s with 8 threads. The upstream tools it replaces take 11h 16m, run one after another. See the [performance page](https://seqeralabs.github.io/RustQC/usage/performance/) for the setup.
  - Output files are written through buffers, which makes small runs up to 3.7× faster.
  - GTF parsing is faster, which helps most with full-genome annotations.
  - `infer_experiment` stops comparing a read with transcripts that end before it, so it uses about 40% less CPU time on a full-genome annotation.
- Better use of threads ([#241], [#242], [#243], [#244], [#245], [#246], [#250])
  - Work is split between threads by the number of reads on each chromosome rather than its length, and the unmapped reads are read alongside the rest instead of afterwards.
  - TIN and `geneBody_coverage` share one pass over the reads, and `samtools stats`, Qualimap and the per-read lookups do less work for each read.
  - The three bigWig files are written at the same time, and the threads' results are combined in parallel.
- Docker image labels and tags ([#281])
  - Images carry OCI labels for their source repository and version.
  - Each release is also tagged without the `v` prefix (`1.0.0`, alongside `v1.0.0`, `1.0`, `1` and `latest`). The AVX2, AVX-512 and SVE images get the same version tags with their suffix, for example `1.0.0-avx2` and `1-avx2`.
  - The crate on crates.io no longer includes the benchmark scripts.
- Less memory with many reads whose mate is unmapped, as in STAR's `--outSAMunmapped Within` output ([#278])
- Qualimap uses far less memory on BAM files without `NH` tags, such as BWA or Bowtie 2 output ([#276])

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
[#207]: https://github.com/seqeralabs/RustQC/pull/207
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
[#230]: https://github.com/seqeralabs/RustQC/pull/230
[#234]: https://github.com/seqeralabs/RustQC/pull/234
[#236]: https://github.com/seqeralabs/RustQC/pull/236
[#238]: https://github.com/seqeralabs/RustQC/pull/238
[#239]: https://github.com/seqeralabs/RustQC/pull/239
[#241]: https://github.com/seqeralabs/RustQC/pull/241
[#242]: https://github.com/seqeralabs/RustQC/pull/242
[#243]: https://github.com/seqeralabs/RustQC/pull/243
[#244]: https://github.com/seqeralabs/RustQC/pull/244
[#245]: https://github.com/seqeralabs/RustQC/pull/245
[#246]: https://github.com/seqeralabs/RustQC/pull/246
[#249]: https://github.com/seqeralabs/RustQC/pull/249
[#250]: https://github.com/seqeralabs/RustQC/pull/250
[#251]: https://github.com/seqeralabs/RustQC/pull/251
[#252]: https://github.com/seqeralabs/RustQC/pull/252
[#253]: https://github.com/seqeralabs/RustQC/pull/253
[#254]: https://github.com/seqeralabs/RustQC/pull/254
[#256]: https://github.com/seqeralabs/RustQC/pull/256
[#258]: https://github.com/seqeralabs/RustQC/pull/258
[#259]: https://github.com/seqeralabs/RustQC/pull/259
[#262]: https://github.com/seqeralabs/RustQC/pull/262
[#265]: https://github.com/seqeralabs/RustQC/pull/265
[#266]: https://github.com/seqeralabs/RustQC/pull/266
[#268]: https://github.com/seqeralabs/RustQC/pull/268
[#273]: https://github.com/seqeralabs/RustQC/issues/273
[#274]: https://github.com/seqeralabs/RustQC/issues/274
[#275]: https://github.com/seqeralabs/RustQC/issues/275
[#276]: https://github.com/seqeralabs/RustQC/issues/276
[#277]: https://github.com/seqeralabs/RustQC/issues/277
[#278]: https://github.com/seqeralabs/RustQC/issues/278
[#280]: https://github.com/seqeralabs/RustQC/issues/280
[#281]: https://github.com/seqeralabs/RustQC/issues/281
[#283]: https://github.com/seqeralabs/RustQC/issues/283
[#288]: https://github.com/seqeralabs/RustQC/issues/288

### New Contributors

- @rhassaine made their first contribution in https://github.com/seqeralabs/RustQC/pull/192
- @NicoDeVeaux made their first contribution in https://github.com/seqeralabs/RustQC/pull/177
- @BenjaminDEMAILLE made their first contribution in https://github.com/seqeralabs/RustQC/pull/146

**Full Changelog**: https://github.com/seqeralabs/RustQC/compare/v0.2.1...v1.0.0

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
