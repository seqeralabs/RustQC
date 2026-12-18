---
title: Configuration File
description: YAML configuration file reference for RustQC, covering chromosome mapping, output toggles, and biotype settings.
---

The `rustqc rna` subcommand supports an optional YAML configuration file for
advanced settings that go beyond what CLI flags offer. Pass the config file with
`--config` / `-c`:

```bash
rustqc rna sample.bam --gtf genes.gtf -p -c config.yaml -o results/
```

All sections and fields are optional. Missing fields use their default values.
Unknown fields are ignored with a warning that names the full key (for example
`Ignoring unknown config key 'rna.tin.enabeld'`), so a typo does not pass
unnoticed and config files written for newer versions still load.

The configuration file mirrors the CLI subcommand hierarchy. All RNA-Seq QC
settings live under a top-level `rna:` key, matching the `rustqc rna` subcommand.

:::note
The `rna:` section controls all tools: dupRadar, featureCounts, the RSeQC tools
(including TIN and split_bam), Qualimap, bigWig coverage tracks, preseq, and samtools. Each tool has an `enabled` toggle
and tool-specific parameter overrides where applicable. A [`tools` list](#tool-selection)
runs only the listed tools.
CLI flags take precedence over config file values.
:::

## Config file discovery

RustQC automatically searches for configuration files in standard locations
following the [XDG Base Directory Specification](https://specifications.freedesktop.org/basedir-spec/latest/).
Multiple config files are loaded and **deep-merged** so that higher-priority
files only override the specific fields they set, leaving all other settings
from lower-priority files intact.

### Search order (lowest to highest priority)

| Priority | Source | Path |
|----------|--------|------|
| 1 | System config | First match in `$XDG_CONFIG_DIRS` (default `/etc/xdg/`) at `rustqc/rustqc.yml` |
| 2 | User config | `$XDG_CONFIG_HOME/rustqc/rustqc.yml` (default `~/.config/rustqc/rustqc.yml`) |
| 3 | `RUSTQC_CONFIG` env var | Path to any YAML file |
| 4 | `-c` / `--config` flag | Path to any YAML file |
| 5 | CLI flags / env vars | Override individual settings from any config source |

On macOS, `~/Library/Application Support/rustqc/rustqc.yml` is also loaded,
just below the user config in priority.

Use `-v` (verbose mode) to see which config files were loaded:

```bash
rustqc rna sample.bam --gtf genes.gtf -v
# Output includes:
#   Loaded config: /home/user/.config/rustqc/rustqc.yml (user)
```

### Merge behaviour

When multiple config files are found, they are deep-merged at the leaf level.
Only the fields explicitly set in a higher-priority file override the
corresponding fields from lower-priority files — sibling fields are preserved.

For example, given a system config:

```yaml
# /etc/xdg/rustqc/rustqc.yml
rna:
  preseq:
    seed: 1
    n_bootstraps: 200
  tin:
    enabled: false
```

And a user config:

```yaml
# ~/.config/rustqc/rustqc.yml
rna:
  preseq:
    seed: 42
```

The merged result is:

```yaml
rna:
  preseq:
    seed: 42          # overridden by user config
    n_bootstraps: 200  # preserved from system config
  tin:
    enabled: false     # preserved from system config
```

## Environment variables

Every CLI flag can also be set via an environment variable using the `RUSTQC_`
prefix. This is useful for CI pipelines, container environments, or shell
profiles where you want persistent defaults without a config file.

CLI flags always take precedence over environment variables.

:::tip
Run `rustqc rna --help` to see the associated environment variable for each flag.
:::

### Config file path

| Variable | Description |
|----------|-------------|
| `RUSTQC_CONFIG` | Path to a YAML config file. Merged between XDG discovery and the `-c` flag. |

### Input / Output

| Variable | CLI flag | Description |
|----------|----------|-------------|
| `RUSTQC_GTF` | `--gtf` | GTF gene annotation file |
| `RUSTQC_REFERENCE` | `--reference` | Reference FASTA (for CRAM) |
| `RUSTQC_CRAM_DECODE_MD` | `--cram-decode-md` | Regenerate `NM`/`MD` on CRAM input (`auto`/`always`/`never`) |
| `RUSTQC_OUTDIR` | `--outdir` | Output directory |
| `RUSTQC_SAMPLE_NAME` | `--sample-name` | Override sample name |
| `RUSTQC_FLAT_OUTPUT` | `--flat-output` | Flat output directory (`true`/`false`) |
| `RUSTQC_JSON_SUMMARY` | `--json-summary` | JSON summary output path |

### Library

| Variable | CLI flag | Description |
|----------|----------|-------------|
| `RUSTQC_STRANDED` | `--stranded` | `unstranded`, `forward`, or `reverse` |
| `RUSTQC_PAIRED` | `--paired` | Paired-end mode (`true`/`false`) |

### General

| Variable | CLI flag | Description |
|----------|----------|-------------|
| `RUSTQC_TOOLS` | `--tools` | Comma-separated list of tools to run |
| `RUSTQC_THREADS` | `--threads` | Number of threads |
| `RUSTQC_MAPQ` | `--mapq` | MAPQ quality cutoff |
| `RUSTQC_BIOTYPE_ATTRIBUTE` | `--biotype-attribute` | GTF biotype attribute name |
| `RUSTQC_COUNT_MULTI_MAPPING` | `--count-multi-mapping` | featureCounts `-M` |
| `RUSTQC_COUNT_MULTI_OVERLAPPING` | `--count-multi-overlapping` | featureCounts `-O` |
| `RUSTQC_SKIP_DUP_CHECK` | `--skip-dup-check` | Skip duplicate-marking check |
| `RUSTQC_QUIET` | `--quiet` | Suppress output |
| `RUSTQC_VERBOSE` | `--verbose` | Show additional detail |

### Tool parameters

| Variable | CLI flag |
|----------|----------|
| `RUSTQC_INFER_EXPERIMENT_SAMPLE_SIZE` | `--infer-experiment-sample-size` |
| `RUSTQC_MIN_INTRON` | `--min-intron` |
| `RUSTQC_JUNCTION_SATURATION_SEED` | `--junction-saturation-seed` |
| `RUSTQC_JUNCTION_SATURATION_MIN_COVERAGE` | `--junction-saturation-min-coverage` |
| `RUSTQC_JUNCTION_SATURATION_PERCENTILE_FLOOR` | `--junction-saturation-percentile-floor` |
| `RUSTQC_JUNCTION_SATURATION_PERCENTILE_CEILING` | `--junction-saturation-percentile-ceiling` |
| `RUSTQC_JUNCTION_SATURATION_PERCENTILE_STEP` | `--junction-saturation-percentile-step` |
| `RUSTQC_INNER_DISTANCE_SAMPLE_SIZE` | `--inner-distance-sample-size` |
| `RUSTQC_INNER_DISTANCE_LOWER_BOUND` | `--inner-distance-lower-bound` |
| `RUSTQC_INNER_DISTANCE_UPPER_BOUND` | `--inner-distance-upper-bound` |
| `RUSTQC_INNER_DISTANCE_STEP` | `--inner-distance-step` |
| `RUSTQC_TIN_SEED` | `--tin-seed` |
| `RUSTQC_SKIP_TIN` | `--skip-tin` |
| `RUSTQC_SKIP_READ_DUPLICATION` | `--skip-read-duplication` |
| `RUSTQC_SPLIT_BAM_BED` | `--split-bam-bed` |
| `RUSTQC_SPLIT_BAM_WRITE_BAMS` | `--split-bam-write-bams` |
| `RUSTQC_SKIP_GENE_BODY_COVERAGE` | `--skip-gene-body-coverage` |
| `RUSTQC_SKIP_READ_GC` | `--skip-read-gc` |
| `RUSTQC_SKIP_PRESEQ` | `--skip-preseq` |
| `RUSTQC_PRESEQ_SEED` | `--preseq-seed` |
| `RUSTQC_PRESEQ_MAX_EXTRAP` | `--preseq-max-extrap` |
| `RUSTQC_PRESEQ_STEP_SIZE` | `--preseq-step-size` |
| `RUSTQC_PRESEQ_N_BOOTSTRAPS` | `--preseq-n-bootstraps` |
| `RUSTQC_PRESEQ_SEG_LEN` | `--preseq-seg-len` |
| `RUSTQC_SKIP_BIGWIG` | `--skip-bigwig` |
| `RUSTQC_BIGWIG_TRACKS` | `--bigwig-tracks` |
| `RUSTQC_BIGWIG_SPLIT` | `--bigwig-split` |
| `RUSTQC_BIGWIG_DU` | `--bigwig-du` |
| `RUSTQC_BIGWIG_SCALE` | `--bigwig-scale` |
| `RUSTQC_BIGWIG_BGA` | `--bigwig-bga` |
| `RUSTQC_BIGWIG_READ_END` | `--bigwig-read-end` |
| `RUSTQC_BIGWIG_FRAGMENT_SIZE` | `--bigwig-fragment-size` |

## Full example

```yaml
rna:
  # Library settings
  stranded: unstranded # unstranded, forward, or reverse
  paired: true # Paired-end mode

  # Chromosome name remapping
  chromosome_prefix: "chr"
  chromosome_mapping:
    chrM: "MT"

  # CRAM input
  cram:
    decode_md: auto # auto, always, or never

  # Run only these tools (default: all; see "Tool selection")
  # tools: [samtools_stats, flagstat, idxstats]

  # Output settings
  sample_name: "MySample" # Override BAM-derived sample name for output filenames
  flat_output: false # Set to true to skip subdirectories (Qualimap still uses <sample>.qualimap/ with several inputs); CLI --flat-output[=BOOL]

  # dupRadar output toggles
  dupradar:
    dup_matrix: true
    intercept_slope: true
    density_scatter_plot: true
    boxplot: true
    expression_histogram: true
    multiqc_intercept: true
    multiqc_curve: true

  # featureCounts output toggles
  featurecounts:
    counts_file: true
    summary_file: true
    biotype_summary_file: true
    biotype_counts: true
    biotype_counts_mqc: true
    biotype_rrna_mqc: true
    biotype_attribute: "gene_biotype"

  # RSeQC tool toggles and settings
  bam_stat:
    enabled: true
  infer_experiment:
    enabled: true
    # sample_size: 200000 # unset: all reads
  read_duplication:
    enabled: true
  read_distribution:
    enabled: true
  junction_annotation:
    enabled: true
    min_intron: 50
  junction_saturation:
    enabled: true
    seed: 42
    min_coverage: 1
    percentile_floor: 5
    percentile_ceiling: 100
    percentile_step: 5
  inner_distance:
    enabled: true
    sample_size: 1000000
    lower_bound: -250
    upper_bound: 250
    step: 5

  # TIN (Transcript Integrity Number)
  tin:
    enabled: true
    seed: 12345
    sample_size: 100
    min_coverage: 10

  # Qualimap RNA-Seq QC
  qualimap:
    enabled: true

  # bigWig genome coverage tracks (bedtools genomecov, nf-core/rnaseq compatible)
  bigwig:
    enabled: true
    # tracks: [combined, forward, reverse] # Default: combined, plus forward/reverse if stranded
    split: true # -split
    du: true # -du
    scale: 1.0 # -scale
    bga: false # -bga
    # read_end: 5p # -5 (5p) or -3 (3p)
    # fragment_size: 200 # -fs

  # Library complexity (preseq lc_extrap)
  preseq:
    enabled: true
    max_extrap: 10000000000
    step_size: 1000000
    n_bootstraps: 100
    confidence_level: 0.95
    seed: 408
    max_terms: 100
    max_segment_length: 100000000
    defects: false

  # Samtools-compatible outputs
  flagstat:
    enabled: true
  idxstats:
    enabled: true
  samtools_stats:
    enabled: true
```

## Tool selection

`tools` lists the tools to run. Every other tool is off, and the `enabled`
toggles are ignored. The names are the section names used in this file, for
example `samtools_stats`, `read_gc` or `featurecounts`; see
[`--tools`](../../usage/cli-reference/#--tools-tools) for the full list and the
tools that need a GTF.

```yaml
rna:
  tools: [samtools_stats, flagstat, idxstats]
```

The CLI `--tools` flag replaces this list. `--skip-*` flags still remove tools
from it. A list from a lower-priority config file is replaced, not merged, by a
list in a higher-priority one.

## Library settings

### `stranded`

Library strandedness for strand-aware read counting:

| Value        | Meaning                                                 |
| ------------ | ------------------------------------------------------- |
| `unstranded` | Count reads on either strand                            |
| `forward`    | Forward stranded (read 1 maps to the transcript strand) |
| `reverse`    | Reverse stranded (read 2 maps to the transcript strand) |

**Default:** `unstranded`

This can also be set via the `-s` / `--stranded` CLI flag, which takes
precedence over the config file value.

### `paired`

Enable paired-end mode. When `true`, read pairs are counted as a single
fragment.

**Default:** `false` (single-end mode)

This can also be set via the `-p` / `--paired` CLI flag, which takes precedence
over the config file value: `--paired=false` turns off `paired: true` from the
config file.

```yaml
rna:
  stranded: reverse
  paired: true
```

## Output settings

### `sample_name`

Override the sample name used for output filenames. By default, the sample name
is derived from the BAM file stem (e.g., `sample.markdup.sorted.bam` produces
files named `sample.markdup.sorted.*`). When set, the provided name is used
instead.

**Default:** derived from BAM filename

This can also be set via the `--sample-name` CLI flag, which takes precedence
over the config file value. Can only be used with a single input file.

```yaml
rna:
  sample_name: "MySample"
```

## CRAM input

### `cram.decode_md`

```yaml
rna:
  cram:
    decode_md: auto # auto, always, or never (default: auto)
```

CRAM files do not normally store the `NM` and `MD` tags. htslib rebuilds them
from the reference while decoding, and RustQC does the same so that CRAM input
gives the same samtools `stats` mismatch count and split_bam BAMs as BAM input.
`auto` computes only what an enabled tool needs (`NM` for samtools `stats`, `NM`
and `MD` for split_bam `write_bams`) and nothing otherwise; `always` fills both
tags on every mapped record; `never` turns this off, so samtools `stats` reports
0 mismatches. Tags a record already has are kept. SAM and BAM input is not
affected. `--cram-decode-md` overrides this setting.

## Chromosome name mapping

When the chromosome names in your alignment file differ from those in the GTF,
RustQC can remap them automatically. Two mechanisms are available, and they can
be combined.

### `chromosome_prefix`

A string prefix to prepend to alignment file chromosome names before matching
against GTF names. Applied first, before explicit mapping lookups.

```yaml
rna:
  # Alignment has "1", "2", "X"; GTF has "chr1", "chr2", "chrX"
  chromosome_prefix: "chr"
```

### `chromosome_mapping`

An explicit mapping from GTF chromosome names (keys) to alignment file chromosome
names (values). Applied after the prefix, so explicit entries can override the
prefix for specific chromosomes.

Each alignment chromosome name may appear only once as a value. A mapping that
sends two GTF chromosomes to the same alignment chromosome is rejected when the
configuration is loaded.

```yaml
rna:
  # After adding "chr" prefix, override the mitochondrial chromosome
  chromosome_mapping:
    chrM: "MT"
```

A common use case is GENCODE GTFs (which use `chr1`, `chr2`, ...) with Ensembl
alignments (which use `1`, `2`, ...):

```yaml
rna:
  chromosome_prefix: "chr"
  chromosome_mapping:
    chrM: "MT"
```

## dupRadar output toggles

The `dupradar:` section controls which dupRadar output files are generated.
All outputs are **enabled by default**.

```yaml
rna:
  dupradar:
    dup_matrix: true # Duplication matrix TSV
    intercept_slope: true # Intercept/slope fit results
    density_scatter_plot: true # Density scatter plot (PNG + SVG)
    boxplot: true # Duplication rate boxplot (PNG + SVG)
    expression_histogram: true # Expression histogram (PNG + SVG)
    multiqc_intercept: true # MultiQC intercept file
    multiqc_curve: true # MultiQC fitted curve file
```

Set any field to `false` to skip generating that output:

```yaml
rna:
  dupradar:
    boxplot: false
    expression_histogram: false
```

## featureCounts output toggles

The `featurecounts:` section controls which featureCounts-compatible output files
are generated, plus the biotype attribute setting.

```yaml
rna:
  featurecounts:
    counts_file: true # featureCounts-compatible counts TSV
    summary_file: true # Gene-level assignment summary
    biotype_summary_file: true # Biotype-level assignment summary
    biotype_counts: true # Biotype counts TSV
    biotype_counts_mqc: true # Biotype counts MultiQC bargraph file
    biotype_rrna_mqc: true # Biotype rRNA percentage MultiQC file
    biotype_attribute: "gene_biotype" # GTF attribute for biotype grouping
    count_multi_mapping: false # featureCounts -M: count multi-mapping reads
    count_multi_overlapping: false # featureCounts -O: count reads for every overlapping feature
```

`count_multi_mapping` and `count_multi_overlapping` are also enabled by the
`--count-multi-mapping` / `--count-multi-overlapping` CLI flags. See
[Multi-mapping and multi-overlapping reads](../../rna/featurecounts/#multi-mapping-and-multi-overlapping-reads).

### `biotype_attribute`

The GTF attribute name used for biotype grouping. This controls how genes are
categorized in the biotype output files.

| GTF source | Typical attribute |
| ---------- | ----------------- |
| Ensembl    | `gene_biotype`    |
| GENCODE    | `gene_type`       |

**Default:** `"gene_biotype"`

This can also be set via the `--biotype-attribute` CLI flag, which takes
precedence over the config file value.

RustQC auto-detects the biotype attribute if the specified one is not found in
the GTF. If neither `gene_biotype` nor `gene_type` is present, a warning is
printed and biotype counting is skipped.

## RSeQC tool settings

Each RSeQC tool has an `enabled` toggle (default `true`) and
tool-specific parameter overrides. split_bam additionally needs a BED file. Disabling a tool here prevents it from
running even when annotation is provided. CLI flags take precedence over
config file values for all parameters.

### bam_stat

```yaml
rna:
  bam_stat:
    enabled: true # Set to false to skip bam_stat
```

No additional parameters. This tool does not require annotation.

### infer_experiment

```yaml
rna:
  infer_experiment:
    enabled: true
    sample_size: 200000 # Number of reads to sample (default: unset, all reads)
```

Requires annotation (`--gtf`). The `sample_size` can also be set via
`--infer-experiment-sample-size`.

### read_duplication

```yaml
rna:
  read_duplication:
    enabled: true # Set to false to skip read_duplication
```

No additional parameters. This tool does not require annotation.

> **CLI shortcut:** Use `--skip-read-duplication` to disable without a config file.

### read_distribution

```yaml
rna:
  read_distribution:
    enabled: true # Set to false to skip read_distribution
```

No additional parameters. Requires annotation (`--gtf`).

### junction_annotation

```yaml
rna:
  junction_annotation:
    enabled: true
    min_intron: 50 # Minimum intron length in bases (default: 50)
```

Requires annotation (`--gtf`). The `min_intron` can also be set via `--min-intron`.

### junction_saturation

```yaml
rna:
  junction_saturation:
    enabled: true
    seed: 42 # Seed for the sampling shuffle; reproducible, but not RSeQC's draws (default: 42)
    min_coverage: 1 # Minimum read count to consider a junction (default: 1)
    percentile_floor: 5 # Sampling start percentage (default: 5)
    percentile_ceiling: 100 # Sampling end percentage (default: 100)
    percentile_step: 5 # Sampling step size (default: 5)
```

Requires annotation (`--gtf`). These parameters can also be set via CLI flags:
`--junction-saturation-seed`, `--junction-saturation-min-coverage`,
`--junction-saturation-percentile-floor`, `--junction-saturation-percentile-ceiling`,
`--junction-saturation-percentile-step`.

### inner_distance

```yaml
rna:
  inner_distance:
    enabled: true
    sample_size: 1000000 # Number of reads to sample (default: 1000000)
    lower_bound: -250 # Histogram lower bound (default: -250)
    upper_bound: 250 # Histogram upper bound (default: 250)
    step: 5 # Histogram bin width (default: 5)
```

Requires annotation (`--gtf`). These parameters can also be set via CLI flags:
`--inner-distance-sample-size`, `--inner-distance-lower-bound`,
`--inner-distance-upper-bound`, `--inner-distance-step`.

### tin

```yaml
rna:
  tin:
    enabled: true
    seed: 12345 # No effect, accepted for compatibility (TIN output is deterministic)
    sample_size: 100 # Equally-spaced positions to sample per transcript (default: 100)
    min_coverage: 10 # Minimum read-start count to compute TIN (default: 10)
```

Requires annotation (`--gtf`). The TIN (Transcript Integrity Number)
measures transcript integrity via Shannon entropy of read coverage uniformity.
TIN output is deterministic and does not depend on `seed`; the key and `--tin-seed`
are accepted only so existing configurations keep working.

> **CLI shortcut:** Use `--skip-tin` to disable without a config file.

### split_bam

```yaml
rna:
  split_bam:
    enabled: true # Run when a BED file is set (default: true)
    bed: /refs/hg38_rRNA.bed # BED12 of regions, plain or .gz (default: none, tool off)
    write_bams: false # Also write .in/.ex/.junk BAMs, one extra pass (default: false)
```

Reimplements RSeQC `split_bam.py`, typically for rRNA quantification. Nothing
runs unless `bed` is set. `--split-bam-bed` overrides `bed` and enables the tool
even if `enabled: false`; `--split-bam-write-bams` sets `write_bams`. BED
chromosome names are matched case-insensitively against the alignment file's
reference names; `chromosome_prefix` / `chromosome_mapping` do not apply. See
[split_bam](../../rna/rseqc/#split_bam).

### gene_body_coverage

```yaml
rna:
  gene_body_coverage:
    enabled: true # Set to false to skip gene body coverage profiling
```

Requires annotation (`--gtf`). Profiles read coverage along the gene body from
5' to 3' in 100 percentile bins, matching RSeQC's `geneBody_coverage.py`.

> **CLI shortcut:** Use `--skip-gene-body-coverage` to disable without a config file.

### read_gc

```yaml
rna:
  read_gc:
    enabled: true # Set to false to skip the read GC distribution
```

GC-content distribution of mapped reads, matching RSeQC's `read_GC.py`. Uses the
`--mapq` cutoff.

> **CLI shortcut:** Use `--skip-read-gc` to disable without a config file.

## qualimap

```yaml
rna:
  qualimap:
    enabled: true # Set to false to skip Qualimap RNA-Seq QC analysis
```

Requires annotation (`--gtf` only). Runs the Qualimap RNA-Seq QC analysis:
gene body coverage profiling (100 percentile bins, 5' to 3'), 5'/3' bias metrics,
read origin classification (exonic/intronic/intergenic), strand-specificity
estimation, and splice junction motif counting. Produces Qualimap-compatible
output files parseable by MultiQC.

## bigwig

```yaml
rna:
  bigwig:
    enabled: true # Set to false to skip bigWig coverage tracks
    tracks: [combined, forward, reverse] # Default: combined, plus forward/reverse if stranded
    split: true # bedtools genomecov -split
    du: true # -du (strand tracks only)
    scale: 1.0 # -scale
    bga: false # -bga: write zero-coverage spans
    read_end: 5p # -5 (5p) or -3 (3p); unset by default
    fragment_size: 200 # -fs; unset by default
```

Writes genome-wide bigWig coverage tracks to the `bigwig/` subdirectory, the
same as `bedtools genomecov` followed by `bedClip` and `bedGraphToBigWig`. The
defaults give the files that nf-core/rnaseq publishes:

- `{sample}.bigWig`: all reads (`-split -bg`)
- `{sample}.forward.bigWig` and `{sample}.reverse.bigWig`, for stranded
  libraries only: `-split -du -strand +/- -bg`, with the `+`/`-` filters
  swapped for reverse-stranded libraries

| Key | Default | bedtools | Description |
|-----|---------|----------|-------------|
| `enabled` | `true` | | Write the tracks. CLI: `--skip-bigwig` |
| `tracks` | see description | `-strand` | List of `combined`, `forward`, `reverse`. Unset: `combined`, plus `forward` and `reverse` for stranded libraries. CLI: `--bigwig-tracks` |
| `split` | `true` | `-split` | Split reads at `N` CIGAR operations. CLI: `--bigwig-split[=BOOL]` |
| `du` | `true` | `-du` | Use the opposite strand for read 2 of a pair with a mapped mate, for the strand tracks. CLI: `--bigwig-du[=BOOL]` |
| `scale` | `1.0` | `-scale` | Multiply each depth by this factor. CLI: `--bigwig-scale` |
| `bga` | `false` | `-bga` | Also write zero-coverage spans (as `0`, not as gaps). CLI: `--bigwig-bga[=BOOL]` |
| `read_end` | unset | `-5` / `-3` | Count only the 5' (`5p`) or 3' (`3p`) base of each read. CLI: `--bigwig-read-end` |
| `fragment_size` | unset | `-fs` | Extend each read to this length from its 5' end. CLI: `--bigwig-fragment-size` |

No GTF annotation is used for the coverage, but `--gtf` is still required by
`rustqc rna`. See [bigWig Coverage Tracks](../../rna/bigwig/) for the exact
bedtools command for each file, the read filters, and how to reproduce the
nf-core/rnaseq files.

## preseq

```yaml
rna:
  preseq:
    enabled: true
    max_extrap: 10000000000 # Maximum extrapolation depth (default: 1e10)
    step_size: 1000000 # Step size between extrapolation points (default: 1e6)
    n_bootstraps: 100 # Bootstrap replicates for confidence intervals; 0 = no CIs (default: 100)
    confidence_level: 0.95 # CI confidence level (default: 0.95)
    seed: 408 # Random seed for reproducibility, 0 to 4294967295 (default: 408, matching upstream preseq)
    max_terms: 100 # Maximum terms in power series (default: 100)
    max_segment_length: 100000000 # Max merged PE fragment length in bp (default: 1e8)
    defects: false # Skip the stability tests, like preseq -D (default: false)
```

Only needs BAM fragment info (no annotation required). The `max_extrap`,
`step_size`, `n_bootstraps`, `seed`, and `max_segment_length` can also be set via CLI
flags (`--preseq-max-extrap`, `--preseq-step-size`, `--preseq-n-bootstraps`,
`--preseq-seed`, `--preseq-seg-len`). Use `--skip-preseq` to disable entirely.

## samtools

### flagstat / idxstats / samtools_stats

```yaml
rna:
  flagstat:
    enabled: true # samtools flagstat-compatible output
  idxstats:
    enabled: true # samtools idxstats-compatible output
  samtools_stats:
    enabled: true # samtools stats compatible output (full format including all histogram sections)
```

These produce samtools-compatible output files in the `samtools/` subdirectory.
They share the same BAM statistics accumulator as `bam_stat` -- enabling any of
them ensures the statistics are collected.
