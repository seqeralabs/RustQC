<h1 align="center">
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/seqeralabs/RustQC/main/docs/public/RustQC-logo-darkbg.svg">
  <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/seqeralabs/RustQC/main/docs/public/RustQC-logo.svg">
  <img width="500" src="https://raw.githubusercontent.com/seqeralabs/RustQC/main/docs/public/RustQC-logo.svg" alt="RustQC">
</picture>
</h1>

<h4 align="center">Fast genomics quality control tools for sequencing data, written in Rust.</h4>

<p align="center">
  <a href="https://github.com/seqeralabs/RustQC/actions/workflows/ci.yml"><img src="https://github.com/seqeralabs/RustQC/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="https://github.com/seqeralabs/RustQC/blob/main/LICENSE"><img src="https://img.shields.io/badge/license-GPLv3+-blue" alt="License"></a>
  <a href="https://rewrites.bio"><img src="https://rewrites.bio/badges/rewrites-bio.svg" alt="rewrites.bio - Follows best practice principles for rewriting bioinformatics tools with AI"></a>
</p>

<p align="center">
  <a href="https://seqeralabs.github.io/RustQC/">Documentation</a> &bull;
  <a href="https://seqeralabs.github.io/RustQC/getting-started/quickstart/">Quickstart</a> &bull;
  <a href="https://seqeralabs.github.io/RustQC/usage/accuracy/">Output accuracy</a> &bull;
  <a href="https://github.com/seqeralabs/RustQC/releases">Releases</a>
</p>

---

**RustQC** is a suite of fast QC tools for sequencing data, compiled to a single static binary with no runtime dependencies.

<p align="center">
<picture>
   <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/seqeralabs/RustQC/main/docs/public/benchmarks/benchmark_dark.png">
   <img src="https://raw.githubusercontent.com/seqeralabs/RustQC/main/docs/public/benchmarks/benchmark_light.png" alt="Benchmark: RustQC 5m 34s vs traditional tools 11h 16m sequential (dupRadar + featureCounts + 10 RSeQC tools incl. TIN + preseq + samtools + Qualimap + bigWig)" width="600">
</picture>
</p>

<p align="center"><em>Run time for a large paired-end RNA-seq BAM (201.6M alignments) on AWS, RustQC 1.0 with 8 threads against the traditional tools run one after another. See <a href="https://seqeralabs.github.io/RustQC/rna/benchmark-details/">benchmark details</a>.</em></p>

It currently includes:

- `rustqc rna` is a single-command RNA-Seq QC tool that runs all QC analyses in one pass. Designed to slot into the [nf-core/rnaseq pipeline](https://nf-co.re/rnaseq/), but works anywhere:

| Tool                | Reimplements                                                                            | Description                                                           |
| ------------------- | --------------------------------------------------------------------------------------- | --------------------------------------------------------------------- |
| dupRadar            | [dupRadar](https://github.com/ssayols/dupRadar)                                         | PCR duplicate rate vs. expression analysis with density scatter plots |
| featureCounts       | [featureCounts](http://subread.sourceforge.net/)                                        | Gene-level read counting with biotype summaries                       |
| bam_stat            | [RSeQC](https://rseqc.sourceforge.net/#bam-stat-py) `bam_stat.py`                       | Basic alignment statistics                                            |
| infer_experiment    | [RSeQC](https://rseqc.sourceforge.net/#infer-experiment-py) `infer_experiment.py`       | Library strandedness inference                                        |
| read_duplication    | [RSeQC](https://rseqc.sourceforge.net/#read-duplication-py) `read_duplication.py`       | Position- and sequence-based duplication histograms                   |
| read_distribution   | [RSeQC](https://rseqc.sourceforge.net/#read-distribution-py) `read_distribution.py`     | Read distribution across genomic features                             |
| junction_annotation | [RSeQC](https://rseqc.sourceforge.net/#junction-annotation-py) `junction_annotation.py` | Splice junction classification                                        |
| junction_saturation | [RSeQC](https://rseqc.sourceforge.net/#junction-saturation-py) `junction_saturation.py` | Splice junction saturation analysis                                   |
| inner_distance      | [RSeQC](https://rseqc.sourceforge.net/#inner-distance-py) `inner_distance.py`           | Paired-end inner distance distribution                                |
| TIN                 | [RSeQC](https://rseqc.sourceforge.net/#tin-py) `tin.py`                                 | Transcript Integrity Number                                           |
| split_bam           | [RSeQC](https://rseqc.sourceforge.net/#split-bam-py) `split_bam.py`                     | BED-region (e.g. rRNA) read classification, needs `--split-bam-bed`   |
| geneBody_coverage   | [RSeQC](https://rseqc.sourceforge.net/#genebody-coverage-py) `geneBody_coverage.py`     | 5'→3' coverage in 100 percentile bins                                 |
| read_GC             | [RSeQC](https://rseqc.sourceforge.net/#read-gc-py) `read_GC.py`                         | GC content distribution of mapped reads                               |
| preseq              | [preseq](http://smithlabresearch.org/software/preseq/) `lc_extrap`                      | Library complexity extrapolation                                      |
| Qualimap rnaseq     | [Qualimap](http://qualimap.conesalab.org/) `rnaseq`                                     | Gene body coverage, read origin, strand specificity                   |
| bigWig              | [bedtools](https://github.com/arq5x/bedtools2) `genomecov` + UCSC `bedGraphToBigWig`     | Genome coverage tracks; by default the nf-core/rnaseq set             |
| flagstat            | [samtools](http://www.htslib.org/) `flagstat`                                           | Alignment flag summary                                                |
| idxstats            | [samtools](http://www.htslib.org/) `idxstats`                                           | Per-chromosome read counts                                            |
| stats               | [samtools](http://www.htslib.org/) `stats`                                              | Full samtools stats output including all histogram sections           |

Most outputs are format- and numerically identical to the upstream tools, and compatible with [MultiQC](https://multiqc.info/) for reporting. bigWig coverage matches [bedtools](https://github.com/arq5x/bedtools2) `genomecov` exactly; the `.bigWig` files have the same layout and zoom levels as UCSC `bedGraphToBigWig` output (see [bigWig docs](https://seqeralabs.github.io/RustQC/rna/bigwig/)).

## Quick start

```bash
# Install (Linux x86_64 example -- see docs for all platforms)
curl -fsSL https://github.com/seqeralabs/RustQC/releases/latest/download/rustqc-linux-x86_64.tar.gz | tar xz --strip-components=1
sudo mv ./rustqc /usr/local/bin/

# Run RNA-Seq QC
rustqc rna sample.markdup.bam --gtf genes.gtf --paired --outdir results/

# Run only some tools (these need no GTF)
rustqc rna sample.markdup.bam --tools samtools_stats,flagstat,idxstats --outdir results/
```

```bash
# Or use Docker
docker run --rm -v "$PWD":/data ghcr.io/seqeralabs/rustqc:latest \
  rustqc rna /data/sample.markdup.bam --gtf /data/genes.gtf --outdir /data/results
```

```bash
# Or install from crates.io
cargo install rustqc
```

See the [documentation](https://seqeralabs.github.io/RustQC/) for full usage details, configuration options, output file descriptions, and benchmark results.

## Use as a Rust library

The crate is also published as a library, so the QC analysis modules (GTF parsing, dupRadar, featureCounts, RSeQC, Qualimap, bigWig, preseq, samtools-style outputs) can be embedded into other Rust programs:

```toml
[dependencies]
rustqc = "0.2"
```

See the [library guide](https://seqeralabs.github.io/RustQC/usage/library/) and the full API reference on [docs.rs/rustqc](https://docs.rs/rustqc).

## AI & Provenance

RustQC was developed with substantial assistance from AI coding agents (primarily [Claude](https://claude.ai/)), using the upstream tool source code as reference. Correctness is validated by comparing output against the original tools on real sequencing data, not by manual code review alone. See the [AI & Provenance](https://seqeralabs.github.io/RustQC/about/ai-statement/) documentation for full details, including known validation gaps.

## License

This project is licensed under the GNU General Public License v3.0 or later. See [LICENSE](LICENSE) for details.
