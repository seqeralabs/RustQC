#!/usr/bin/env bash
# Regenerate the gene body pileup parity fixture and its RSeQC reference outputs.
#
# Inputs (checked in):
#   data/gene_body_pileup/make_fixture.py - writes the SAM records, GTF and BED12
#
# Outputs:
#   data/gene_body_pileup/gene_body_pileup.{bam,bam.bai,gtf,bed}
#   expected/rseqc/gene_body_pileup/gene_body_pileup.geneBodyCoverage.txt
#   expected/rseqc/gene_body_pileup/gene_body_pileup.{tin.xls,summary.txt}
#
# Requires python3, samtools and RSeQC 5.0.4 (geneBody_coverage.py, tin.py,
# with pysam 0.24.1) on PATH.
set -euo pipefail
cd "$(dirname "$0")"

data=data/gene_body_pileup
python3 "$data/make_fixture.py" "$data"
samtools sort --no-PG -o "$data/gene_body_pileup.bam" "$data/gene_body_pileup.sam"
samtools index "$data/gene_body_pileup.bam"
rm "$data/gene_body_pileup.sam"

out=expected/rseqc/gene_body_pileup
mkdir -p "$out"
cd "$out"
bam=../../../$data/gene_body_pileup.bam
bed=../../../$data/gene_body_pileup.bed
geneBody_coverage.py -i "$bam" -r "$bed" -o gene_body_pileup
tin.py -i "$bam" -r "$bed"
# Keep the tables only (not the R script, plot or log).
rm -f gene_body_pileup.geneBodyCoverage.r gene_body_pileup.geneBodyCoverage.curves.pdf log.txt
