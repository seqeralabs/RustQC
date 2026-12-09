#!/usr/bin/env bash
# Regenerate the Qualimap SA-tag fixture (#240) and its Qualimap 2.3 reference output.
#
# Inputs (hand-designed, checked in):
#   data/qualimap_sa/qualimap_sa.sam - proper pairs, two of them chimeric (SA tag plus a
#                                      supplementary record sorting before or after the pair)
#   data/qualimap_sa/genes.gtf       - two genes on chr1
#
# Outputs:
#   data/qualimap_sa/qualimap_sa.bam(.bai)       - coordinate-sorted, indexed fixture
#   expected/qualimap_sa/rnaseq_qc_results.txt   - Qualimap 2.3 `rnaseq -pe` report
#
# Requires samtools and Qualimap 2.3 on PATH (e.g. quay.io/biocontainers/qualimap:2.3--hdfd78af_0).
set -euo pipefail
cd "$(dirname "$0")"

samtools sort --no-PG -o data/qualimap_sa/qualimap_sa.bam data/qualimap_sa/qualimap_sa.sam
samtools index data/qualimap_sa/qualimap_sa.bam

out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
qualimap rnaseq -pe \
    -bam data/qualimap_sa/qualimap_sa.bam \
    -gtf data/qualimap_sa/genes.gtf \
    -outdir "$out" >"$out/qualimap.log" 2>&1 || { cat "$out/qualimap.log"; exit 1; }
mkdir -p expected/qualimap_sa
cp "$out/rnaseq_qc_results.txt" expected/qualimap_sa/rnaseq_qc_results.txt
