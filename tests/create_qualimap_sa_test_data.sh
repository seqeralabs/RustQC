#!/usr/bin/env bash
# Regenerate the Qualimap read-name grouping fixtures and their Qualimap 2.3 reference output.
#
# Inputs (hand-designed, checked in), for each fixture in data/<fixture>/:
#   qualimap_sa (#240) - proper pairs, two of them chimeric (SA tag plus a supplementary
#                        record sorting before or after the pair)
#   qualimap_nh (#276) - proper pairs without NH tags, two with secondary records sorting
#                        before or after the pair, on both chromosomes
#   <fixture>.sam, genes.gtf
#
# Outputs:
#   data/<fixture>/<fixture>.bam(.bai)       - coordinate-sorted, indexed fixture
#   expected/<fixture>/rnaseq_qc_results.txt - Qualimap 2.3 `rnaseq -pe` report
#
# Requires samtools and Qualimap 2.3 on PATH (e.g. quay.io/biocontainers/qualimap:2.3--hdfd78af_0).
set -euo pipefail
cd "$(dirname "$0")"

out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for fixture in qualimap_sa qualimap_nh; do
    samtools sort --no-PG -o "data/$fixture/$fixture.bam" "data/$fixture/$fixture.sam"
    samtools index "data/$fixture/$fixture.bam"

    qualimap rnaseq -pe \
        -bam "data/$fixture/$fixture.bam" \
        -gtf "data/$fixture/genes.gtf" \
        -outdir "$out/$fixture" >"$out/$fixture.log" 2>&1 || { cat "$out/$fixture.log"; exit 1; }
    mkdir -p "expected/$fixture"
    cp "$out/$fixture/rnaseq_qc_results.txt" "expected/$fixture/rnaseq_qc_results.txt"
done
