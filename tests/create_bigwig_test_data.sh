#!/usr/bin/env bash
# Regenerate the bigWig parity fixtures: real bedtools genomecov output for
# each option RustQC exposes, on two BAMs.
#
# Inputs (checked in):
#   data/test.bam          - single-end, forward-strand reads
#   data/bigwig_edge.sam   - hand-designed records for every strand, flag and
#                            CIGAR case genomecov treats differently (read 1/2
#                            with mate mapped/unmapped, N and D, a read past the
#                            contig end, secondary/dup/QC-fail/supplementary)
#
# Outputs:
#   data/bigwig_edge.bam(.bai)
#   expected/bigwig/<bam>.<case>.bedGraph, cases below
#
# Requires bedtools 2.31.1 and samtools on PATH, for example
# community.wave.seqera.io/library/bedtools_samtools:650829d3c536249b
set -euo pipefail
cd "$(dirname "$0")"

samtools view --no-PG -b -o data/bigwig_edge.bam data/bigwig_edge.sam
samtools index data/bigwig_edge.bam

mkdir -p expected/bigwig
rm -f expected/bigwig/*.bedGraph
gc() {
    local bam=$1 case=$2
    shift 2
    bedtools genomecov -ibam "data/$bam.bam" "$@" > "expected/bigwig/$bam.$case.bedGraph"
}
for bam in test bigwig_edge; do
    gc "$bam" combined -split -bg
    gc "$bam" plus -split -du -strand + -bg
    gc "$bam" minus -split -du -strand - -bg
    gc "$bam" bga -split -bga
    gc "$bam" scale -split -bg -scale 0.37
    gc "$bam" 5p -bg -5
    gc "$bam" 3p -bg -3
    gc "$bam" fs25 -split -bg -fs 25
done
gc bigwig_edge nosplit -bg
gc bigwig_edge nodu.minus -split -strand - -bg
