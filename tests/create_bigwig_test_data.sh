#!/usr/bin/env bash
# Regenerate the bigWig parity fixture: bedtools genomecov's combined track
# (nf-core/rnaseq's `-split -bg`) for data/test.bam.
#
# Output:
#   expected/bigwig/test.bedGraph
#
# Requires bedtools 2.31.1 on PATH.
set -euo pipefail
cd "$(dirname "$0")"

mkdir -p expected/bigwig
bedtools genomecov -ibam data/test.bam -split -bg > expected/bigwig/test.bedGraph
