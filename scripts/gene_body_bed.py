#!/usr/bin/env python3
"""Write a BED12 of the transcripts RustQC's geneBody_coverage profiles, for RSeQC.

RustQC takes one transcript per gene from the GTF, the one with the most exonic
bases (the last one on ties, like Rust's `max_by_key`), and skips those under
100 bp. Given this BED, `geneBody_coverage.py` profiles the same transcripts, so
the docs can show its plot next to RustQC's.

    python3 scripts/gene_body_bed.py genes.gtf representative.bed
"""

import gzip
import re
import sys

GENE_ID = re.compile(r'gene_id "([^"]+)"')
TRANSCRIPT_ID = re.compile(r'transcript_id "([^"]+)"')


def main(gtf, bed):
    with open(gtf, "rb") as fh:
        gzipped = fh.read(2) == b"\x1f\x8b"
    genes = {}
    with (gzip.open if gzipped else open)(gtf, "rt") as fh:
        for line in fh:
            if "\texon\t" not in line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t", 8)
            if len(fields) < 9 or fields[2] != "exon":
                continue
            gene = GENE_ID.search(fields[8]).group(1)
            tx = TRANSCRIPT_ID.search(fields[8]).group(1)
            entry = genes.setdefault(gene, {}).setdefault(tx, {"chrom": fields[0], "strand": fields[6], "exons": []})
            entry["exons"].append((int(fields[3]), int(fields[4])))

    with open(bed, "w") as out:
        for transcripts in genes.values():
            best = None
            for tx, entry in transcripts.items():
                length = sum(end - start + 1 for start, end in entry["exons"])
                if best is None or length >= best[0]:
                    best = (length, tx, entry)
            length, tx, entry = best
            if length < 100:
                continue
            exons = sorted(entry["exons"])
            start, end = exons[0][0] - 1, exons[-1][1]
            sizes = ",".join(str(e - s + 1) for s, e in exons)
            offsets = ",".join(str(s - 1 - start) for s, _ in exons)
            out.write(f"{entry['chrom']}\t{start}\t{end}\t{tx}\t0\t{entry['strand']}\t{start}\t{end}\t0\t{len(exons)}\t{sizes}\t{offsets}\n")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
