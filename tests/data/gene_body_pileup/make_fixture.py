#!/usr/bin/env python3
"""Write the gene body pileup fixture: SAM records, GTF and the matching BED12.

The reads exercise what pysam's pileup() does differently from counting every
aligned base, with its defaults as RSeQC's geneBody_coverage.py and tin.py use
them: bases below quality 13 are not counted, overlapping proper-pair mates are
counted once (htslib's tweak_overlap_quality), orphans and flagged reads are
skipped, and no more than 8000 reads pile up at a position.

Usage: python3 make_fixture.py OUTDIR
Only the standard library is used, and the output is the same on every run.
"""
import random
import sys
from pathlib import Path

CHROMS = [("chr1", 20000), ("chr2", 10000)]

# One transcript per gene, so RustQC's representative transcript is the one
# RSeQC profiles. Exons are 1-based inclusive.
GENES = [
    ("G_SPLICED", "chr1", "+", [(1001, 1600), (2001, 2400)]),
    ("G_MINUS", "chr1", "-", [(4001, 4500)]),
    ("G_DEEP", "chr1", "+", [(6001, 6800)]),
    ("G_CHR2", "chr2", "+", [(1001, 1400), (2001, 2300)]),
    # No reads: no pileup column at any of its positions, so every bin of the
    # profile is a float in geneBody_coverage.py's output, as on real data.
    ("G_EMPTY", "chr2", "+", [(5001, 5300)]),
]

rng = random.Random(235)
records = []


def rec(name, flag, chrom, pos, cigar, seq, qual, mchrom="=", mpos=0, tlen=0, mapq=60):
    records.append([name, flag, chrom, pos, mapq, cigar, mchrom, mpos, tlen, seq, qual])


def q(values):
    return "".join(chr(v + 33) for v in values)


def bases(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def pair(name, chrom, pos1, cigar1, seq1, qual1, pos2, cigar2, seq2, qual2,
         flags=(99, 147), tlen=None):
    if tlen is None:
        tlen = pos2 + ref_len(cigar2) - pos1
    rec(name, flags[0], chrom, pos1, cigar1, seq1, q(qual1), "=", pos2, tlen)
    rec(name, flags[1], chrom, pos2, cigar2, seq2, q(qual2), "=", pos1, -tlen)


def ref_len(cigar):
    n, total = "", 0
    for c in cigar:
        if c.isdigit():
            n += c
        else:
            if c in "MDN=X":
                total += int(n)
            n = ""
    return total


# --- Hand-made cases on G_SPLICED (chr1:1001-1600,2001-2400, + strand) ------
# Two 50M mates overlapping by 30 bases, with the qualities and bases below.
s = bases(70)
pair("ovl_match_q30", "chr1", 1101, "50M", s[:50], [30] * 50, 1121, "50M", s[20:], [30] * 50)
s = bases(70)
pair("ovl_match_q10", "chr1", 1111, "50M", s[:50], [10] * 50, 1131, "50M", s[20:], [10] * 50)
s = bases(70)
pair("ovl_match_q6", "chr1", 1121, "50M", s[:50], [6] * 50, 1141, "50M", s[20:], [6] * 50)
s = bases(70)
mism = "".join({"A": "C", "C": "G", "G": "T", "T": "A"}[b] for b in s[20:50]) + s[50:]
pair("ovl_mismatch_q20_q15", "chr1", 1131, "50M", s[:50], [20] * 50, 1151, "50M", mism, [15] * 50)
s = bases(70)
mism = "".join({"A": "C", "C": "G", "G": "T", "T": "A"}[b] for b in s[20:50]) + s[50:]
pair("ovl_mismatch_q16_q16", "chr1", 1141, "50M", s[:50], [16] * 50, 1161, "50M", mism, [16] * 50)
# Low-quality single read, orphans, duplicates, QC-fail and secondary reads.
rec("single_q5", 0, "chr1", 1151, "50M", bases(50), q([5] * 50))
rec("single_mixed_q", 16, "chr1", 1161, "50M", bases(50), q([12, 13] * 25))
s = bases(70)
pair("orphan", "chr1", 1171, "50M", s[:50], [30] * 50, 1191, "50M", s[20:], [30] * 50, flags=(97, 145))
s = bases(70)
pair("dup_pair", "chr1", 1181, "50M", s[:50], [30] * 50, 1201, "50M", s[20:], [30] * 50, flags=(1123, 1171))
rec("qcfail", 512, "chr1", 1191, "50M", bases(50), q([30] * 50))
rec("secondary", 256, "chr1", 1201, "50M", bases(50), q([30] * 50))
rec("mate_unmapped", 73, "chr1", 1211, "50M", bases(50), q([30] * 50), "=", 1211, 0)
rec("mate_unmapped", 133, "chr1", 1211, "*", bases(50), q([30] * 50), "=", 1211, 0)
# Reads without base qualities (`*`): htslib sees 0xFF and counts them.
rec("no_quals", 0, "chr1", 1221, "50M", bases(50), "*")
s = bases(70)
rec("ovl_no_quals", 99, "chr1", 1231, "50M", s[:50], "*", "=", 1251, 70)
rec("ovl_no_quals", 147, "chr1", 1251, "50M", s[20:], "*", "=", 1231, -70)
# Overlap across a deletion in the first mate, and across an intron (N) where
# htslib leaves the first base after the skip untouched.
s = bases(80)
pair("ovl_deletion", "chr1", 1301, "20M5D30M", s[:50], [30] * 50, 1311, "50M", s[10:60], [30] * 50)
s = bases(80)
pair("ovl_intron", "chr1", 1571, "30M400N20M", s[:50], [30] * 50, 2001, "50M", s[30:80], [30] * 50)
# A read name with three records near the transcript's 5' end. geneBody's
# pileup region starts at the first percentile position (chr1:1011), so it
# never sees the 10M read; tin.py's region starts at the transcript start and
# does. With the 10M read in the overlap hash, the supplementary record pairs
# with it and the two overlapping records later are both counted; without it,
# the supplementary record and the mate are de-duplicated.
s = bases(80)
rec("three_records", 99, "chr1", 1001, "10M", s[:10], q([30] * 10), "=", 1031, 0)
rec("three_records", 2147, "chr1", 1021, "30M", s[20:50], q([30] * 30), "=", 1031, 0)
rec("three_records", 147, "chr1", 1031, "50M", s[30:80], q([30] * 50), "=", 1001, 0)

# --- G_DEEP (chr1:6001-6800): more than max_depth reads start at chr1:6301 --
for i in range(8100):
    rec(f"deep{i:05d}", 0, "chr1", 6301, "50M", "A" * 50, q([30] * 50))
s = "A" * 70
pair("deep_pair", "chr1", 6301, "50M", s[:50], [30] * 50, 6321, "50M", s[20:], [30] * 50)


# --- Random fragments over every gene ---------------------------------------
def random_quals(n):
    # About one base in five below Q13, in runs as on real reads.
    out, low = [], False
    for _ in range(n):
        if rng.random() < 0.1:
            low = not low
        out.append(rng.randint(2, 12) if low else rng.randint(13, 41))
    return out


def genome_cigar(exons, tx_offset, length):
    """Map `length` transcript bases from `tx_offset` onto the genome."""
    pos, cigar, left, off = None, [], length, tx_offset
    for i, (st, en) in enumerate(exons):
        size = en - st + 1
        if off >= size:
            off -= size
            continue
        if pos is None:
            pos = st + off
        else:
            cigar.append(f"{st - prev_end - 1}N")
        take = min(left, size - off)
        cigar.append(f"{take}M")
        left -= take
        prev_end = st + off + take - 1
        off = 0
        if left == 0:
            break
    return pos, "".join(cigar), left == 0


def with_indel(cigar, length):
    """Sometimes put a small deletion or insertion inside a plain M run."""
    r = rng.random()
    if "N" in cigar or length < 30 or r > 0.15:
        return cigar, length
    cut = rng.randint(10, length - 10)
    if r < 0.08:
        return f"{cut}M{rng.randint(1, 3)}D{length - cut}M", length
    ins = rng.randint(1, 3)
    return f"{cut}M{ins}I{length - cut - ins}M", length


def add_fragments(gene, n):
    _, chrom, _, exons = gene
    tx_len = sum(e - s + 1 for s, e in exons)
    for k in range(n):
        name = f"{gene[0].lower()}_{k:04d}"
        flen = rng.randint(60, 260)
        rlen = rng.choice([50, 75])
        if flen < rlen:
            rlen = flen
        start = rng.randint(-20, tx_len - flen + 20)
        start = max(0, min(start, tx_len - flen))
        frag = bases(flen)
        pos1, c1, ok1 = genome_cigar(exons, start, rlen)
        pos2, c2, ok2 = genome_cigar(exons, start + flen - rlen, rlen)
        if not (ok1 and ok2):
            continue
        c1, _ = with_indel(c1, rlen)
        c2, _ = with_indel(c2, rlen)
        seq1 = frag[:rlen]
        seq2 = list(frag[flen - rlen:])
        for i in range(rlen):  # sequencing errors in mate 2
            if rng.random() < 0.03:
                seq2[i] = rng.choice("ACGT")
        seq2 = "".join(seq2)
        kind = rng.random()
        flags = (99, 147) if rng.random() < 0.5 else (163, 83)
        if kind < 0.05:
            flags = (flags[0] & ~2, flags[1] & ~2)  # orphan pair
        elif kind < 0.10:
            flags = (flags[0] | 1024, flags[1] | 1024)
        elif kind < 0.12:
            flags = (flags[0] | 512, flags[1])
        elif kind < 0.14:
            flags = (flags[0] | 256, flags[1] | 256)
        if kind > 0.97:  # single-end read
            rec(name, 0 if rng.random() < 0.5 else 16, chrom, pos1, c1, seq1, q(random_quals(rlen)))
            continue
        pair(name, chrom, pos1, c1, seq1, random_quals(rlen), pos2, c2, seq2, random_quals(rlen),
             flags=flags)


for gene, n in zip(GENES[:4], [150, 80, 50, 100]):
    add_fragments(gene, n)


# --- Write -------------------------------------------------------------------
def main(outdir):
    out = Path(outdir)
    chrom_order = {c: i for i, (c, _) in enumerate(CHROMS)}
    # Coordinate order, forward before reverse at the same position (as
    # samtools sort), otherwise in the order written above.
    keyed = sorted(
        enumerate(records),
        key=lambda ir: (chrom_order[ir[1][2]], ir[1][3], (ir[1][1] & 16) != 0, ir[0]),
    )
    with open(out / "gene_body_pileup.sam", "w") as f:
        f.write("@HD\tVN:1.6\tSO:coordinate\n")
        for c, n in CHROMS:
            f.write(f"@SQ\tSN:{c}\tLN:{n}\n")
        for _, r in keyed:
            f.write("\t".join(str(v) for v in r) + "\n")

    with open(out / "gene_body_pileup.gtf", "w") as gtf, open(out / "gene_body_pileup.bed", "w") as bed:
        for gene_id, chrom, strand, exons in GENES:
            tx = f"{gene_id}_T1"
            st, en = exons[0][0], exons[-1][1]
            attrs = f'gene_id "{gene_id}"; transcript_id "{tx}";'
            gtf.write(f"{chrom}\ttest\tgene\t{st}\t{en}\t.\t{strand}\t.\tgene_id \"{gene_id}\";\n")
            gtf.write(f"{chrom}\ttest\ttranscript\t{st}\t{en}\t.\t{strand}\t.\t{attrs}\n")
            for i, (es, ee) in enumerate(exons, 1):
                gtf.write(f"{chrom}\ttest\texon\t{es}\t{ee}\t.\t{strand}\t.\t{attrs} exon_number \"{i}\";\n")
            sizes = ",".join(str(e - s + 1) for s, e in exons) + ","
            starts = ",".join(str(s - st) for s, _ in exons) + ","
            bed.write(f"{chrom}\t{st - 1}\t{en}\t{tx}\t0\t{strand}\t{st - 1}\t{en}\t0\t{len(exons)}\t{sizes}\t{starts}\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent)
