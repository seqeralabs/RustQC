#!/usr/bin/env python3
"""Compare RustQC's outputs with the upstream tools' from a benchmark_all.py results folder.

For each output it reports whether the files are byte-identical, hold the same
data (only text such as a sample name, a path or a comment differs, or only the
row order), or how far the numbers are apart. The docs' accuracy claims
(usage/accuracy.mdx and the tool pages) should agree with this report.

    python3 scripts/compare_outputs.py rustqc-benchmark-results/ [--label 1.0.0]
"""

import argparse
import json
import re
from collections import Counter
from pathlib import Path

# (tool, upstream step, upstream file, RustQC file); {u} is the upstream file prefix,
# {r} the RustQC file stem.
PAIRS = [
    ("samtools flagstat", "samtools_flagstat", "{u}.flagstat", "samtools/{r}.flagstat"),
    ("samtools idxstats", "samtools_idxstats", "{u}.idxstats", "samtools/{r}.idxstats"),
    ("samtools stats", "samtools_stats", "{u}.stats", "samtools/{r}.stats"),
    ("featureCounts (biotype summary)", "featurecounts", "{u}.featureCounts.tsv.summary",
     "featurecounts/{r}.featureCounts.biotype.tsv.summary"),
    ("dupRadar matrix", "dupradar", "{u}_dupMatrix.txt", "dupradar/{r}_dupMatrix.txt"),
    ("dupRadar intercept and slope", "dupradar", "{u}_intercept_slope.txt", "dupradar/{r}_intercept_slope.txt"),
    ("preseq lc_extrap", "preseq", "{u}.lc_extrap.txt", "preseq/{r}.lc_extrap.txt"),
    ("Qualimap results", "qualimap", "{u}/rnaseq_qc_results.txt", "qualimap/rnaseq_qc_results.txt"),
] + [
    (f"Qualimap coverage ({k})", "qualimap", f"{{u}}/raw_data_qualimapReport/coverage_profile_along_genes_({k}).txt",
     f"qualimap/raw_data_qualimapReport/coverage_profile_along_genes_({k}).txt")
    for k in ("total", "high", "low")
] + [
    ("RSeQC bam_stat", "bam_stat", "{u}.bam_stat.txt", "rseqc/bam_stat/{r}.bam_stat.txt"),
    ("RSeQC infer_experiment", "infer_experiment", "{u}.infer_experiment.txt",
     "rseqc/infer_experiment/{r}.infer_experiment.txt"),
    ("RSeQC read_distribution", "read_distribution", "{u}.read_distribution.txt",
     "rseqc/read_distribution/{r}.read_distribution.txt"),
    ("RSeQC read_duplication (pos)", "read_duplication", "{u}.pos.DupRate.xls",
     "rseqc/read_duplication/{r}.pos.DupRate.xls"),
    ("RSeQC read_duplication (seq)", "read_duplication", "{u}.seq.DupRate.xls",
     "rseqc/read_duplication/{r}.seq.DupRate.xls"),
    ("RSeQC junction_annotation (xls)", "junction_annotation", "{u}.junction.xls",
     "rseqc/junction_annotation/{r}.junction.xls"),
    ("RSeQC junction_annotation (bed)", "junction_annotation", "{u}.junction.bed",
     "rseqc/junction_annotation/{r}.junction.bed"),
    ("RSeQC junction_saturation", "junction_saturation", "{u}.junctionSaturation_plot.r",
     "rseqc/junction_saturation/{r}.junctionSaturation_plot.r"),
    ("RSeQC inner_distance (freq)", "inner_distance", "{u}.inner_distance_freq.txt",
     "rseqc/inner_distance/{r}.inner_distance_freq.txt"),
    ("RSeQC inner_distance (mean)", "inner_distance", "{u}.inner_distance_mean.txt",
     "rseqc/inner_distance/{r}.inner_distance_mean.txt"),
    ("RSeQC read_GC", "read_gc", "{u}.GC.xls", "rseqc/read_gc/{r}.GC.xls"),
    ("RSeQC geneBody_coverage", "genebody_coverage", "{u}.geneBodyCoverage.txt",
     "rseqc/gene_body_coverage/{r}.geneBodyCoverage.txt"),
    ("RSeQC TIN", "tin", "{r}.tin.xls", "rseqc/tin/{r}.tin.xls"),
    ("RSeQC TIN summary", "tin", "{r}.summary.txt", "rseqc/tin/{r}.summary.txt"),
]

NUMBER = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?%?$")


def tokens(raw):
    """Data lines of a file, each split into fields; '#' comment lines dropped."""
    lines = raw.decode(errors="replace").splitlines()
    return [re.split(r"[\s,()/=:]+", l.strip()) for l in lines if l.strip() and not l.startswith("#")]


def as_number(token):
    return float(token.rstrip("%")) if NUMBER.match(token) else None


def split(line):
    """A line's numbers, and the rest of its fields."""
    nums, text = [], []
    for t in line:
        n = as_number(t)
        if n is None:
            text.append(t)
        else:
            nums.append(n)
    return nums, text


def compare(up, rq):
    """One line describing how two output files differ."""
    up_raw, rq_raw = up.read_bytes(), rq.read_bytes()
    if up_raw == rq_raw:
        return "byte-identical"
    a, b = tokens(up_raw), tokens(rq_raw)
    if len(a) != len(b):
        return f"different shape: {len(a)} lines upstream, {len(b)} in RustQC"
    if a != b and Counter(map(tuple, a)) == Counter(map(tuple, b)):
        return "identical data, other row order"
    values = numbers_differ = text_lines = 0
    max_abs = max_rel = 0.0
    first = None
    for row, (x, y) in enumerate(zip(a, b)):
        (m, s), (n, t) = split(x), split(y)
        if len(m) != len(n):
            return f"different shape at line {row + 1}: {' '.join(x)[:60]!r} vs {' '.join(y)[:60]!r}"
        text_lines += s != t
        for p, q in zip(m, n):
            values += 1
            if p != q:
                numbers_differ += 1
                diff = abs(p - q)
                max_abs = max(max_abs, diff)
                max_rel = max(max_rel, diff / max(abs(p), abs(q)))
                first = first or (row + 1, " ".join(x), " ".join(y))
    if numbers_differ == 0:
        note = f"text differs on {text_lines} line(s)" if text_lines else "only comments or whitespace differ"
        return f"identical data ({note})"
    return (f"{numbers_differ:,} of {values:,} numbers differ, max abs {max_abs:.3g}, "
            f"max rel {max_rel:.3g}; first at line {first[0]}: {first[1][:60]!r} vs {first[2][:60]!r}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("results", type=Path, help="unpacked benchmark_all.py results folder")
    ap.add_argument("--label", help="RustQC version label (default: from config.json)")
    args = ap.parse_args()
    out = args.results / "outputs"
    label = args.label or json.loads((args.results / "config.json").read_text())["label"]
    rustqc = out / f"rustqc__per-tool-{label}" / "out_warmup"
    stem = next((rustqc / "samtools").glob("*.flagstat")).name.removesuffix(".flagstat")
    prefix = next((out / "upstream__samtools_flagstat").glob("*.flagstat")).name.removesuffix(".flagstat")

    print(f"| Output | Result |\n| --- | --- |")
    for name, step, up, rq in PAIRS:
        up_path = out / f"upstream__{step}" / up.format(u=prefix, r=stem)
        rq_path = rustqc / rq.format(u=prefix, r=stem)
        missing = [p for p in (up_path, rq_path) if not p.exists()]
        result = f"missing {', '.join(str(p.relative_to(out)) for p in missing)}" if missing else compare(up_path, rq_path)
        print(f"| {name} | {result} |")


if __name__ == "__main__":
    main()
