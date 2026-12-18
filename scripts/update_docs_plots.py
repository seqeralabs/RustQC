#!/usr/bin/env python3
"""Copy RustQC's plots from a run on the GM12878 benchmark BAM into the docs.

The tool pages show each RustQC plot next to the upstream tool's plot for the
same BAM, and the Qualimap page links to RustQC's whole HTML report
(docs/public/examples/qualimap/). Run this for every release, on the full run
that `scripts/benchmark_per_tool.py --keep-warmup-output` leaves in
WORKDIR/out_warmup (or any `rustqc rna GM12878_REP1.markdup.sorted.bam --gtf
genes.gtf -p -s reverse` output), then look over the pages. The upstream plots only change when
nf-core/rnaseq moves to a new tool version.

    python3 scripts/update_docs_plots.py WORKDIR/out_warmup
"""

import argparse
import shutil
import sys
from pathlib import Path

STEM = "GM12878_REP1.markdup.sorted"
ROOT = Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs" / "public" / "benchmarks" / "large"
EXAMPLES = ROOT / "docs" / "public" / "examples"


def copies(outdir):
    """(source, destination) pairs for every plot the docs show."""
    for name in ("duprateExpBoxplot", "duprateExpDens", "expressionHist"):
        png = f"{STEM}_{name}.png"
        yield outdir / "dupradar" / png, DOCS / "RustQC" / png
    for png in sorted((outdir / "rseqc").glob(f"*/{STEM}.*.png")):
        yield png, DOCS / "rseqc" / png.parent.name / png.name
    qualimap = outdir / "qualimap"
    for dest in (DOCS / "qualimap" / "RustQC", EXAMPLES / "qualimap"):
        yield qualimap / "qualimapReport.html", dest / "qualimapReport.html"
        for png in sorted((qualimap / "images_qualimapReport").glob("*.png")):
            yield png, dest / "images_qualimapReport" / png.name


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("outdir", type=Path, help="RustQC output directory (--outdir) for the GM12878 BAM")
    args = parser.parse_args()

    missing = []
    for src, dst in copies(args.outdir):
        if not src.is_file():
            missing.append(src)
            continue
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst)
        print(dst.relative_to(ROOT))
    if missing:
        sys.exit("missing from the RustQC output:\n  " + "\n  ".join(map(str, missing)))


if __name__ == "__main__":
    main()
