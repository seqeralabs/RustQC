#!/usr/bin/env python3
"""Write docs/src/data/full-benchmark.json from a benchmark_all.py results folder.

The homepage chart, the Benchmark Details and Performance pages and the tool
pages read their whole-workflow, upstream and thread-scaling figures from it.
It also draws the CPU scaling chart, docs/public/benchmarks/cpu_scaling_{light,dark}.svg.

    python3 scripts/update_docs_benchmarks.py rustqc-benchmark-results/
"""

import argparse
import csv
import json
import re
from pathlib import Path

DOCS = Path(__file__).resolve().parent.parent / "docs"
OUT = DOCS / "src/data/full-benchmark.json"

TOOL_PACKAGES = {
    "samtools": "samtools",
    "subread": "featureCounts (Subread)",
    "rseqc": "RSeQC",
    "preseq": "preseq",
    "qualimap": "Qualimap",
    "bioconductor-dupradar": "dupRadar",
    "bedtools": "bedtools",
    "ucsc-bedgraphtobigwig": "UCSC bedGraphToBigWig",
}


def rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def num(value, digits=2):
    return round(float(value), digits) if value not in ("", None) else None


def exact_rss_gb(time_log):
    """Peak RSS from GNU time's log: steps.tsv rounds it to 10 MB."""
    if time_log.exists():
        m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", time_log.read_text())
        if m:
            return round(int(m.group(1)) * 1024 / 1e9, 4)
    return None


def per_tool(path):
    out = {}
    for r in rows(path):
        out[r["config"]] = {
            "wall_s": num(r["wall_s"]),
            "cpu_s": num(r["cpu_s"]),
            "cores": num(r["cores_used"]),
            "rss_gb": num(float(r["max_rss_bytes"]) / 1e9, 3),
        }
    return out


def versions(envs):
    found = {}
    for env in sorted(envs.glob("*.txt")):
        for line in env.read_text().splitlines():
            parts = line.split()
            if len(parts) >= 2 and parts[0] in TOOL_PACKAGES:
                found[TOOL_PACKAGES[parts[0]]] = parts[1]
    return dict(sorted(found.items()))


def machine(results):
    ec2 = json.loads((results / "machine/ec2.json").read_text())
    lscpu = (results / "machine/lscpu.txt").read_text()
    meminfo = (results / "machine/proc_meminfo.txt").read_text()
    cpu = re.search(r"Model name:\s+(.+)", lscpu).group(1).strip()
    cores = int(re.search(r"^CPU\(s\):\s+(\d+)", lscpu, re.M).group(1))
    kb = int(re.search(r"MemTotal:\s+(\d+)", meminfo).group(1))
    zone = ec2.get("placement/availability-zone", "")
    return {
        "instance": ec2.get("instance-type"),
        "region": zone[:-1] if zone else None,
        "cpu": re.sub(r"\(R\)|\(TM\)| CPU", "", cpu),
        "vcpus": cores,
        "ram_gb": round(kb / 1024**2),
    }


SVG_THEMES = {
    "light": {"bg": "#ffffff", "text": "#333333", "grid": "#e0e0e0", "axis": "#999999"},
    "dark": {"bg": "#1a1a2e", "text": "#cccccc", "grid": "#444444", "axis": "#666666"},
}


def mmss(seconds):
    m, s = divmod(round(seconds), 60)
    return f"{m}:{s:02d}"


def scaling_svg(scaling, theme):
    """Median wall time by thread count, with min-max error bars over the repeats."""
    c = SVG_THEMES[theme]
    left, top, width, height = 72, 20, 508, 280
    max_threads = max(r["threads"] for r in scaling)
    y_max = 300 * int(max(r["wall_max_s"] for r in scaling) // 300 + 1)

    def x(threads):
        return left + threads * width / (max_threads + 2)

    def y(seconds):
        return top + height * (1 - seconds / y_max)

    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 600 350" '
        'font-family="system-ui, -apple-system, sans-serif" font-size="12">',
        "  <defs>",
        '    <clipPath id="plot-area">',
        f'      <rect x="{left}" y="{top}" width="{width}" height="{height}"/>',
        "    </clipPath>",
        "  </defs>",
        f'  <rect width="600" height="350" fill="{c["bg"]}" rx="8"/>',
    ]
    for t in range(0, y_max + 1, 300):
        out.append(f'  <line x1="{left}" y1="{y(t):.1f}" x2="{left + width}" y2="{y(t):.1f}" '
                   f'stroke="{c["grid"]}" stroke-width="0.5"/>')
        out.append(f'  <text x="{left - 8}" y="{y(t):.1f}" text-anchor="end" dominant-baseline="middle" '
                   f'fill="{c["text"]}" font-size="11">{mmss(t)}</text>')
    for r in scaling:
        cx = x(r["threads"])
        out.append(f'  <line x1="{cx:.1f}" y1="{top}" x2="{cx:.1f}" y2="{top + height}" '
                   f'stroke="{c["grid"]}" stroke-width="0.5"/>')
        out.append(f'  <text x="{cx:.1f}" y="{top + height + 18}" text-anchor="middle" '
                   f'fill="{c["text"]}" font-size="11">{r["threads"]}</text>')
    out += [
        f'  <line x1="{left}" y1="{top}" x2="{left}" y2="{top + height}" stroke="{c["axis"]}" stroke-width="1.5"/>',
        f'  <line x1="{left}" y1="{top + height}" x2="{left + width}" y2="{top + height}" '
        f'stroke="{c["axis"]}" stroke-width="1.5"/>',
        f'  <text x="{left + width / 2:.1f}" y="345" text-anchor="middle" fill="{c["text"]}" '
        'font-size="13" font-weight="500">CPU threads</text>',
        f'  <text x="16" y="{top + height / 2:.1f}" text-anchor="middle" fill="{c["text"]}" font-size="13" '
        f'font-weight="500" transform="rotate(-90, 16, {top + height / 2:.1f})">Run time (mm:ss)</text>',
        '  <g clip-path="url(#plot-area)">',
    ]
    for r in scaling:
        cx, lo, hi = x(r["threads"]), y(r["wall_min_s"]), y(r["wall_max_s"])
        bar = 'stroke="#e07c2488" stroke-width="1.5"'
        out.append(f'    <line x1="{cx:.1f}" y1="{hi:.1f}" x2="{cx:.1f}" y2="{lo:.1f}" {bar}/>')
        out.append(f'    <line x1="{cx - 4:.1f}" y1="{hi:.1f}" x2="{cx + 4:.1f}" y2="{hi:.1f}" {bar}/>')
        out.append(f'    <line x1="{cx - 4:.1f}" y1="{lo:.1f}" x2="{cx + 4:.1f}" y2="{lo:.1f}" {bar}/>')
    points = " ".join(f'{x(r["threads"]):.1f},{y(r["wall_s"]):.1f}' for r in scaling)
    out.append(f'    <polyline points="{points}" fill="none" stroke="#e07c24" stroke-width="2" '
               'stroke-linejoin="round"/>')
    for r in scaling:
        out.append(f'    <circle cx="{x(r["threads"]):.1f}" cy="{y(r["wall_s"]):.1f}" r="4" fill="#e07c24" '
                   f'stroke="{c["bg"]}" stroke-width="1.5"/>')
    out += ["  </g>", "</svg>", ""]
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("results", type=Path, help="unpacked benchmark_all.py results folder")
    args = ap.parse_args()
    results = args.results

    config = json.loads((results / "config.json").read_text())
    summary = (results / "summary.md").read_text()
    date = re.search(r"^# RustQC benchmark, (\S+)", summary, re.M).group(1)

    steps = rows(results / "steps.tsv")
    upstream = {}
    for r in steps:
        phase, _, name = r["step"].partition("/")
        if phase == "upstream":
            upstream[name] = {
                "wall_s": num(r["wall_s"], 1),
                "cpu_s": num(r["cpu_s"], 1),
                "rss_gb": exact_rss_gb(results / f"logs/upstream__{name}.time") or num(r["max_rss_gb"]),
                "threads": int(r["threads"]) if r["threads"] else 1,
            }

    reps = {}
    for r in steps:
        m = re.fullmatch(r"rustqc/scaling-t(\d+)-rep\d+", r["step"])
        if m and r["status"] == "done":
            reps.setdefault(int(m.group(1)), []).append(float(r["wall_s"]))
    scaling = [
        {
            "threads": int(r["threads"]),
            "wall_s": num(r["wall_s"], 1),
            "wall_min_s": num(min(reps[int(r["threads"])]), 1),
            "wall_max_s": num(max(reps[int(r["threads"])]), 1),
            "cpu_s": num(r["cpu_s"], 1),
            "rss_gb": num(r["max_rss_gb"]),
        }
        for r in rows(results / "rustqc_scaling.tsv")
    ]

    label, compare = config["label"], config["compare"].lstrip("v")
    data = {
        "date": date,
        "machine": machine(results),
        "rustqc": {"version": label, "build": config["variant"], "threads": config["threads"]},
        "versions": versions(results / "envs"),
        "upstream": upstream,
        "scaling": scaling,
        "per_tool": {
            label: per_tool(results / f"outputs/rustqc__per-tool-{label}/summary.tsv"),
            compare: per_tool(results / f"outputs/rustqc__per-tool-{compare}/summary.tsv"),
        },
    }
    OUT.write_text(json.dumps(data, indent=2) + "\n")
    print(f"wrote {OUT}")
    for theme in SVG_THEMES:
        svg = DOCS / f"public/benchmarks/cpu_scaling_{theme}.svg"
        svg.write_text(scaling_svg(scaling, theme))
        print(f"wrote {svg}")


if __name__ == "__main__":
    main()
