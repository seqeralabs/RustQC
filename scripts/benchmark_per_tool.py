#!/usr/bin/env python3
"""Per-tool benchmark for `rustqc rna`.

Runs one untimed warm-up, then the default run (all tools except split_bam,
which needs a BED) and each tool on its own,
REPS times (repeats interleaved so drift is spread across tools), timing each
run with /usr/bin/time. Writes one row per run to runs.tsv, the medians to
summary.tsv and summary.md, and each run's log to logs/.

Works with releases that have `--tools` (1.0.0 and later) and with older ones,
where tools are selected with a generated YAML config. Older releases can also
run with every tool off, which is reported as the `none` baseline.

Usage:
    scripts/benchmark_per_tool.py --rustqc target/release/rustqc \\
        --bam GM12878_REP1.markdup.sorted.bam --gtf genes.gtf \\
        --rrna-bed auto --workdir bench_out
"""

import argparse
import csv
import datetime
import gzip
import os
import platform
import re
import shlex
import shutil
import statistics
import subprocess
import sys

# Config section names, as used by `--tools` and the YAML config.
TOOLS = [
    "dupradar", "featurecounts", "qualimap", "bam_stat", "infer_experiment",
    "read_duplication", "read_distribution", "junction_annotation",
    "junction_saturation", "inner_distance", "tin", "gene_body_coverage",
    "read_gc", "split_bam", "preseq", "flagstat", "idxstats", "samtools_stats",
    "bigwig",
]
# Config sections in releases before `--tools` (0.1.x, 0.2.x).
LEGACY_TOOLS = [
    "dupradar", "featurecounts", "qualimap", "bam_stat", "infer_experiment",
    "read_duplication", "read_distribution", "junction_annotation",
    "junction_saturation", "inner_distance", "tin", "preseq", "flagstat",
    "idxstats", "samtools_stats",
]
ALL_TOOLS = "all_tools"
NO_TOOLS = "none"
# dupRadar and featureCounts have per-output toggles instead of `enabled`.
OUTPUT_TOGGLES = {
    "dupradar": ["dup_matrix", "intercept_slope", "density_scatter_plot", "boxplot",
                 "expression_histogram", "multiqc_intercept", "multiqc_curve"],
    "featurecounts": ["counts_file", "summary_file", "biotype_summary_file",
                      "biotype_counts", "biotype_counts_mqc", "biotype_rrna_mqc"],
}

# /usr/bin/time output: macOS `-l` and GNU `-v`, mapped to common column names.
MAC_PATTERNS = {
    "wall_s": r"^\s*([\d.]+) real",
    "user_s": r"([\d.]+) user",
    "sys_s": r"([\d.]+) sys",
    "max_rss_bytes": r"^\s*(\d+)\s+maximum resident set size",
    "peak_footprint_bytes": r"^\s*(\d+)\s+peak memory footprint",
    "minor_faults": r"^\s*(\d+)\s+page reclaims",
    "major_faults": r"^\s*(\d+)\s+page faults",
    "swaps": r"^\s*(\d+)\s+swaps",
    "fs_inputs": r"^\s*(\d+)\s+block input operations",
    "fs_outputs": r"^\s*(\d+)\s+block output operations",
    "voluntary_ctx": r"^\s*(\d+)\s+voluntary context switches",
    "involuntary_ctx": r"^\s*(\d+)\s+involuntary context switches",
    "instructions": r"^\s*(\d+)\s+instructions retired",
    "cycles": r"^\s*(\d+)\s+cycles elapsed",
}
GNU_PATTERNS = {
    "wall_s": r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)",
    "user_s": r"User time \(seconds\): ([\d.]+)",
    "sys_s": r"System time \(seconds\): ([\d.]+)",
    "max_rss_bytes": r"Maximum resident set size \(kbytes\): (\d+)",
    "minor_faults": r"Minor \(reclaiming a frame\) page faults: (\d+)",
    "major_faults": r"Major \(requiring I/O\) page faults: (\d+)",
    "swaps": r"Swaps: (\d+)",
    "fs_inputs": r"File system inputs: (\d+)",
    "fs_outputs": r"File system outputs: (\d+)",
    "voluntary_ctx": r"Voluntary context switches: (\d+)",
    "involuntary_ctx": r"Involuntary context switches: (\d+)",
}
METRICS = ["wall_s", "user_s", "sys_s", "cpu_s", "cores_used", "max_rss_bytes",
           "peak_footprint_bytes", "minor_faults", "major_faults", "swaps",
           "fs_inputs", "fs_outputs", "voluntary_ctx", "involuntary_ctx",
           "instructions", "cycles"]
RUN_COLS = ["run", "rep", "config", "started", "exit_code", "load1_before"] + METRICS


def parse_time(text, gnu):
    """Pull the figures out of /usr/bin/time's report."""
    out = {}
    for key, pattern in (GNU_PATTERNS if gnu else MAC_PATTERNS).items():
        m = re.findall(pattern, text, re.M)
        if not m:
            continue
        value = m[0]
        if key == "wall_s" and ":" in value:
            secs = 0.0
            for part in value.split(":"):
                secs = secs * 60 + float(part)
            value = f"{secs:.2f}"
        if key == "max_rss_bytes" and gnu:
            value = str(int(value) * 1024)
        out[key] = value
    if "user_s" in out and "sys_s" in out:
        cpu = float(out["user_s"]) + float(out["sys_s"])
        out["cpu_s"] = f"{cpu:.2f}"
        if float(out.get("wall_s") or 0) > 0:
            out["cores_used"] = f"{cpu / float(out['wall_s']):.2f}"
    return out


def make_rrna_bed(gtf, out):
    """BED12 of genes whose biotype is rRNA, one block per gene spanning its exons."""
    with open(gtf, "rb") as fh:
        opener = gzip.open if fh.read(2) == b"\x1f\x8b" else open
    genes = {}
    biotype = re.compile(r'gene_(?:bio)?type "rRNA";')
    with opener(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon" or not biotype.search(f[8]):
                continue
            gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            start, end = int(f[3]) - 1, int(f[4])
            g = genes.setdefault(gid, [f[0], start, end, f[6]])
            g[1], g[2] = min(g[1], start), max(g[2], end)
    with open(out, "w") as bed:
        for gid, (chrom, start, end, strand) in sorted(genes.items(), key=lambda kv: (kv[1][0], kv[1][1])):
            bed.write(f"{chrom}\t{start}\t{end}\t{gid}\t0\t{strand}\t{start}\t{end}\t0\t1\t{end - start},\t0,\n")
    return len(genes)


def write_config(path, enabled, sections):
    """YAML config turning on only `enabled`, for releases without `--tools`."""
    lines = ["rna:"]
    for tool in sections:
        on = "true" if tool in enabled else "false"
        lines.append(f"  {tool}:")
        for key in OUTPUT_TOGGLES.get(tool, ["enabled"]):
            lines.append(f"    {key}: {on}")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def fmt_mmss(seconds):
    s = int(round(seconds))
    return f"{s // 60}:{s % 60:02d}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rustqc", required=True, help="rustqc binary to benchmark")
    ap.add_argument("--bam", required=True, help="duplicate-marked BAM, with a matching .bai beside it")
    ap.add_argument("--gtf", required=True, help="GTF for the same assembly as the BAM")
    ap.add_argument("--rrna-bed", help="BED12 for split_bam, or 'auto' to build one from the GTF's rRNA genes")
    ap.add_argument("--workdir", required=True, help="where results, logs and run outputs go")
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--stranded", default="reverse")
    ap.add_argument("--single-end", action="store_true", help="omit -p")
    ap.add_argument("--tools", help="comma-separated subset of tools to time on their own")
    ap.add_argument("--no-warmup", action="store_true")
    ap.add_argument("--keep-warmup-output", action="store_true",
                    help="keep the warm-up run's outputs (e.g. for example plots)")
    args = ap.parse_args()

    wd = os.path.abspath(args.workdir)
    os.makedirs(f"{wd}/logs", exist_ok=True)
    os.makedirs(f"{wd}/configs", exist_ok=True)
    rustqc = os.path.abspath(args.rustqc)
    bam, gtf = os.path.abspath(args.bam), os.path.abspath(args.gtf)

    help_text = subprocess.run([rustqc, "rna", "--help"], capture_output=True, text=True).stdout
    has_tools_flag = "--tools" in help_text
    version_out = subprocess.run([rustqc, "--version"], capture_output=True, text=True).stdout
    version = (version_out.strip() or "unknown").splitlines()[0]

    if has_tools_flag:
        m = re.search(r"--tools <TOOLS>.*?\[possible values: ([^\]]+)\]", help_text, re.S)
        available = [t.strip() for t in m.group(1).split(",")] if m else TOOLS
    else:
        available = LEGACY_TOOLS
    tools = available
    if args.tools:
        wanted = args.tools.split(",")
        unknown = [t for t in wanted if t not in available]
        if unknown:
            sys.exit(f"unknown tools for this release: {', '.join(unknown)}")
        tools = [t for t in available if t in wanted]

    bed = None
    if "split_bam" in tools:
        if args.rrna_bed == "auto":
            bed = f"{wd}/rrna.bed"
            n = make_rrna_bed(gtf, bed)
            print(f"rRNA BED: {n} genes -> {bed}", flush=True)
            if n == 0:
                tools.remove("split_bam")
                bed = None
                print("the GTF has no rRNA genes: skipping split_bam", flush=True)
        elif args.rrna_bed:
            bed = os.path.abspath(args.rrna_bed)
        else:
            tools.remove("split_bam")
            print("no --rrna-bed: skipping split_bam", flush=True)

    configs = [ALL_TOOLS] + tools + ([] if has_tools_flag else [NO_TOOLS])
    if not has_tools_flag:
        for config in configs[1:]:
            write_config(f"{wd}/configs/{config}.yaml", [] if config == NO_TOOLS else [config], available)

    def command(config, outdir):
        cmd = [rustqc, "rna", bam, "--gtf", gtf, "-t", str(args.threads),
               "-s", args.stranded, "-o", outdir]
        if not args.single_end:
            cmd.append("-p")
        if config == ALL_TOOLS:
            return cmd
        if has_tools_flag:
            cmd += ["--tools", config]
            if config == "split_bam":
                cmd += ["--split-bam-bed", bed]
            return cmd
        return cmd + ["-c", f"{wd}/configs/{config}.yaml"]

    gnu = platform.system() != "Darwin"
    time_bin = shutil.which("time") or "/usr/bin/time"

    def run(config, outdir, log, keep=False):
        os.makedirs(outdir)
        load1 = os.getloadavg()[0]
        started = datetime.datetime.now().isoformat(timespec="seconds")
        cmd = command(config, outdir)
        time_file = f"{log}.time"
        with open(log, "w") as fh:
            fh.write(shlex.join(cmd) + "\n")
            fh.flush()
            rc = subprocess.run([time_bin, "-v" if gnu else "-l", "-o", time_file] + cmd,
                                stdout=fh, stderr=subprocess.STDOUT).returncode
        with open(time_file) as fh:
            row = parse_time(fh.read(), gnu)
        row.update(exit_code=rc, started=started, load1_before=f"{load1:.2f}")
        if not keep:
            shutil.rmtree(outdir, ignore_errors=True)
            # Flush the deleted outputs' writes now, not during the next timed run.
            os.sync()
        return row

    with open(f"{wd}/setup.txt", "w") as fh:
        fh.write(f"rustqc: {version}\nbinary: {rustqc}\nbam: {bam}\ngtf: {gtf}\nrrna_bed: {bed}\n"
                 f"threads: {args.threads}\nstranded: {args.stranded}\npaired: {not args.single_end}\n"
                 f"reps: {args.reps}\nplatform: {platform.platform()}\nstarted: {datetime.datetime.now().isoformat()}\n")
    print(f"{version}: {len(configs)} configurations x {args.reps} repeats", flush=True)

    if not args.no_warmup:
        out = f"{wd}/out_warmup"
        shutil.rmtree(out, ignore_errors=True)
        r = run(ALL_TOOLS, out, f"{wd}/logs/warmup.log", keep=args.keep_warmup_output)
        print(f"warm-up: exit {r['exit_code']}, {r.get('wall_s')} s", flush=True)
        if r["exit_code"] != 0:
            sys.exit(f"warm-up failed, see {wd}/logs/warmup.log")

    runs_tsv = f"{wd}/runs.tsv"
    with open(runs_tsv, "w", newline="") as fh:
        csv.DictWriter(fh, RUN_COLS, delimiter="\t", lineterminator="\n").writeheader()
    shutil.rmtree(f"{wd}/out_run", ignore_errors=True)
    rows, n, total = [], 0, args.reps * len(configs)
    for rep in range(1, args.reps + 1):
        for config in configs:
            n += 1
            r = run(config, f"{wd}/out_run", f"{wd}/logs/rep{rep}_{config}.log")
            r.update(run=n, rep=rep, config=config)
            rows.append(r)
            with open(runs_tsv, "a", newline="") as fh:
                csv.DictWriter(fh, RUN_COLS, delimiter="\t", lineterminator="\n",
                               restval="", extrasaction="ignore").writerow(r)
            rss = int(r.get("max_rss_bytes") or 0) / 1e9
            print(f"[{n}/{total}] rep{rep} {config}: exit {r['exit_code']}, {r.get('wall_s')} s, "
                  f"{r.get('cores_used')} cores, rss {rss:.2f} GB", flush=True)

    summarise(rows, configs, wd)
    print(f"done: {wd}/summary.md", flush=True)


def summarise(rows, configs, wd):
    """Medians per configuration, sorted by wall time."""
    med = {}
    for config in configs:
        ok = [r for r in rows if r["config"] == config and r["exit_code"] == 0]
        med[config] = {m: statistics.median(float(r[m]) for r in ok) for m in METRICS
                       if ok and all(r.get(m) not in (None, "") for r in ok)}
        med[config]["n"] = len(ok)
    order = sorted(configs, key=lambda c: -med[c].get("wall_s", 0))
    with open(f"{wd}/summary.tsv", "w") as fh:
        fh.write("config\tn\t" + "\t".join(METRICS) + "\n")
        for c in order:
            fh.write(f"{c}\t{med[c]['n']}\t" + "\t".join(f"{med[c][m]:.2f}" if m in med[c] else ""
                                                        for m in METRICS) + "\n")
    with open(f"{wd}/summary.md", "w") as fh:
        fh.write("| Configuration | Wall (mm:ss) | Wall (s) | CPU (s) | Cores used | Peak RSS (GB) |\n")
        fh.write("| --- | ---: | ---: | ---: | ---: | ---: |\n")
        for c in order:
            m = med[c]
            if "wall_s" not in m:
                fh.write(f"| {c} | failed | | | | |\n")
                continue
            cpu = f"{m['cpu_s']:.0f}" if "cpu_s" in m else ""
            cores = f"{m['cores_used']:.2f}" if "cores_used" in m else ""
            rss = f"{m['max_rss_bytes'] / 1e9:.2f}" if "max_rss_bytes" in m else ""
            fh.write(f"| {c} | {fmt_mmss(m['wall_s'])} | {m['wall_s']:.1f} | {cpu} | {cores} | {rss} |\n")


if __name__ == "__main__":
    main()
