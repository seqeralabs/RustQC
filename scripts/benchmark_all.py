#!/usr/bin/env python3
"""Run the whole RustQC benchmark on one Linux machine, unattended.

Times RustQC (each tool on its own, and every tool at 1 to 32 threads), the
previous release, and each upstream tool nf-core/rnaseq runs, on the GM12878
BAM the docs use. It fetches everything into the work directory: micromamba,
one conda environment per tool at nf-core/rnaseq's versions, the BAM and GTF,
and a release build of RustQC from this checkout. A fresh instance needs only
git, Python 3.8+ and about 150 GB of disk.

    git clone -b <branch> https://github.com/seqeralabs/RustQC && cd RustQC
    python3 scripts/benchmark_all.py start --label 1.0.0   # run in the background, show progress
    python3 scripts/benchmark_all.py watch    # progress again after logging back in
    python3 scripts/benchmark_all.py status   # print progress once
    python3 scripts/benchmark_all.py stop     # stop; `start` carries on from there
    python3 scripts/benchmark_all.py plan     # list the steps, commands and expected times
    python3 scripts/benchmark_all.py archive  # pack the results so far (done anyway at the end)

A failed step is logged and the others carry on. Run `start` again after a fix,
a crash or a reboot: finished steps are kept and the rest run again.

Everything is kept in WORKDIR/results, copied to --publish DIR (e.g. a mounted
bucket) after each step, and packed into WORKDIR/rustqc-benchmark-results.tar.gz
at the end: summary.md, steps.tsv, rustqc_scaling.tsv, state.json (every
figure), logs/ (each step's output and GNU time report), usage/ (CPU, memory and
I/O every 2 seconds), machine/ (hardware, OS, instance type), envs/ (package
versions), inputs.sha256, and outputs/ (each run's files up to 25 MB).
"""

import argparse
import csv
import datetime
import glob
import hashlib
import json
import os
import platform
import re
import shlex
import shutil
import signal
import statistics
import subprocess
import sys
import tarfile
import threading
import time
import traceback
import urllib.error
import urllib.request

import benchmark_per_tool as bpt
import gene_body_bed

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SAMPLE = "GM12878_REP1"
BAM_URL = (
    "https://nf-core-awsmegatests.s3-eu-west-1.amazonaws.com/rnaseq/"
    "results-3816d48abd9fab2eee41775b60b4eb8745e1fcaa/aligner_star_rsem/star_rsem/"
    "GM12878_REP1.markdup.sorted.bam"
)
GTF_URL = (
    "https://ngi-igenomes.s3.eu-west-1.amazonaws.com/igenomes/Homo_sapiens/Ensembl/GRCh37/"
    "Annotation/Genes/genes.gtf"
)
# nf-core/rnaseq's dupRadar template and gtf2bed, as RustQC-benchmarks runs them
BENCH_RAW = (
    "https://raw.githubusercontent.com/seqeralabs/RustQC-benchmarks/"
    "59e25c04db189d091cd72b373a3bf51134d4d1db"
)
RELEASES = "https://github.com/seqeralabs/RustQC/releases/download"

# Versions from RustQC-benchmarks' modules/nf-core/*/environment.yml; (specs, expected seconds)
ENVS = {
    "core": (["samtools=1.25", "htslib=1.25", "bedtools=2.31.1", "ucsc-bedclip",
              "ucsc-bedgraphtobigwig", "time", "perl"], 240),
    "subread": (["subread=2.1.1"], 120),
    "preseq": (["preseq=3.2.0"], 120),
    "rseqc": (["rseqc=5.0.4", "r-base=4.3"], 360),
    "qualimap": (["qualimap=2.3"], 300),
    "dupradar": (["bioconductor-dupradar=1.38.0", "libblas=3.11.0=*netlib", "r-base=4.4.3"], 420),
}
BUILD_ENV = ["rust>=1.99", "c-compiler"]
# Release builds and their target-cpu, as in release.yml
VARIANT_CPU = {"linux-x86_64": None, "linux-x86_64-v3": "x86-64-v3", "linux-x86_64-v4": "x86-64-v4",
               "linux-aarch64": None, "linux-aarch64-neoverse-v1": "neoverse-v1"}

# Expected times feed the ETA until real ones come in; upstream ones are from the
# March 2026 AWS run, RustQC ones from the M1 Pro per-tool run.
SCALED_PHASES = ("rustqc", "upstream")
KEEP_MAX_BYTES = 25_000_000
SAMPLE_SECONDS = 2
USAGE_COLUMNS = ["time", "elapsed_s", "procs", "threads", "cpu_pct", "rss_gb", "read_mb_s", "write_mb_s",
                 "sys_cpu_pct", "iowait_pct", "steal_pct", "mem_used_gb", "mem_avail_gb", "cache_gb",
                 "dirty_mb", "load1", "disk_read_mb_s", "disk_write_mb_s", "cpu_mhz"]
DEFAULTS = {
    "publish": None, "rustqc": "build", "compare": "v0.2.1", "label": None, "variant": None,
    "threads": 8, "scaling": "1,2,4,8,12,16,24,32", "reps": 3,
}


class StepFailed(Exception):
    pass


class Interrupted(Exception):
    pass


class Step:
    """One unit of work: skipped once done, rerun on the next start if it failed."""

    def __init__(self, name, expected, run, needs=(), timeout=None, retries=0, cleanup=(),
                 threads=None, command=None, keep=True):
        self.name, self.expected, self.run = name, float(expected), run
        self.phase = name.split("/")[0]
        self.needs = list(needs)
        self.timeout = timeout or max(4 * expected, 7200)
        self.retries = retries
        self.cleanup = list(cleanup)
        self.keep = keep
        self.threads = threads
        self.command = command


# ============================================================================
# Formatting and progress estimates
# ============================================================================

def hms(s):
    s = int(round(s))
    if s >= 3600:
        return f"{s // 3600}h{s % 3600 // 60:02d}m"
    if s >= 60:
        return f"{s // 60}m{s % 60:02d}s"
    return f"{s}s"


def clock(s):
    s = int(round(s))
    return f"{s // 3600}:{s % 3600 // 60:02d}:{s % 60:02d}"


def when(ts):
    return datetime.datetime.fromtimestamp(ts).strftime("%a %H:%M")


def safe(name):
    return name.replace("/", "__")


def estimate(plan, state, now, running):
    """Seconds still to go per phase, scaling expected times by how the finished steps went."""
    act, exp = {}, {}
    for s in plan:
        r = state.get(s["name"], {})
        if r.get("status") == "done" and s["phase"] in SCALED_PHASES and r.get("elapsed"):
            act[s["phase"]] = act.get(s["phase"], 0) + r["elapsed"]
            exp[s["phase"]] = exp.get(s["phase"], 0) + s["expected"]
    total_act, total_exp = sum(act.values()), sum(exp.values())
    overall = min(max(total_act / total_exp, 0.25), 4.0) if total_exp >= 1800 else 1.0
    ratio = {p: min(max(act[p] / exp[p], 0.25), 4.0) if exp[p] >= 1800 else overall for p in exp}

    left = {}
    for s in plan:
        r = state.get(s["name"], {})
        if not s["selected"] or r.get("status") in ("done", "failed", "skipped"):
            continue
        e = s["expected"] * (ratio.get(s["phase"], overall) if s["phase"] in SCALED_PHASES else 1.0)
        if running and r.get("status") == "running":
            e = max(e - (now - r["started_ts"]), 0.1 * e, 60)
        left[s["phase"]] = left.get(s["phase"], 0) + e
    return left


def cpu_flags():
    try:
        with open("/proc/cpuinfo") as fh:
            text = fh.read()
    except OSError:
        return set(), ""
    flags = re.search(r"^(?:flags|Features)\s*:(.*)$", text, re.M)
    model = re.search(r"^model name\s*:(.*)$", text, re.M)
    return set(flags.group(1).split()) if flags else set(), model.group(1).strip() if model else ""


def release_variant():
    """The fastest release build this CPU can run."""
    flags, _ = cpu_flags()
    if platform.machine() in ("aarch64", "arm64"):
        return "linux-aarch64-neoverse-v1" if "sve" in flags else "linux-aarch64"
    if {"avx512f", "avx512bw", "avx512cd", "avx512dq", "avx512vl"} <= flags:
        return "linux-x86_64-v4"
    if {"avx2", "bmi1", "bmi2", "fma", "movbe"} <= flags:
        return "linux-x86_64-v3"
    return "linux-x86_64"


def ram_mb():
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") // 2**20
    except (ValueError, OSError):
        return 0


def usable_cores():
    return len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1


def cgroup_cpus():
    """CPUs a container's cgroup quota allows, if it sets one."""
    for quota_file, period_file in (("/sys/fs/cgroup/cpu.max", None),
                                    ("/sys/fs/cgroup/cpu/cpu.cfs_quota_us", "/sys/fs/cgroup/cpu/cpu.cfs_period_us")):
        try:
            fields = read_text(quota_file).split()
            if period_file:
                fields.append(read_text(period_file).strip())
            if fields[0] not in ("max", "-1"):
                return round(int(fields[0]) / int(fields[1]), 2)
        except (OSError, ValueError, IndexError):
            continue
    return None


def ec2_metadata():
    base = "http://169.254.169.254/latest"
    try:
        req = urllib.request.Request(f"{base}/api/token", method="PUT",
                                     headers={"X-aws-ec2-metadata-token-ttl-seconds": "300"})
        token = urllib.request.urlopen(req, timeout=2).read().decode()
        out = {}
        for key in ("instance-type", "placement/availability-zone", "ami-id", "instance-life-cycle"):
            req = urllib.request.Request(f"{base}/meta-data/{key}", headers={"X-aws-ec2-metadata-token": token})
            out[key] = urllib.request.urlopen(req, timeout=2).read().decode()
        return out
    except (OSError, urllib.error.URLError):
        return {}


def read_text(path):
    with open(path) as fh:
        return fh.read()


def boot_id():
    try:
        return read_text("/proc/sys/kernel/random/boot_id").strip()
    except OSError:
        return ""


def runner_pid(wd):
    """The pid of the run in this work directory, if one is running."""
    rec = load_json(f"{wd}/runner.pid", {})
    pid = rec.get("pid") if isinstance(rec, dict) else None
    if not pid or pid == os.getpid() or rec.get("boot") != boot_id():
        return None
    return pid if pid_alive(pid) else None


def pid_alive(pid):
    try:
        os.kill(pid, 0)
    except (OSError, TypeError):
        return False
    try:
        with open(f"/proc/{pid}/cmdline", "rb") as fh:
            return b"benchmark_all" in fh.read()
    except OSError:
        return True


# ============================================================================
# Run context: paths, subprocesses, downloads, state
# ============================================================================

class Ctx:
    def __init__(self, workdir, cfg):
        self.wd = workdir
        self.cfg = cfg
        self.results = f"{workdir}/results"
        self.work = f"{workdir}/work"
        self.tmp = f"{workdir}/tmp"
        for d in (self.results, f"{self.results}/logs", f"{self.results}/usage", self.work, self.tmp, f"{workdir}/data",
                  f"{workdir}/bin", f"{workdir}/tools"):
            os.makedirs(d, exist_ok=True)
        self.mm = f"{workdir}/tools/micromamba"
        self.mamba_root = f"{workdir}/tools/mamba"
        self.time_bin = self.env_dir("core") + "/bin/time"
        self.state_file = f"{self.results}/state.json"
        self.state = load_state(self.state_file)
        self.data = {
            "bam": f"{workdir}/data/{SAMPLE}.markdup.sorted.bam",
            "gtf": f"{workdir}/data/genes.gtf",
            "bed": f"{workdir}/data/genes.bed",
            "rrna": f"{workdir}/data/rrna.bed",
            "genebody": f"{workdir}/data/genebody.bed",
            "sizes": f"{workdir}/data/chrom.sizes",
            "dupradar": f"{workdir}/data/dupradar.r",
            "gtf2bed": f"{workdir}/data/gtf2bed",
        }
        self.env = dict(os.environ, TMPDIR=self.tmp, MAMBA_ROOT_PREFIX=self.mamba_root,
                        CARGO_HOME=f"{workdir}/tools/cargo")
        self.stopping = False
        self.cwd = self.log = self.proc = None
        self.deadline = float("inf")
        self.step_started = 0.0
        self.last_beat = time.time()

    def env_dir(self, name):
        return f"{self.wd}/envs/{name}"

    def binary(self, label):
        return f"{self.wd}/bin/rustqc-{label}"

    def save_state(self):
        write_json(self.state_file, self.state, backup=True)

    def note(self, msg):
        line = f"[{datetime.datetime.now():%a %H:%M:%S}] {msg}"
        print(line, flush=True)
        if self.log:
            with open(self.log, "a") as fh:
                fh.write(line + "\n")

    def check_time(self):
        if self.stopping:
            raise Interrupted()
        if time.time() > self.deadline:
            raise StepFailed(f"timed out after {hms(time.time() - self.step_started)}")
        if time.time() - self.last_beat >= 600:
            self.last_beat = time.time()
            self.note(progress_line(self))

    def sh(self, cmd, path=None, check=True, out=None):
        """Run a command in its own process group, logging to the step log; kill it on stop or timeout."""
        env = dict(self.env)
        if path:
            env["PATH"] = path + os.pathsep + env.get("PATH", "")
        shown = cmd if isinstance(cmd, str) else shlex.join(cmd)
        with open(self.log, "a") as log:
            log.write(f"$ {shown}\n")
            log.flush()
            sink = open(out, "w") if out else log
            try:
                shell = isinstance(cmd, str)
                proc = subprocess.Popen(cmd, cwd=self.cwd, stdout=sink, stderr=log,
                                        stdin=subprocess.DEVNULL, env=env, start_new_session=True,
                                        shell=shell, executable="/bin/bash" if shell else None)
                self.proc = proc
                while True:
                    try:
                        rc = proc.wait(timeout=5)
                        break
                    except subprocess.TimeoutExpired:
                        try:
                            self.check_time()
                        except (Interrupted, StepFailed):
                            kill_group(proc)
                            raise
            finally:
                self.proc = None
                if out:
                    sink.close()
        if check and rc != 0:
            raise StepFailed(f"exit code {rc}: {shown[:200]}")
        return rc

    def timed(self, script, env=None):
        """Run a bash script under GNU time, in a conda environment; return its figures."""
        tfile = f"{self.cwd}/.time"
        inner = ["bash", "-c", "set -euo pipefail\n" + script]
        if env:
            inner = [self.mm, "run", "-p", self.env_dir(env)] + inner
        rc = self.sh([self.time_bin, "-v", "-o", tfile] + inner, check=False)
        metrics = {}
        if os.path.exists(tfile):
            with open(tfile) as fh:
                metrics = bpt.parse_time(fh.read(), True)
        if rc != 0:
            raise StepFailed(f"exit code {rc}")
        return {k: float(v) for k, v in metrics.items()}

    def download(self, url, dest, missing_ok=False):
        """Download with resume and retries; False if the URL is missing and missing_ok."""
        if os.path.exists(dest):
            return True
        part = dest + ".part"
        for attempt in range(8):
            try:
                have = os.path.getsize(part) if os.path.exists(part) else 0
                req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
                with urllib.request.urlopen(req, timeout=120) as resp:
                    if have and resp.status != 206:
                        have = 0
                    total = have + int(resp.headers.get("Content-Length") or 0)
                    with open(part, "ab" if have else "wb") as fh:
                        done, t0, shown = have, time.time(), time.time()
                        while True:
                            chunk = resp.read(8 << 20)
                            if not chunk:
                                break
                            fh.write(chunk)
                            done += len(chunk)
                            if time.time() - shown > 30:
                                shown = time.time()
                                rate = (done - have) / max(time.time() - t0, 1) / 1e6
                                pct = f" ({100 * done / total:.0f}%)" if total else ""
                                self.note(f"{os.path.basename(dest)}: {done / 1e9:.2f} of "
                                          f"{total / 1e9:.2f} GB{pct}, {rate:.0f} MB/s")
                            self.check_time()
                if total and os.path.getsize(part) != total:
                    raise OSError(f"got {os.path.getsize(part)} of {total} bytes")
                os.replace(part, dest)
                return True
            except urllib.error.HTTPError as e:
                if e.code == 404 and missing_ok:
                    return False
                if e.code == 416 and have:
                    os.replace(part, dest)
                    return True
                if e.code in (403, 404):
                    raise StepFailed(f"{url}: HTTP {e.code}") from None
                err = e
            except (urllib.error.URLError, OSError, ConnectionError) as e:
                err = e
            wait = min(600, 15 * 2 ** attempt)
            self.note(f"download of {url} failed ({err}); retrying in {wait}s")
            sleep(self, wait)
        raise StepFailed(f"could not download {url}")


def descendants(root):
    """PIDs below root, from /proc."""
    children = {}
    try:
        pids = [p for p in os.listdir("/proc") if p.isdigit()]
    except OSError:
        return []
    for pid in pids:
        try:
            stat = read_text(f"/proc/{pid}/stat")
            children.setdefault(int(stat[stat.rindex(")") + 2:].split()[1]), []).append(int(pid))
        except (OSError, ValueError, IndexError):
            continue
    found, todo = [], list(children.get(root, []))
    while todo:
        pid = todo.pop()
        found.append(pid)
        todo += children.get(pid, [])
    return found


def kill_group(proc):
    """Stop a step: its process group, plus descendants that moved to their own group."""
    pids = descendants(proc.pid)

    def send(sig):
        for kill, target in [(os.killpg, proc.pid)] + [(os.kill, pid) for pid in pids]:
            try:
                kill(target, sig)
            except OSError:
                pass

    send(signal.SIGTERM)
    try:
        proc.wait(timeout=20)
    except subprocess.TimeoutExpired:
        pass
    # GNU time exits as soon as its child does; R or Java below it may still ignore SIGTERM
    send(signal.SIGKILL)
    try:
        proc.wait(timeout=10)
    except subprocess.TimeoutExpired:
        pass


def sleep(c, seconds):
    end = time.time() + seconds
    while time.time() < end:
        c.check_time()
        time.sleep(min(5, end - time.time()))


# ============================================================================
# CPU, memory and I/O over time
# ============================================================================

def snapshot(root, disks, with_mhz):
    """Counters for the whole machine, and summed over one process and its descendants."""
    s = {"t": time.time()}
    cpu = [int(x) for x in read_text("/proc/stat").split("\n", 1)[0].split()[1:9]]
    s["cpu_total"], s["cpu_idle"], s["iowait"], s["steal"] = sum(cpu), cpu[3] + cpu[4], cpu[4], cpu[7]
    s["mem"] = {k: int(v.split()[0]) * 1024 for k, v in
                (line.split(":", 1) for line in read_text("/proc/meminfo").splitlines())}
    s["load1"] = os.getloadavg()[0]
    s["disk"] = [0, 0]
    for line in read_text("/proc/diskstats").splitlines():
        f = line.split()
        if f[2] in disks:
            s["disk"][0] += int(f[5]) * 512
            s["disk"][1] += int(f[9]) * 512
    # Reading "cpu MHz" interrupts every core on kernels before 5.18, so only now and then
    mhz = re.findall(r"^cpu MHz\s*:\s*([\d.]+)", read_text("/proc/cpuinfo"), re.M) if with_mhz else []
    s["mhz"] = round(statistics.mean(map(float, mhz))) if mhz else ""

    procs, children = {}, {}
    if root:
        for pid in filter(str.isdigit, os.listdir("/proc")):
            try:
                stat = read_text(f"/proc/{pid}/stat")
                f = stat[stat.rindex(")") + 2:].split()
            except (OSError, ValueError):
                continue
            children.setdefault(int(f[1]), []).append(int(pid))
            # utime + stime + cutime + cstime: reaped children's time moves to the parent, so sums stay continuous
            procs[int(pid)] = [sum(int(x) for x in f[11:15]), int(f[17]), int(f[21]) * os.sysconf("SC_PAGE_SIZE"), 0, 0]
        tree, todo = {}, [root]
        while todo:
            pid = todo.pop()
            if pid in procs and pid not in tree:
                tree[pid] = procs[pid]
                todo += children.get(pid, [])
        for pid, v in tree.items():
            try:
                io = dict(line.split(": ") for line in read_text(f"/proc/{pid}/io").splitlines())
                v[3], v[4] = int(io["read_bytes"]), int(io["write_bytes"])
            except (OSError, ValueError, KeyError):
                pass
        procs = tree
    s["procs"] = procs
    return s


def usage_row(prev, cur, t0):
    dt = max(cur["t"] - prev["t"], 1e-3)
    dtot = max(cur["cpu_total"] - prev["cpu_total"], 1)
    pp, cp = prev["procs"], cur["procs"]
    ticks = max(sum(v[0] for v in cp.values()) - sum(v[0] for v in pp.values()), 0)
    io = [sum(max(v[i] - pp.get(pid, [0] * 5)[i], 0) for pid, v in cp.items()) for i in (3, 4)]
    mem = cur["mem"]
    return {
        "time": datetime.datetime.fromtimestamp(cur["t"]).isoformat(timespec="seconds"),
        "elapsed_s": round(cur["t"] - t0, 1), "procs": len(cp), "threads": sum(v[1] for v in cp.values()),
        "cpu_pct": round(ticks / os.sysconf("SC_CLK_TCK") / dt * 100, 1),
        "rss_gb": round(sum(v[2] for v in cp.values()) / 1e9, 3),
        "read_mb_s": round(io[0] / dt / 1e6, 1), "write_mb_s": round(io[1] / dt / 1e6, 1),
        "sys_cpu_pct": round(100 * (1 - (cur["cpu_idle"] - prev["cpu_idle"]) / dtot), 1),
        "iowait_pct": round(100 * (cur["iowait"] - prev["iowait"]) / dtot, 1),
        "steal_pct": round(100 * (cur["steal"] - prev["steal"]) / dtot, 2),
        "mem_used_gb": round((mem["MemTotal"] - mem.get("MemAvailable", 0)) / 1e9, 2),
        "mem_avail_gb": round(mem.get("MemAvailable", 0) / 1e9, 2),
        "cache_gb": round(mem.get("Cached", 0) / 1e9, 2), "dirty_mb": round(mem.get("Dirty", 0) / 1e6, 1),
        "load1": cur["load1"],
        "disk_read_mb_s": round((cur["disk"][0] - prev["disk"][0]) / dt / 1e6, 1),
        "disk_write_mb_s": round((cur["disk"][1] - prev["disk"][1]) / dt / 1e6, 1),
        "cpu_mhz": cur["mhz"],
    }


class Sampler(threading.Thread):
    """Writes the step's and the machine's CPU, memory and I/O every SAMPLE_SECONDS while a step runs."""

    def __init__(self, c, path):
        super().__init__(daemon=True)
        self.c, self.path, self.halt = c, path, threading.Event()
        self.n, self.peak_cores, self.peak_mem, self.steal = 0, 0.0, 0.0, 0.0

    def run(self):
        if not os.path.exists("/proc/stat"):
            return
        try:
            with open(self.path, "w") as fh:
                fh.write("\t".join(USAGE_COLUMNS) + "\n")
                prev, t0 = None, time.time()
                disks = {d for d in os.listdir("/sys/block") if not d.startswith(("loop", "ram", "zram", "dm-", "md"))}
                while True:
                    proc = self.c.proc
                    cur = snapshot(proc.pid if proc else None, disks, self.n % 30 == 0)
                    if prev:
                        row = usage_row(prev, cur, t0)
                        fh.write("\t".join(str(row[k]) for k in USAGE_COLUMNS) + "\n")
                        fh.flush()
                        self.n += 1
                        self.peak_cores = max(self.peak_cores, row["cpu_pct"] / 100)
                        self.peak_mem = max(self.peak_mem, row["mem_used_gb"])
                        self.steal += row["steal_pct"]
                    prev = cur
                    if self.halt.wait(SAMPLE_SECONDS):
                        break
        except Exception as e:  # sampling must never stop the benchmark
            with open(self.path, "a") as fh:
                fh.write(f"# sampling stopped: {e!r}\n")

    def summary(self):
        if not self.n:
            return {"samples": 0}
        return {"samples": self.n, "peak_cores": round(self.peak_cores, 2),
                "peak_machine_mem_gb": round(self.peak_mem, 2), "mean_steal_pct": round(self.steal / self.n, 2)}


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(8 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def extract_one(tarball, wanted, dest):
    """Extract the first member of a tarball for which wanted(member) is true, as an executable."""
    with tarfile.open(tarball) as tf:
        member = next(m for m in tf.getmembers() if wanted(m))
        with tf.extractfile(member) as src, open(dest, "wb") as dst:
            shutil.copyfileobj(src, dst)
    os.chmod(dest, 0o755)


def load_json(path, default):
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return default


def write_json(path, data, backup=False):
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(data, fh, indent=1)
        fh.flush()
        os.fsync(fh.fileno())
    if backup and os.path.exists(path):
        os.replace(path, path + ".bak")
    os.replace(tmp, path)


def load_state(path):
    """Finished steps so far; refuses to go on if the state exists but can't be read."""
    for candidate in (path, path + ".bak"):
        try:
            with open(candidate) as fh:
                return json.load(fh)
        except FileNotFoundError:
            continue
        except ValueError:
            print(f"{candidate} is unreadable", flush=True)
    if os.path.exists(path) or os.path.exists(path + ".bak"):
        sys.exit(f"{path} and its .bak are unreadable: fix them, or remove both to start over")
    return {}


# ============================================================================
# Step actions
# ============================================================================

def check_machine(c, step):
    flags, model = cpu_flags()
    free_gb = shutil.disk_usage(c.wd).free / 1e9
    ec2 = ec2_metadata()
    info = {"cpu": model or platform.processor(), "machine": platform.machine(),
            "cores": usable_cores(), "host_cores": os.cpu_count(), "cgroup_cpus": cgroup_cpus(),
            "ram_gb": round(ram_mb() / 1024, 1), "free_disk_gb": round(free_gb), "variant": c.cfg["variant"],
            "kernel": platform.release(), "host": platform.node(),
            "instance_type": ec2.get("instance-type"), "zone": ec2.get("placement/availability-zone"),
            "lifecycle": ec2.get("instance-life-cycle")}
    c.note(json.dumps(info))
    save_machine_details(c, ec2)
    if info["cgroup_cpus"] and info["cgroup_cpus"] < info["cores"]:
        c.note(f"WARNING: the container may only use {info['cgroup_cpus']} of {info['cores']} CPUs; "
               "runs with more threads than that measure contention")
    if free_gb < 150:
        c.note(f"WARNING: only {free_gb:.0f} GB free in {c.wd}; the run needs about 150 GB")
    if ram_mb() < 48 * 1024:
        c.note("WARNING: less than 48 GB of RAM; Qualimap and the 32-thread runs may not fit")
    if platform.system() != "Linux":
        raise StepFailed("this benchmark runs on Linux only")
    return info


def save_machine_details(c, ec2):
    dest = f"{c.results}/machine"
    os.makedirs(dest, exist_ok=True)
    commands = {
        "lscpu": ["lscpu"], "free": ["free", "-b"], "df": ["df", "-hT", c.wd], "findmnt": ["findmnt", "-T", c.wd],
        "lsblk": ["lsblk", "-o", "NAME,SIZE,ROTA,TYPE,FSTYPE,MOUNTPOINT,MODEL"], "uname": ["uname", "-a"],
        "ulimit": ["bash", "-c", "ulimit -a"], "python": [sys.executable, "--version"],
        "git": ["git", "-C", ROOT, "log", "-1", "--format=%H %cd %s"], "git-status": ["git", "-C", ROOT, "status"],
    }
    for name, cmd in commands.items():
        try:
            out = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
            text = out.stdout + out.stderr
        except (OSError, subprocess.TimeoutExpired) as e:
            text = repr(e)
        with open(f"{dest}/{name}.txt", "w") as fh:
            fh.write(text)
    for src in ("/proc/cpuinfo", "/proc/meminfo", "/etc/os-release", "/sys/fs/cgroup/cpu.max",
                "/sys/fs/cgroup/memory.max", "/sys/kernel/mm/transparent_hugepage/enabled",
                "/proc/sys/vm/swappiness"):
        try:
            shutil.copyfile(src, f"{dest}/{src.strip('/').replace('/', '_')}.txt")
        except OSError:
            pass
    write_json(f"{dest}/ec2.json", ec2)


def get_micromamba(c, step):
    arch = "linux-aarch64" if platform.machine() in ("aarch64", "arm64") else "linux-64"
    tarball = f"{c.wd}/tools/micromamba.tar.bz2"
    c.download(f"https://micro.mamba.pm/api/micromamba/{arch}/latest", tarball)
    extract_one(tarball, lambda m: m.name == "bin/micromamba", c.mm)
    os.makedirs(c.mamba_root, exist_ok=True)
    with open(f"{c.mamba_root}/.mambarc", "w") as fh:
        fh.write("channels:\n  - conda-forge\n  - bioconda\nchannel_priority: strict\n")
    c.sh([c.mm, "--version"])


def create_env(c, name, specs):
    prefix = c.env_dir(name)
    shutil.rmtree(prefix, ignore_errors=True)
    help_text = subprocess.run([c.mm, "create", "--help"], capture_output=True, text=True, env=c.env).stdout
    rc = ["--rc-file", f"{c.mamba_root}/.mambarc"] if "--rc-file" in help_text else []
    c.sh([c.mm, "create", "-y", "-q", "-p", prefix] + rc + ["-c", "conda-forge", "-c", "bioconda"] + specs)
    os.makedirs(f"{c.results}/envs", exist_ok=True)
    c.sh([c.mm, "list", "-p", prefix], out=f"{c.results}/envs/{name}.txt")


def make_env(name, specs):
    return lambda c, step: create_env(c, name, specs)


def get_rustqc(source, label):
    """Build RustQC from this checkout, or fetch a release by tag, or copy a binary."""

    def run(c, step):
        dest = c.binary(label)
        variant = c.cfg["variant"]
        if source == "build":
            create_env(c, "build", BUILD_ENV)
            arch = "aarch64" if platform.machine() in ("aarch64", "arm64") else "x86_64"
            triple = f"{arch}-unknown-linux-gnu"
            for linker in (f"{c.env_dir('build')}/bin/{arch}-conda-linux-gnu-{cc}" for cc in ("cc", "gcc")):
                if os.path.exists(linker):
                    c.env[f"CARGO_TARGET_{triple.upper().replace('-', '_')}_LINKER"] = linker
                    break
            cmd = [c.mm, "run", "-p", c.env_dir("build"), "cargo", "build", "--release", "--locked",
                   "--manifest-path", f"{ROOT}/Cargo.toml"]
            if VARIANT_CPU.get(variant):
                cmd += ["--config", f"target.'{triple}'.rustflags=['-C', 'target-cpu={VARIANT_CPU[variant]}']"]
            c.sh(cmd)
            shutil.copy2(f"{ROOT}/target/release/rustqc", dest)
            git = subprocess.run(["git", "-C", ROOT, "describe", "--always", "--dirty"],
                                 capture_output=True, text=True).stdout.strip()
            origin = f"built from {ROOT} ({git or 'no git'}) for {variant}"
        elif os.path.isfile(source):
            shutil.copy2(source, dest)
            origin = f"copied from {source}"
        else:
            tgz = f"{c.wd}/tools/rustqc-{source}-{variant}.tar.gz"
            base = f"{RELEASES}/{source}/rustqc-{variant}.tar.gz"
            if not c.download(base, tgz, missing_ok=True):
                raise StepFailed(f"release {source} has no {variant} build ({base})")
            sums = tgz + ".sha256"
            if c.download(base + ".sha256", sums, missing_ok=True):
                if sha256_file(tgz) != read_text(sums).split()[0]:
                    os.remove(tgz)
                    raise StepFailed(f"checksum mismatch for {tgz}")
            extract_one(tgz, lambda m: os.path.basename(m.name) == "rustqc", dest)
            origin = f"release {source}, {variant} build"
        os.chmod(dest, 0o755)
        version = subprocess.run([dest, "--version"], capture_output=True, text=True).stdout.strip()
        c.note(f"{label}: {version}, {origin}")
        return {"label": label, "version": version, "origin": origin}

    return run


def download_to(url, dest):
    def run(c, step):
        c.download(url, dest)
        return {"bytes": os.path.getsize(dest), "sha256": sha256_file(dest), "url": url}

    return run


def get_nfcore_scripts(c, step):
    c.download(f"{BENCH_RAW}/bin/gtf2bed", c.data["gtf2bed"])
    template = f"{c.wd}/tools/dupradar.r.template"
    c.download(f"{BENCH_RAW}/modules/nf-core/dupradar/templates/dupradar.r", template)
    text = read_text(template)
    values = {
        "bam": c.data["bam"], "gtf": c.data["gtf"], "task.cpus": "1", "task.ext.args": "null",
        "task.ext.prefix": "null", "task.process": "DUPRADAR", "meta.id": SAMPLE,
        "meta.single_end": "false", "meta.strandedness": "reverse",
    }
    names = "|".join(re.escape(k) for k in sorted(values, key=len, reverse=True))
    text = re.sub(r"(?<!\\)\$\{?(" + names + r")\}?", lambda m: values[m.group(1)], text)
    left = re.findall(r"(?<!\\)\$\{?[A-Za-z_][\w.]*", text)
    if left:
        raise StepFailed(f"unrendered Nextflow variables in the dupRadar template: {sorted(set(left))}")
    with open(c.data["dupradar"], "w") as fh:
        fh.write(text.replace("\\$", "$"))


def chrom_sizes(c, step):
    header = f"{c.cwd}/header.sam"
    c.sh([c.mm, "run", "-p", c.env_dir("core"), "samtools", "view", "-H", c.data["bam"]], out=header)
    with open(c.data["sizes"], "w") as fh:
        for line in read_text(header).splitlines():
            if line.startswith("@SQ"):
                tags = dict(f.split(":", 1) for f in line.split("\t")[1:] if ":" in f)
                fh.write(f"{tags['SN']}\t{tags['LN']}\n")


def timed_run(script, env):
    return lambda c, step: c.timed(script, env)


def per_tool(label, keep):
    def run(c, step):
        cmd = [sys.executable, "-u", f"{ROOT}/scripts/benchmark_per_tool.py",
               "--rustqc", c.binary(label), "--bam", c.data["bam"], "--gtf", c.data["gtf"],
               "--rrna-bed", c.data["rrna"], "--workdir", c.cwd, "--reps", str(c.cfg["reps"]),
               "--threads", str(c.cfg["threads"])]
        if keep:
            cmd.append("--keep-warmup-output")
        c.sh(cmd, path=c.env_dir("core") + "/bin")
        with open(f"{c.cwd}/summary.tsv") as fh:
            rows = {r["config"]: r for r in csv.DictReader(fh, delimiter="\t")}
        top = rows.get(bpt.ALL_TOOLS, {})
        return {k: float(top[k]) for k in ("wall_s", "cpu_s", "cores_used", "max_rss_bytes") if top.get(k)}

    return run


# ============================================================================
# The plan
# ============================================================================

def build_plan(c):
    cfg, d = c.cfg, c.data
    bam, gtf, bed, p = d["bam"], d["gtf"], d["bed"], SAMPLE
    label = cfg["label"]
    steps = []

    def add(name, expected, run, **kw):
        steps.append(Step(name, expected, run, **kw))

    def tool(name, env, threads, script, expected, needs=(), **kw):
        script = "\n".join(line.strip() for line in script.strip().splitlines())
        add(f"upstream/{name}", expected, timed_run(script, env), threads=threads, command=script,
            needs=[f"setup/env-{env}", "upstream/samtools_index"] + list(needs), **kw)

    add("setup/check", 5, check_machine)
    add("setup/micromamba", 60, get_micromamba, retries=3)
    for name, (specs, expected) in ENVS.items():
        add(f"setup/env-{name}", expected, make_env(name, specs), needs=["setup/micromamba"], retries=2,
            command=" ".join(specs))
    add("setup/rustqc", 900 if cfg["rustqc"] == "build" else 60, get_rustqc(cfg["rustqc"], label),
        needs=["setup/micromamba"], retries=1, command=f"rustqc {label}: {cfg['rustqc']}")
    compare = None
    if cfg["compare"] not in (None, "", "none"):
        compare = os.path.basename(cfg["compare"]).lstrip("v")
        add("setup/rustqc-compare", 60, get_rustqc(cfg["compare"], compare), retries=2,
            command=f"rustqc {compare}: {cfg['compare']}")

    add("data/bam", 900, download_to(BAM_URL, bam), retries=2, command=BAM_URL)
    add("data/gtf", 60, download_to(GTF_URL, gtf), retries=2, command=GTF_URL)
    add("data/nf-core-scripts", 10, get_nfcore_scripts, retries=2, command=BENCH_RAW)
    add("data/chrom-sizes", 10, chrom_sizes, needs=["data/bam", "setup/env-core"])
    add("data/rrna-bed", 60, lambda c, s: {"genes": bpt.make_rrna_bed(gtf, d["rrna"])}, needs=["data/gtf"])
    add("data/genebody-bed", 90, lambda c, s: gene_body_bed.main(gtf, d["genebody"]), needs=["data/gtf"])

    add("upstream/samtools_index", 171, timed_run(f"samtools index -@ 2 {bam}", "core"), threads=2,
        needs=["data/bam", "setup/env-core"], command=f"samtools index -@ 2 {bam}")
    gtf2bed = f"perl {d['gtf2bed']} {gtf} > {bed}"
    add("upstream/gtf2bed", 38, timed_run(gtf2bed, "core"), threads=1, command=gtf2bed,
        needs=["data/gtf", "data/nf-core-scripts", "setup/env-core"])

    rustqc_needs = ["setup/rustqc", "setup/env-core", "upstream/samtools_index", "data/gtf", "data/rrna-bed"]
    add(f"rustqc/per-tool-{label}", 4300, per_tool(label, keep=True), needs=rustqc_needs,
        threads=cfg["threads"], command=f"scripts/benchmark_per_tool.py, {cfg['reps']} repeats")
    cores = usable_cores()
    threads = [t for t in (int(x) for x in str(cfg["scaling"]).split(",") if x) if t <= cores]
    for rep in range(1, cfg["reps"] + 1):
        for t in threads:
            script = f"{c.binary(label)} rna {bam} --gtf {gtf} -t {t} -s reverse -p -o out"
            add(f"rustqc/scaling-t{t:02d}-rep{rep}", 300 + 600 / t, timed_run(script, None),
                needs=rustqc_needs, threads=t, cleanup=["out"], command=script, keep=False)

    tool("samtools_idxstats", "core", 1, f"samtools idxstats --threads 0 {bam} > {p}.idxstats", 16)
    tool("samtools_flagstat", "core", 1, f"samtools flagstat --threads 1 {bam} > {p}.flagstat", 185)
    tool("samtools_stats", "core", 1, f"samtools stats --threads 1 {bam} > {p}.stats", 588)
    tool("featurecounts", "subread", 6, "featureCounts -B -C -g gene_biotype -t exon --tmpDir \"$TMPDIR\" "
         f"-p -T 6 -a {gtf} -s 2 -o {p}.featureCounts.tsv {bam}", 183, ["data/gtf"])
    rseqc = ["upstream/gtf2bed"]
    tool("bam_stat", "rseqc", 1, f"bam_stat.py -i {bam} > {p}.bam_stat.txt", 731)
    tool("infer_experiment", "rseqc", 1, f"infer_experiment.py -i {bam} -r {bed} > {p}.infer_experiment.txt",
         709, rseqc)
    tool("inner_distance", "rseqc", 1, f"""
        inner_distance.py -i {bam} -r {bed} -o {p} > stdout.txt
        head -n 2 stdout.txt > {p}.inner_distance_mean.txt""", 105, rseqc)
    tool("junction_annotation", "rseqc", 1,
         f"junction_annotation.py -i {bam} -r {bed} -o {p} 2> {p}.junction_annotation.log", 651, rseqc)
    tool("junction_saturation", "rseqc", 1, f"junction_saturation.py -i {bam} -r {bed} -o {p}", 874, rseqc)
    tool("read_distribution", "rseqc", 1, f"read_distribution.py -i {bam} -r {bed} > {p}.read_distribution.txt",
         792, rseqc)
    tool("read_duplication", "rseqc", 1, f"read_duplication.py -i {bam} -o {p}", 1981)
    tool("read_gc", "rseqc", 1, f"read_GC.py -i {bam} -o {p}", 400)
    tool("split_bam", "rseqc", 1, f"split_bam.py -i {bam} -r {d['rrna']} -o {p} > {p}.split_bam.txt", 900,
         ["data/rrna-bed"], cleanup=["*.bam"])
    tool("preseq", "preseq", 1,
         f"preseq lc_extrap -verbose -bam -seed 408 -seg_len 100000000 -pe -output {p}.lc_extrap.txt {bam}", 2349)
    tracks = {"combined": "-split", "forward": "-split -du -strand +", "reverse": "-split -du -strand -"}
    bigwig = "\n".join(
        f'bedtools genomecov -ibam {bam} -bg {args} | LC_ALL=C sort -k1,1 -k2,2n -T "$TMPDIR" > {p}.{t}.bedGraph\n'
        f"bedClip {p}.{t}.bedGraph {d['sizes']} {p}.{t}.clip.bedGraph\n"
        f"bedGraphToBigWig {p}.{t}.clip.bedGraph {d['sizes']} {p}.{t}.bigWig"
        for t, args in tracks.items())
    tool("bigwig", "core", 1, bigwig, 3600, ["data/chrom-sizes"], cleanup=["*.bedGraph"])
    sorted_bam = f"{c.work}/upstream__samtools_sort_n/{p}.namesorted.bam"
    tool("samtools_sort_n", "core", 6, f'samtools sort -n -@ 6 -T "$TMPDIR/sort_n" -o {sorted_bam} {bam}', 736)
    mem = min(29491, int(ram_mb() * 0.6)) or 29491
    tool("qualimap", "qualimap", 1, f"""
        unset DISPLAY
        mkdir -p tmp
        export _JAVA_OPTIONS=-Djava.io.tmpdir=$PWD/tmp
        qualimap --java-mem-size={mem}M rnaseq --sorted -p strand-specific-reverse \\
            -bam {sorted_bam} -gtf {gtf} -pe -outdir {p}""",
         2998, ["upstream/samtools_sort_n", "data/gtf"], cleanup=["tmp"])
    tool("dupradar", "dupradar", 1, f"Rscript {d['dupradar']}", 8064, ["data/nf-core-scripts", "data/gtf"])

    if compare:
        add(f"rustqc/per-tool-{compare}", 5900, per_tool(compare, keep=False),
            needs=["setup/rustqc-compare", "setup/env-core", "upstream/samtools_index", "data/rrna-bed"],
            threads=cfg["threads"], command=f"scripts/benchmark_per_tool.py, {cfg['reps']} repeats")
    tool("tin", "rseqc", 1, f"tin.py -i {bam} -r {bed}", 35100, rseqc, timeout=40 * 3600)
    tool("genebody_coverage", "rseqc", 1, f"geneBody_coverage.py -i {bam} -r {d['genebody']} -o {p}", 2700,
         ["data/genebody-bed"], timeout=12 * 3600)
    return steps


# ============================================================================
# Running
# ============================================================================

def run_step(c, step):
    rec = {"status": "running", "started": datetime.datetime.now().isoformat(timespec="seconds"),
           "started_ts": time.time(), "attempts": c.state.get(step.name, {}).get("attempts", 0) + 1}
    c.state[step.name] = rec
    c.save_state()
    c.cwd = f"{c.work}/{safe(step.name)}"
    for d in (c.cwd, c.tmp):
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
    c.log = f"{c.results}/logs/{safe(step.name)}.log"
    open(c.log, "w").close()
    c.step_started = time.time()
    c.note(f"start {step.name} (expected ~{hms(step.expected)})")
    sampler = Sampler(c, f"{c.results}/usage/{safe(step.name)}.tsv")
    sampler.start()
    try:
        status, metrics, error = attempt(c, step)
    finally:
        sampler.halt.set()
        sampler.join(timeout=30)
    rec.update(status=status, elapsed=round(time.time() - c.step_started, 1),
               ended=datetime.datetime.now().isoformat(timespec="seconds"), metrics=metrics,
               usage=sampler.summary())
    if os.path.exists(f"{c.cwd}/.time"):
        shutil.copy2(f"{c.cwd}/.time", f"{c.results}/logs/{safe(step.name)}.time")
    if error:
        rec["error"] = error
    if step.threads:
        rec["threads"] = step.threads
    c.save_state()
    if status == "done":
        if step.keep and step.phase in SCALED_PHASES:
            keep_outputs(c, step)
        for pattern in step.cleanup:
            for path in glob.glob(os.path.join(c.cwd, pattern)):
                shutil.rmtree(path) if os.path.isdir(path) else os.remove(path)
    verb = {"done": "finished", "failed": "failed", "pending": "interrupted"}[status]
    c.note(f"{verb} {step.name} after {hms(rec['elapsed'])}" + (f": {error}" if status == "failed" else ""))
    c.log = None
    report(c)


def attempt(c, step):
    """Run a step, retrying if it allows; returns (status, metrics, error)."""
    error = None
    for n in range(step.retries + 1):
        c.deadline = time.time() + step.timeout
        try:
            return "done", step.run(c, step) or {}, None
        except Interrupted:
            return "pending", {}, "interrupted"
        except Exception as e:  # a failed step must not stop the rest
            error = str(e) or type(e).__name__
            with open(c.log, "a") as fh:
                traceback.print_exc(file=fh)
        if n < step.retries and not c.stopping:
            c.note(f"{step.name} failed ({error}); retrying")
            c.deadline = time.time() + step.timeout
            try:
                sleep(c, 60 * (n + 1))
            except Interrupted:
                return "pending", {}, "interrupted"
    return ("pending", {}, "interrupted") if c.stopping else ("failed", {}, error)


def report(c):
    try:
        write_results(c)
    except Exception as e:  # a reporting bug must not stop the benchmark
        c.note(f"could not write results: {e!r}\n{traceback.format_exc()}")


def keep_outputs(c, step):
    dest = f"{c.results}/outputs/{safe(step.name)}"
    for root, _, files in os.walk(c.cwd):
        for f in files:
            src = os.path.join(root, f)
            if f == ".time" or os.path.getsize(src) > KEEP_MAX_BYTES:
                continue
            target = os.path.join(dest, os.path.relpath(src, c.cwd))
            os.makedirs(os.path.dirname(target), exist_ok=True)
            shutil.copy2(src, target)


def progress_line(c):
    plan = [s for s in load_json(f"{c.results}/plan.json", {}).get("steps", []) if s["selected"]]
    left = sum(estimate(plan, c.state, time.time(), True).values())
    done = sum(1 for s in plan if c.state.get(s["name"], {}).get("status") == "done")
    return f"{done}/{len(plan)} steps done; about {hms(left)} to go, finishing ~{when(time.time() + left)}"


def cmd_run(args):
    wd = os.path.abspath(args.workdir)
    cfg = merged_config(args, wd)
    pidfile = f"{wd}/runner.pid"
    old = runner_pid(wd)
    if old:
        sys.exit(f"already running as pid {old}")
    write_json(pidfile, {"pid": os.getpid(), "boot": boot_id()})
    try:
        run_plan(args, wd, cfg)
    finally:
        try:
            os.remove(pidfile)
        except OSError:
            pass


def run_plan(args, wd, cfg):
    c = Ctx(wd, cfg)
    write_json(f"{c.results}/config.json", cfg)
    plan = build_plan(c)
    selected = {s.name for s in plan if is_selected(s.name, args)}
    for s in plan:
        rec = c.state.get(s.name)
        if rec and (rec["status"] != "done" or matches(s.name, args.redo, False)):
            rec["status"] = "pending"
    c.save_state()
    first = load_json(f"{c.results}/plan.json", {}).get("started", time.time())
    write_json(f"{c.results}/plan.json", {
        "started": first, "pid": os.getpid(), "workdir": wd,
        "steps": [{"name": s.name, "phase": s.phase, "expected": s.expected, "selected": s.name in selected}
                  for s in plan]})

    def stop(signum, frame):
        c.stopping = True

    for sig in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        signal.signal(sig, stop)

    c.note(f"RustQC benchmark in {wd}, {len(selected)} steps selected; {progress_line(c)}")
    for step in plan:
        if c.stopping:
            break
        if step.name not in selected or c.state.get(step.name, {}).get("status") == "done":
            continue
        missing = [n for n in step.needs if c.state.get(n, {}).get("status") != "done"]
        if missing:
            c.state[step.name] = {"status": "skipped", "error": "needs " + ", ".join(missing)}
            c.save_state()
            c.note(f"skip {step.name}: needs {', '.join(missing)}")
            continue
        try:
            run_step(c, step)
        except Exception as e:  # e.g. a full disk: record it and carry on with the next step
            c.note(f"runner error in {step.name}: {e!r}\n{traceback.format_exc()}")
            c.state[step.name] = dict(c.state.get(step.name, {}), status="failed", error=f"runner error: {e!r}")
            c.proc = c.log = None
            try:
                c.save_state()
            except OSError:
                pass
        c.note(progress_line(c))
    report(c)
    c.note("stopped; run `start` to carry on" if c.stopping else f"finished: {c.results}/summary.md")
    if not c.stopping:
        try:
            c.note(f"all results in {make_archive(wd)}")
        except (OSError, tarfile.TarError) as e:
            c.note(f"could not write the results archive: {e}")


def is_selected(name, args):
    return matches(name, args.only, True) and not matches(name, args.skip, False)


def matches(name, patterns, default):
    if not patterns:
        return default
    return any(p in name for p in patterns.split(","))


# ============================================================================
# Results
# ============================================================================

def write_results(c):
    plan = build_plan_names(c)
    rows, scaling = [], {}
    for name in plan:
        rec = c.state.get(name)
        if not rec:
            continue
        m, u = rec.get("metrics") or {}, rec.get("usage") or {}
        rows.append([name, rec.get("status", ""), rec.get("started", ""), rec.get("elapsed", ""),
                     m.get("wall_s", ""), m.get("cpu_s", ""), m.get("cores_used", ""),
                     f"{m['max_rss_bytes'] / 1e9:.2f}" if m.get("max_rss_bytes") else "",
                     u.get("peak_cores", ""), u.get("peak_machine_mem_gb", ""), u.get("mean_steal_pct", ""),
                     rec.get("threads", ""), rec.get("error", "")])
        hit = re.match(r"rustqc/scaling-t(\d+)-rep\d+$", name)
        if hit and rec.get("status") == "done" and m.get("wall_s"):
            scaling.setdefault(int(hit.group(1)), []).append(m)
    with open(f"{c.results}/steps.tsv", "w") as fh:
        fh.write("step\tstatus\tstarted\telapsed_s\twall_s\tcpu_s\tcores_used\tmax_rss_gb\tpeak_cores\t"
                 "peak_machine_mem_gb\tmean_steal_pct\tthreads\terror\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    with open(f"{c.results}/inputs.sha256", "w") as fh:
        for name in ("data/bam", "data/gtf"):
            m = c.state.get(name, {}).get("metrics") or {}
            if m.get("sha256"):
                fh.write(f"{m['sha256']}  {os.path.basename(m['url'])}\t{m['bytes']} bytes\t{m['url']}\n")

    med = {}
    for t, ms in sorted(scaling.items()):
        med[t] = {k: statistics.median(m[k] for m in ms if k in m)
                  for k in ("wall_s", "cpu_s", "max_rss_bytes") if any(k in m for m in ms)}
        med[t]["n"] = len(ms)
    with open(f"{c.results}/rustqc_scaling.tsv", "w") as fh:
        fh.write("threads\tn\twall_s\tcpu_s\tmax_rss_gb\tspeedup\n")
        base = med.get(1, {}).get("wall_s")
        for t, m in med.items():
            speed = f"{base / m['wall_s']:.2f}" if base and m.get("wall_s") else ""
            fh.write(f"{t}\t{m['n']}\t{m.get('wall_s', 0):.1f}\t{m.get('cpu_s', 0):.1f}\t"
                     f"{m.get('max_rss_bytes', 0) / 1e9:.2f}\t{speed}\n")

    write_summary(c, plan, med)
    publish(c)


def build_plan_names(c):
    return [s["name"] for s in load_json(f"{c.results}/plan.json", {}).get("steps", [])]


def write_summary(c, plan, med):
    machine = c.state.get("setup/check", {}).get("metrics") or {}
    lines = [f"# RustQC benchmark, {datetime.date.today()}", ""]
    if machine:
        lines += [f"{machine.get('instance_type') or 'Unknown instance type'}: {machine.get('cpu')}, "
                  f"{machine.get('cores')} cores, {machine.get('ram_gb')} GB RAM "
                  f"({machine.get('host')}, kernel {machine.get('kernel')}).", ""]
    for name in plan:
        if name.startswith("setup/rustqc"):
            m = c.state.get(name, {}).get("metrics") or {}
            if m:
                lines.append(f"- RustQC {m.get('label')} (`{m.get('version')}`): {m.get('origin')}")
    lines += ["", "## Upstream tools, as nf-core/rnaseq runs them", "",
              "| Step | Threads | Wall | CPU time | Peak RSS |", "| --- | ---: | ---: | ---: | ---: |"]
    wall = cpu = 0.0
    for name in plan:
        rec = c.state.get(name, {})
        if not name.startswith("upstream/") or rec.get("status") != "done":
            continue
        m = rec.get("metrics") or {}
        wall += m.get("wall_s", 0)
        cpu += m.get("cpu_s", 0)
        lines.append(f"| {name[9:]} | {rec.get('threads', '')} | {clock(m.get('wall_s', 0))} | "
                     f"{clock(m.get('cpu_s', 0))} | {m.get('max_rss_bytes', 0) / 1e9:.2f} GB |")
    lines += [f"| **Total** | | **{clock(wall)}** | **{clock(cpu)}** | |", ""]

    lines += ["## RustQC, every tool, by thread count (median)", "",
              "| Threads | Runs | Wall | CPU time | Peak RSS | Speedup |",
              "| ---: | ---: | ---: | ---: | ---: | ---: |"]
    base = med.get(1, {}).get("wall_s")
    for t, m in med.items():
        speed = f"{base / m['wall_s']:.1f}x" if base and m.get("wall_s") else ""
        lines.append(f"| {t} | {m['n']} | {clock(m.get('wall_s', 0))} | {clock(m.get('cpu_s', 0))} | "
                     f"{m.get('max_rss_bytes', 0) / 1e9:.1f} GB | {speed} |")
    lines.append("")

    for name in plan:
        summary = f"{c.work}/{safe(name)}/summary.md"
        if name.startswith("rustqc/per-tool-") and c.state.get(name, {}).get("status") == "done":
            try:
                table = read_text(summary)
            except OSError:
                continue
            lines += [f"## RustQC {name.split('per-tool-')[1]}, each tool on its own "
                      f"({c.cfg['threads']} threads, median of {c.cfg['reps']})", "", table]

    bad = [(n, c.state[n]) for n in plan if c.state.get(n, {}).get("status") in ("failed", "skipped")]
    if bad:
        lines += ["## Failed or skipped", ""]
        lines += [f"- {n}: {r['status']}, {r.get('error', '')}" for n, r in bad]
    with open(f"{c.results}/summary.md", "w") as fh:
        fh.write("\n".join(lines) + "\n")


def publish(c):
    """Copy new or changed result files to --publish; each copy to a bucket mount is a full upload."""
    dest = c.cfg.get("publish")
    if not dest:
        return
    try:
        for root, _, files in os.walk(c.results):
            for f in files:
                src = os.path.join(root, f)
                target = os.path.join(dest, os.path.relpath(src, c.results))
                st = os.stat(src)
                try:
                    old = os.stat(target)
                    if old.st_size == st.st_size and old.st_mtime >= st.st_mtime:
                        continue
                except OSError:
                    os.makedirs(os.path.dirname(target), exist_ok=True)
                shutil.copy2(src, target)
    except OSError as e:
        print(f"could not copy results to {dest}: {e}", flush=True)


# ============================================================================
# Commands: start, watch, status, stop, plan
# ============================================================================

def make_archive(wd):
    """Pack results/ into one tar.gz beside it, and copy that to --publish."""
    dest = f"{wd}/rustqc-benchmark-results.tar.gz"
    with tarfile.open(dest + ".tmp", "w:gz") as tf:
        tf.add(f"{wd}/results", arcname="rustqc-benchmark-results")
    os.replace(dest + ".tmp", dest)
    publish_dir = load_json(f"{wd}/config.json", {}).get("publish")
    if publish_dir:
        shutil.copy2(dest, publish_dir)
    return dest


def merged_config(args, wd, save=True):
    """Options saved by the first run, overridden by any given now."""
    path = f"{wd}/config.json"
    cfg = dict(DEFAULTS)
    cfg.update(load_json(path, {}))
    for key in DEFAULTS:
        value = getattr(args, key, None)
        if value is not None:
            cfg[key] = value
    if not cfg["label"]:
        cfg["label"] = re.search(r'^version\s*=\s*"([^"]+)"', read_text(f"{ROOT}/Cargo.toml"), re.M).group(1)
    if not cfg["variant"]:
        cfg["variant"] = release_variant()
    if save:
        os.makedirs(f"{wd}/results", exist_ok=True)
        write_json(path, cfg)
    return cfg


def cmd_start(args):
    wd = os.path.abspath(args.workdir)
    merged_config(args, wd)
    pid = runner_pid(wd)
    if pid:
        print(f"already running as pid {pid}")
    else:
        cmd = [sys.executable, "-u", os.path.abspath(__file__), "run", "--workdir", wd]
        for flag in ("only", "skip", "redo"):
            if getattr(args, flag):
                cmd += [f"--{flag}", getattr(args, flag)]
        with open(f"{wd}/results/runner.log", "a") as log:
            subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                             start_new_session=True, cwd=wd)
        print(f"started; log in {wd}/results/runner.log")
        time.sleep(3)
    if not args.no_watch:
        cmd_watch(args)


def render(wd):
    results = f"{wd}/results"
    info = load_json(f"{results}/plan.json", {})
    plan, state = info.get("steps", []), load_json(f"{results}/state.json", {})
    pid = runner_pid(wd)
    running = bool(pid)
    now = time.time()
    if not plan:
        return f"Nothing in {wd} yet. Run `start`."
    left = estimate(plan, state, now, running)
    sel = [s for s in plan if s["selected"]]

    def status(s):
        return state.get(s["name"], {}).get("status", "pending")

    done = sum(status(s) == "done" for s in sel)
    failed = [s for s in sel if status(s) in ("failed", "skipped")]

    out = [f"RustQC benchmark in {wd}: " + (f"running (pid {pid})" if running else "not running"),
           f"Started {when(info['started'])}, {hms(now - info['started'])} ago. "
           f"{done} of {len(sel)} steps done, {len(failed)} failed or skipped."]
    total_left = sum(left.values())
    if running and total_left:
        out.append(f"Estimated finish: {when(now + total_left)}, in about {hms(total_left)}.")
    elif not running and done + len(failed) < len(sel):
        out.append("Stopped before the end: run `start` to carry on.")
    else:
        out.append(f"Finished. Results: {results}/summary.md; everything in {wd}/rustqc-benchmark-results.tar.gz")
    out += ["", f"  {'phase':10} {'done':>7} {'failed':>7} {'time so far':>12} {'to go':>10}"]
    for phase in dict.fromkeys(s["phase"] for s in sel):
        ph = [s for s in sel if s["phase"] == phase]
        spent = sum(state.get(s["name"], {}).get("elapsed") or 0 for s in ph)
        nfail = sum(status(s) in ("failed", "skipped") for s in ph)
        ndone = sum(status(s) == "done" for s in ph)
        out.append(f"  {phase:10} {f'{ndone}/{len(ph)}':>7} {nfail or '':>7} {clock(spent):>12} "
                   f"{('~' + hms(left[phase])) if left.get(phase) else '':>10}")
    current = next((s for s in sel if status(s) == "running"), None)
    if current and running:
        rec = state[current["name"]]
        out += ["", f"Now: {current['name']}, {hms(now - rec['started_ts'])} of ~{hms(current['expected'])}"]
        out += ["    " + line[:150] for line in tail(f"{results}/logs/{safe(current['name'])}.log", 3)]
    if failed:
        out += ["", "Failed or skipped (rerun with `start`):"]
        out += [f"  {s['name']}: {state[s['name']].get('error', '')[:120]}" for s in failed]
    return "\n".join(out)


def tail(path, n):
    try:
        with open(path, "rb") as fh:
            fh.seek(0, 2)
            fh.seek(max(0, fh.tell() - 8192))
            lines = fh.read().decode(errors="replace").replace("\r", "\n").splitlines()
    except OSError:
        return []
    return [line for line in lines if line.strip()][-n:]


def cmd_watch(args):
    wd = os.path.abspath(args.workdir)
    try:
        while True:
            text = render(wd)
            sys.stdout.write("\033[H\033[2J" + text + "\n\n(Ctrl-C stops watching; the run carries on)\n")
            sys.stdout.flush()
            if not runner_pid(wd):
                return
            time.sleep(10)
    except KeyboardInterrupt:
        print()


def cmd_status(args):
    print(render(os.path.abspath(args.workdir)))


def cmd_stop(args):
    wd = os.path.abspath(args.workdir)
    pid = runner_pid(wd)
    if not pid:
        sys.exit("not running")
    os.kill(pid, signal.SIGTERM)
    print(f"asked pid {pid} to stop; it stops the current step and exits")


def cmd_archive(args):
    print(make_archive(os.path.abspath(args.workdir)))


def cmd_plan(args):
    wd = os.path.abspath(args.workdir)
    c = Ctx(wd, merged_config(args, wd, save=False))
    plan = build_plan(c)
    total, shown = 0.0, 0
    for s in plan:
        if not is_selected(s.name, args):
            continue
        total += s.expected
        shown += 1
        print(f"{s.name:36} ~{hms(s.expected):>7}  {s.threads or '':>2}  {(s.command or '').splitlines()[0][:110]}"
              if s.command else f"{s.name:36} ~{hms(s.expected):>7}")
    print(f"\n{shown} steps, about {hms(total)} in all")


def main():
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--workdir", default="rustqc-benchmark", help="where everything goes (default: %(default)s)")
    opts = argparse.ArgumentParser(add_help=False)
    opts.add_argument("--publish", help="also copy results here after each step (e.g. a mounted bucket)")
    opts.add_argument("--rustqc", help="'build' (from this checkout, the default), a release tag or a binary")
    opts.add_argument("--label", help="version label for that RustQC (default: Cargo.toml version)")
    opts.add_argument("--compare", help="release tag or binary to compare with (default v0.2.1; 'none' to skip)")
    opts.add_argument("--variant", help="release build to fetch or match, e.g. linux-x86_64-v3 (default: by CPU)")
    opts.add_argument("--threads", type=int, help="RustQC threads for the per-tool runs (default 8)")
    opts.add_argument("--scaling", help="thread counts for the scaling runs (default 1,2,4,8,12,16,24,32)")
    opts.add_argument("--reps", type=int, help="repeats of each RustQC run (default 3)")
    opts.add_argument("--only", help="run only steps whose names contain one of these (comma-separated)")
    opts.add_argument("--skip", help="skip steps whose names contain one of these (comma-separated)")
    opts.add_argument("--redo", help="rerun finished steps whose names contain one of these")

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    start = sub.add_parser("start", parents=[common, opts], help="run in the background and watch")
    start.add_argument("--no-watch", action="store_true")
    sub.add_parser("run", parents=[common, opts], help="run in the foreground")
    sub.add_parser("watch", parents=[common], help="show live progress")
    sub.add_parser("status", parents=[common], help="print progress once")
    sub.add_parser("stop", parents=[common], help="stop the background run")
    sub.add_parser("plan", parents=[common, opts], help="list the steps")
    sub.add_parser("archive", parents=[common], help="pack the results so far into a tar.gz")
    args = ap.parse_args()
    {"start": cmd_start, "run": cmd_run, "watch": cmd_watch, "status": cmd_status,
     "stop": cmd_stop, "plan": cmd_plan, "archive": cmd_archive}[args.command](args)


if __name__ == "__main__":
    main()
