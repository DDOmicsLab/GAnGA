#!/usr/bin/env python3
"""Measure the CPU and memory a GAnGA run uses (Linux and macOS).

Runs a command (normally the GAnGA snakemake command) and samples every process
it starts, every few seconds. Writes a time series and a summary.

    python scripts/monitor_resources.py --out bench/short_run -- \
        snakemake --use-conda --cores all

Outputs:
    <out>_timeseries.tsv  time, total RSS (GB), CPU in use on the computer (cores), process count
    <out>_processes.tsv   peak RSS for each program name

CPU is measured for the whole computer, so other programs running at the same time are
included. Per-process CPU times are not used: under Rosetta 2 on Apple Silicon they are
reported in the wrong units.
    <out>_summary.txt     wall time, peak memory, peak and mean CPU

To find the smallest computer GAnGA fits on, repeat a run with lower caps in the
'resources' block of config.yaml (max_threads, max_memory_gb) and compare.
"""
import argparse
import os
import platform
import subprocess
import sys
import time

try:
    import psutil
except ImportError:
    sys.exit("psutil is missing: run this inside the 'ganga' conda environment")


def tree(proc):
    try:
        return [proc] + proc.children(recursive=True)
    except psutil.Error:
        return []


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="prefix for the output files")
    ap.add_argument("--interval", type=float, default=5.0, help="seconds between samples (default 5)")
    ap.add_argument("cmd", nargs=argparse.REMAINDER, help="command to run, after --")
    a = ap.parse_args()
    cmd = a.cmd[1:] if a.cmd and a.cmd[0] == "--" else a.cmd
    if not cmd:
        ap.error("give the command to run after --")
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)

    start = time.time()
    ncpu = psutil.cpu_count() or 1
    psutil.cpu_percent(None)
    child = subprocess.Popen(cmd)
    root = psutil.Process(child.pid)
    seen = {}                      # pid -> psutil.Process, so cpu_percent has a baseline
    peak_by_name = {}              # name -> [peak RSS bytes, peak CPU %]
    rows = []
    while child.poll() is None:
        rss = 0
        procs = tree(root)
        for q in procs:
            p = seen.get(q.pid)
            if p is None or not p.is_running():
                p = q
                seen[p.pid] = p
            try:
                with p.oneshot():
                    r = p.memory_info().rss
                    n = p.name()
            except psutil.Error:
                continue
            rss += r
            peak_by_name[n] = max(peak_by_name.get(n, 0), r)
        cpu_cores = psutil.cpu_percent(None) * ncpu / 100.0
        rows.append((time.time() - start, rss / 1024**3, cpu_cores, len(procs)))
        time.sleep(a.interval)
    rc = child.returncode
    wall = time.time() - start

    with open(a.out + "_timeseries.tsv", "w") as f:
        f.write("seconds\trss_gb\tcpu_cores\tprocesses\n")
        for r in rows:
            f.write("%.0f\t%.2f\t%.2f\t%d\n" % r)
    with open(a.out + "_processes.tsv", "w") as f:
        f.write("program\tpeak_rss_gb\n")
        for n, r in sorted(peak_by_name.items(), key=lambda kv: -kv[1]):
            f.write("%s\t%.2f\n" % (n, r / 1024**3))
    busy = [r[2] for r in rows if r[3] > 1]
    lines = [
        "command: " + " ".join(cmd),
        "computer: %s, %s, %d logical CPUs, %.0f GB RAM" % (
            platform.system(), platform.machine(), psutil.cpu_count(), psutil.virtual_memory().total / 1024**3),
        "exit code: %d" % rc,
        "wall time: %.1f min" % (wall / 60),
        "peak memory of all GAnGA processes together: %.1f GB" % max([r[1] for r in rows] or [0]),
        "peak CPU in use on the computer: %.1f cores" % max([r[2] for r in rows] or [0]),
        "mean CPU in use on the computer while jobs ran: %.1f cores" % (sum(busy) / len(busy) if busy else 0),
        "largest programs by peak memory:",
    ]
    for n, r in sorted(peak_by_name.items(), key=lambda kv: -kv[1])[:10]:
        lines.append("  %-24s %6.2f GB" % (n, r / 1024**3))
    text = "\n".join(lines) + "\n"
    open(a.out + "_summary.txt", "w").write(text)
    sys.stdout.write("\n" + text)
    sys.exit(rc)


if __name__ == "__main__":
    main()
