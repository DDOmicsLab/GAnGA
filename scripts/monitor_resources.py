#!/usr/bin/env python3
"""Measure the CPU and memory a GAnGA run uses (Linux and macOS).

Runs a command (normally the GAnGA snakemake command) and samples every process
it starts, every few seconds. Writes a time series and a summary.

    python scripts/monitor_resources.py --out bench/short_run -- \
        snakemake --use-conda --cores all

Outputs:
    <out>_timeseries.tsv  time, total RSS (GB), CPU in use (cores), process count
    <out>_processes.tsv   peak RSS and peak CPU for each program name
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
    child = subprocess.Popen(cmd)
    root = psutil.Process(child.pid)
    seen = {}                      # pid -> psutil.Process, so cpu_percent has a baseline
    peak_by_name = {}              # name -> [peak RSS bytes, peak CPU %]
    rows = []
    while child.poll() is None:
        rss = 0
        cpu = 0.0
        procs = tree(root)
        for q in procs:
            p = seen.get(q.pid)
            if p is None or not p.is_running():
                p = q
                seen[p.pid] = p
                try:
                    p.cpu_percent(None)
                except psutil.Error:
                    pass
                continue
            try:
                with p.oneshot():
                    r = p.memory_info().rss
                    c = p.cpu_percent(None)
                    n = p.name()
            except psutil.Error:
                continue
            rss += r
            cpu += c
            pk = peak_by_name.setdefault(n, [0, 0.0])
            pk[0] = max(pk[0], r)
            pk[1] = max(pk[1], c)
        rows.append((time.time() - start, rss / 1024**3, cpu / 100.0, len(procs)))
        time.sleep(a.interval)
    rc = child.returncode
    wall = time.time() - start

    with open(a.out + "_timeseries.tsv", "w") as f:
        f.write("seconds\trss_gb\tcpu_cores\tprocesses\n")
        for r in rows:
            f.write("%.0f\t%.2f\t%.2f\t%d\n" % r)
    with open(a.out + "_processes.tsv", "w") as f:
        f.write("program\tpeak_rss_gb\tpeak_cpu_cores\n")
        for n, (r, c) in sorted(peak_by_name.items(), key=lambda kv: -kv[1][0]):
            f.write("%s\t%.2f\t%.2f\n" % (n, r / 1024**3, c / 100.0))
    busy = [r[2] for r in rows if r[3] > 1]
    lines = [
        "command: " + " ".join(cmd),
        "computer: %s, %s, %d logical CPUs, %.0f GB RAM" % (
            platform.system(), platform.machine(), psutil.cpu_count(), psutil.virtual_memory().total / 1024**3),
        "exit code: %d" % rc,
        "wall time: %.1f min" % (wall / 60),
        "peak memory of all GAnGA processes together: %.1f GB" % max([r[1] for r in rows] or [0]),
        "peak CPU in use: %.1f cores" % max([r[2] for r in rows] or [0]),
        "mean CPU in use while jobs ran: %.1f cores" % (sum(busy) / len(busy) if busy else 0),
        "largest programs by peak memory:",
    ]
    for n, (r, c) in sorted(peak_by_name.items(), key=lambda kv: -kv[1][0])[:10]:
        lines.append("  %-24s %6.2f GB  %5.1f cores" % (n, r / 1024**3, c / 100.0))
    text = "\n".join(lines) + "\n"
    open(a.out + "_summary.txt", "w").write(text)
    sys.stdout.write("\n" + text)
    sys.exit(rc)


if __name__ == "__main__":
    main()
