#!/usr/bin/env python3
"""
Detect the CPU threads and memory available to GAnGA and decide how many
threads and how much memory each tool may use.

The module is imported by rules/resources.smk, which applies the result to the
loaded config.yaml at the start of every run. It can also be run on its own to
see what GAnGA would use on this computer:

    python scripts/ganga_resources.py                       # summary
    python scripts/ganga_resources.py --config config.yaml  # summary using your config
    python scripts/ganga_resources.py --cores               # usable threads only
    python scripts/ganga_resources.py --mem-mb              # usable memory (MB) only

Detection respects limits that are stricter than the physical machine: CPU
affinity (taskset, numactl), Linux control groups v1 and v2 (Docker, Podman,
systemd slices) and batch schedulers (SLURM, PBS/Torque, SGE and LSF).
At least two threads are always left free for the operating system.
"""

import math
import os
import re
import sys

# ---------------------------------------------------------------------------
# Fixed rules
# ---------------------------------------------------------------------------

MIN_RESERVE_THREADS = 2          # never use the last two threads of a computer
DEFAULT_RESERVE_MEMORY_GB = 2    # memory left free for the operating system

# Upper limit of threads that each tool receives when its threads are "auto".
# None means the tool may use every usable thread. The limits reflect how well
# each program scales on a single bacterial genome; extra threads beyond them
# give little speed-up and only block other jobs that could run in parallel.
TOOL_THREAD_CAP = {
    "fastqc": 4,          # FastQC uses one thread per input file (2-4 files per genome)
    "Trimmomatic": 8,     # gains flatten beyond about 8 threads
    "Chopper": 8,         # limited by disk input/output
    "Unicycler": None,    # SPAdes assembly scales well
    "Flye": None,         # assembly scales well
    "Minimap2": None,
    "Racon": None,
    "BWA": None,          # bwa mem and samtools sort scale well
    "RagTag": 8,
    "Pilon": 8,           # Pilon multithreading is inefficient beyond about 8
    "checkm": None,       # CheckM2 (DIAMOND) scales well
    "quast": 4,           # a single small genome does not benefit from more
    "fastANI": 8,
    "Barrnap": 4,
    "RGI": 16,
    "Bakta": None,
    "Phigaro": 8,
    "Macsyfinder": 8,
    "antismash": None,
}

# Java heap rules for tools whose memory is set in config.yaml.
# heap = fraction x usable memory, kept between min_gb and max_gb.
JAVA_HEAP_RULES = {
    "Pilon": {"fraction": 0.8, "min_gb": 4, "max_gb": 32},
    "Trimmomatic": {"fraction": 0.5, "min_gb": 1, "max_gb": 4},
}
JVM_OVERHEAD_MB = 512            # memory a Java program needs beyond its heap


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def _read(path):
    """Return the stripped text of a file, or None when it cannot be read."""
    try:
        with open(path) as handle:
            return handle.read().strip()
    except (OSError, ValueError):
        return None


def _positive_int(value):
    """Return value as a positive integer, or None when that is not possible."""
    try:
        number = int(str(value).strip())
    except (TypeError, ValueError):
        return None
    return number if number > 0 else None


def _cgroup_dirs(sysroot, controller):
    """
    Return candidate cgroup directories for this process, from the innermost
    group up to the mount root. Limits on any parent also apply to the process.
    """
    base = os.path.join(sysroot, "sys/fs/cgroup")
    text = _read(os.path.join(sysroot, "proc/self/cgroup")) or ""
    v2_rel, v1_mounts = None, []
    for line in text.splitlines():
        parts = line.split(":", 2)
        if len(parts) != 3:
            continue
        _, controllers, rel = parts
        if controllers == "":
            v2_rel = rel
        elif controller in controllers.split(","):
            v1_mounts.append((controllers, rel))

    candidates = []

    def add_chain(root, rel):
        rel = (rel or "/").strip("/")
        pieces = rel.split("/") if rel else []
        for depth in range(len(pieces), -1, -1):
            candidates.append(os.path.join(root, *pieces[:depth]))

    if os.path.exists(os.path.join(base, "cgroup.controllers")):     # cgroup v2
        add_chain(base, v2_rel)
    for controllers, rel in v1_mounts:                               # cgroup v1
        for name in (controllers, controller):
            root = os.path.join(base, name)
            if os.path.isdir(root):
                add_chain(root, rel)
    if not candidates and os.path.isdir(os.path.join(base, controller)):
        candidates.append(os.path.join(base, controller))
    seen, unique = set(), []
    for path in candidates:
        if path not in seen and os.path.isdir(path):
            seen.add(path)
            unique.append(path)
    return unique


# ---------------------------------------------------------------------------
# Detection
# ---------------------------------------------------------------------------

def detect_cpus(sysroot="/", environ=None):
    """
    Return (threads, source): the number of logical CPU threads this process
    may use, and a short text naming the limit that decided it.
    """
    environ = os.environ if environ is None else environ
    limits = []

    try:
        limits.append((len(os.sched_getaffinity(0)), "CPU affinity"))
    except (AttributeError, OSError):
        limits.append((os.cpu_count() or 1, "operating system"))

    for path in _cgroup_dirs(sysroot, "cpu"):
        cpu_max = _read(os.path.join(path, "cpu.max"))               # cgroup v2
        if cpu_max:
            quota, _, period = cpu_max.partition(" ")
            if quota != "max" and _positive_int(quota) and _positive_int(period):
                limits.append((math.ceil(int(quota) / int(period)), "cgroup v2 CPU quota"))
        quota = _read(os.path.join(path, "cpu.cfs_quota_us"))        # cgroup v1
        period = _read(os.path.join(path, "cpu.cfs_period_us"))
        if _positive_int(quota) and _positive_int(period):
            limits.append((math.ceil(int(quota) / int(period)), "cgroup v1 CPU quota"))

    for variable, label in (("SLURM_CPUS_PER_TASK", "SLURM"),
                            ("SLURM_CPUS_ON_NODE", "SLURM"),
                            ("PBS_NUM_PPN", "PBS"),
                            ("NCPUS", "PBS"),
                            ("NSLOTS", "SGE"),
                            ("LSB_DJOB_NUMPROC", "LSF")):
        value = _positive_int(environ.get(variable))
        if value:
            limits.append((value, label + " allocation"))

    threads, source = min(limits, key=lambda item: item[0])
    return max(1, threads), source


def detect_memory_mb(sysroot="/", environ=None, cpus=None):
    """
    Return (available_mb, total_mb, source): memory that is free to use now,
    the total memory of the machine or allocation, and the limit that decided
    the available value.
    """
    environ = os.environ if environ is None else environ
    total_mb, available = None, []

    meminfo = _read(os.path.join(sysroot, "proc/meminfo"))
    if meminfo:
        fields = dict(re.findall(r"^(\w+):\s+(\d+)\s*kB", meminfo, re.M))
        if "MemTotal" in fields:
            total_mb = int(fields["MemTotal"]) // 1024
        free_kb = fields.get("MemAvailable") or fields.get("MemFree")
        if free_kb:
            available.append((int(free_kb) // 1024, "free system memory"))
    elif sys.platform == "darwin":
        try:
            import subprocess
            out = subprocess.run(["sysctl", "-n", "hw.memsize"], capture_output=True,
                                 text=True, timeout=5).stdout
            total_mb = int(out.strip()) // (1024 * 1024)
            available.append((total_mb, "total system memory (macOS)"))
        except Exception:
            pass

    for path in _cgroup_dirs(sysroot, "memory"):
        limit = _read(os.path.join(path, "memory.max"))              # cgroup v2
        usage = _read(os.path.join(path, "memory.current"))
        stat_key = "inactive_file"
        if limit is None:                                            # cgroup v1
            limit = _read(os.path.join(path, "memory.limit_in_bytes"))
            usage = _read(os.path.join(path, "memory.usage_in_bytes"))
            stat_key = "total_inactive_file"
        limit = _positive_int(limit) if limit and limit != "max" else None
        if limit is None or limit >= 2 ** 60:                        # unlimited
            continue
        used = _positive_int(usage) or 0
        stat = _read(os.path.join(path, "memory.stat")) or ""
        match = re.search(r"^%s (\d+)" % stat_key, stat, re.M)
        if match:                                                    # page cache can be reclaimed
            used = max(0, used - int(match.group(1)))
        limit_mb = limit // (1024 * 1024)
        total_mb = min(total_mb, limit_mb) if total_mb else limit_mb
        available.append((max(0, limit - used) // (1024 * 1024), "container or cgroup memory limit"))

    per_node = _positive_int(environ.get("SLURM_MEM_PER_NODE"))
    per_cpu = _positive_int(environ.get("SLURM_MEM_PER_CPU"))
    if per_node:
        available.append((per_node, "SLURM memory allocation"))
        total_mb = min(total_mb, per_node) if total_mb else per_node
    elif per_cpu and cpus:
        available.append((per_cpu * cpus, "SLURM memory allocation"))
        total_mb = min(total_mb, per_cpu * cpus) if total_mb else per_cpu * cpus

    if not available:
        return None, total_mb, "not detected"
    available_mb, source = min(available, key=lambda item: item[0])
    return available_mb, total_mb, source


# ---------------------------------------------------------------------------
# Planning
# ---------------------------------------------------------------------------

def _gb_setting(value):
    """Return a size setting in GB as a float, or None for 0, empty or 'auto'."""
    if value in (None, "", 0, "0") or str(value).strip().lower() == "auto":
        return None
    match = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*([gGmM]?)[bB]?\s*", str(value))
    if not match:
        raise ValueError("Cannot read the memory value %r; use a number of GB such as 8 or '8G'." % value)
    number = float(match.group(1))
    return number / 1024 if match.group(2).lower() == "m" else number


def plan_resources(settings=None, sysroot="/", environ=None):
    """
    Combine the detected hardware with the 'resources' block of config.yaml and
    return a dictionary describing what GAnGA may use.
    """
    settings = settings or {}
    warnings = []

    detected, cpu_source = detect_cpus(sysroot, environ)
    requested_reserve = _positive_int(settings.get("reserve_threads")) or 0
    reserve = max(MIN_RESERVE_THREADS, requested_reserve)
    if settings.get("reserve_threads") not in (None, "") and requested_reserve < MIN_RESERVE_THREADS:
        warnings.append("reserve_threads was raised to %d, the minimum GAnGA keeps free."
                        % MIN_RESERVE_THREADS)
    usable = detected - reserve
    if usable < 1:
        usable = 1
        warnings.append("Only %d thread(s) were detected, so GAnGA will run with 1 thread and "
                        "cannot keep %d threads free. Expect slow runs." % (detected, reserve))
    max_threads = _positive_int(settings.get("max_threads"))
    if max_threads and max_threads < usable:
        usable = max_threads

    available_mb, total_mb, mem_source = detect_memory_mb(sysroot, environ, cpus=detected)
    reserve_gb = settings.get("reserve_memory_gb")
    reserve_gb = DEFAULT_RESERVE_MEMORY_GB if reserve_gb in (None, "") else float(reserve_gb)
    reserve_mb = int(reserve_gb * 1024)
    if available_mb is None:
        usable_mb = None
        warnings.append("Memory could not be detected; memory limits will not be enforced.")
    else:
        usable_mb = available_mb - reserve_mb
        if usable_mb < 2048:
            usable_mb = max(1024, available_mb // 2)
            warnings.append("Only %.1f GB of memory is free. Close other programs; assembly, "
                            "Pilon and CheckM2 may fail with so little memory." % (available_mb / 1024))
    max_gb = _gb_setting(settings.get("max_memory_gb"))
    if max_gb and usable_mb is not None:
        usable_mb = min(usable_mb, int(max_gb * 1024))
    elif max_gb:
        usable_mb = int(max_gb * 1024)

    return {
        "detected_threads": detected,
        "thread_source": cpu_source,
        "reserve_threads": reserve,
        "usable_threads": usable,
        "total_memory_mb": total_mb,
        "available_memory_mb": available_mb,
        "memory_source": mem_source,
        "reserve_memory_mb": reserve_mb,
        "usable_memory_mb": usable_mb,
        "warnings": warnings,
    }


def tool_threads(tool, requested, usable):
    """Threads for one tool: 'auto' follows TOOL_THREAD_CAP; a number is used up to the usable limit."""
    if requested is None or str(requested).strip().lower() in ("", "auto"):
        cap = TOOL_THREAD_CAP.get(tool)
        return usable if cap is None else max(1, min(usable, cap))
    number = _positive_int(requested)
    if number is None:
        raise ValueError("threads for %s must be 'auto' or a positive whole number, not %r."
                         % (tool, requested))
    return min(number, usable)


def java_memory(tool, requested, usable_mb):
    """
    Return (heap_gb, rule_mem_mb) for a Java tool. 'auto' follows JAVA_HEAP_RULES;
    an explicit value such as '8G' is kept, but never above the usable memory.
    """
    rule = JAVA_HEAP_RULES[tool]
    wanted_gb = _gb_setting(requested)
    if usable_mb is None:                       # memory unknown: keep the user's value or the minimum
        heap_gb = int(wanted_gb or rule["min_gb"])
        return heap_gb, heap_gb * 1024 + JVM_OVERHEAD_MB
    ceiling_gb = max(1, (usable_mb - JVM_OVERHEAD_MB) // 1024)
    if wanted_gb is None:
        heap_gb = int(usable_mb * rule["fraction"] / 1024)
        heap_gb = max(rule["min_gb"], min(rule["max_gb"], heap_gb))
    else:
        heap_gb = max(1, int(wanted_gb))
    heap_gb = int(min(heap_gb, ceiling_gb))
    return heap_gb, min(usable_mb, heap_gb * 1024 + JVM_OVERHEAD_MB)


def apply_to_config(config, sysroot="/", environ=None):
    """
    Replace every 'auto' (and every number that is too large) in
    config['parameters'] with values that fit this computer. The config
    dictionary is changed in place, and the plan is returned and also stored
    in config['ganga_resources'] so that reports can show it.
    """
    plan = plan_resources(config.get("resources") or {}, sysroot, environ)
    usable = plan["usable_threads"]
    params = config.setdefault("parameters", {})

    # Older configs give Trimmomatic options as a plain string.
    trim = params.get("Trimmomatic")
    if not isinstance(trim, dict):
        params["Trimmomatic"] = {"options": (trim or "SLIDINGWINDOW:4:15 MINLEN:36").strip()}
    params["Trimmomatic"].setdefault("options", "SLIDINGWINDOW:4:15 MINLEN:36")

    threads = {}
    for tool in sorted(set(TOOL_THREAD_CAP) | {k for k, v in params.items() if isinstance(v, dict)}):
        entry = params.get(tool)
        if not isinstance(entry, dict):
            continue
        if tool not in TOOL_THREAD_CAP and "threads" not in entry:
            continue                            # tools without a threads setting (e.g. GenoVi)
        entry["threads"] = tool_threads(tool, entry.get("threads"), usable)
        threads[tool] = entry["threads"]

    memory = {}
    for tool in JAVA_HEAP_RULES:
        entry = params.get(tool)
        if not isinstance(entry, dict):
            continue
        heap_gb, rule_mb = java_memory(tool, entry.get("memory"), plan["usable_memory_mb"])
        entry["memory"] = "%dG" % heap_gb       # used as -Xmx<memory>
        entry["mem_mb"] = int(rule_mb)          # Snakemake resource, keeps parallel jobs within memory
        memory[tool] = entry["memory"]

    plan["tool_threads"] = threads
    plan["java_heap"] = memory
    config["ganga_resources"] = plan
    return plan


def limit_snakemake(workflow, plan):
    """
    Lower Snakemake's own limits so that all jobs together never use more than
    the usable threads and memory, even when the user typed --cores all.
    Values are only ever lowered, never raised. Returns a list of messages.
    """
    messages = []
    usable = plan["usable_threads"]

    current = getattr(workflow, "cores", None)
    if current is None or current > usable:
        workflow.global_resources["_cores"] = usable                 # Snakemake 5 to 7
        settings = getattr(workflow, "resource_settings", None)      # Snakemake 8 and later
        if settings is not None and hasattr(settings, "cores"):
            settings.cores = usable
        if current is not None:
            free = plan["detected_threads"] - usable
            messages.append("Snakemake --cores %s was lowered to %d so that %d thread%s stay%s free."
                            % (current, usable, free, "" if free == 1 else "s", "s" if free == 1 else ""))

    usable_mb = plan["usable_memory_mb"]
    if usable_mb is not None:
        existing = workflow.global_resources.get("mem_mb")
        existing = getattr(existing, "value", existing)              # Snakemake 8+ wraps values
        if existing is None or (isinstance(existing, int) and existing > usable_mb):
            workflow.global_resources["mem_mb"] = usable_mb
    return messages


def format_summary(plan):
    """Return a human-readable summary of the plan."""
    def gb(mb):
        return "unknown" if mb is None else "%.1f GB" % (mb / 1024)

    lines = [
        "GAnGA computing resources",
        "  Threads detected : %d (%s)" % (plan["detected_threads"], plan["thread_source"]),
        "  Threads kept free: %d" % (plan["detected_threads"] - plan["usable_threads"]),
        "  Threads usable   : %d" % plan["usable_threads"],
        "  Memory           : %s total, %s free (%s)" % (gb(plan["total_memory_mb"]),
                                                       gb(plan["available_memory_mb"]),
                                                       plan["memory_source"]),
        "  Memory usable    : %s (%s kept free)" % (gb(plan["usable_memory_mb"]),
                                                    gb(plan["reserve_memory_mb"])),
    ]
    if plan.get("tool_threads"):
        lines.append("  Threads per tool : " + ", ".join(
            "%s=%d" % item for item in sorted(plan["tool_threads"].items(), key=lambda x: x[0].lower())))
    if plan.get("java_heap"):
        lines.append("  Java heap        : " + ", ".join(
            "%s=%s" % item for item in sorted(plan["java_heap"].items())))
    for warning in plan["warnings"]:
        lines.append("  WARNING: " + warning)
    return "\n".join(lines)


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser(description="Show the threads and memory GAnGA will use on this computer.")
    parser.add_argument("--config", help="config.yaml to read the 'resources' and 'parameters' blocks from")
    parser.add_argument("--cores", action="store_true", help="print only the usable number of threads")
    parser.add_argument("--mem-mb", action="store_true", help="print only the usable memory in MB")
    args = parser.parse_args(argv)

    config = {}
    if args.config:
        import yaml
        with open(args.config) as handle:
            config = yaml.safe_load(handle) or {}
    if not config.get("parameters"):
        config["parameters"] = {tool: {"threads": "auto"} for tool in TOOL_THREAD_CAP}
        config["parameters"]["Pilon"]["memory"] = "auto"
    plan = apply_to_config(config)

    if args.cores:
        print(plan["usable_threads"])
    elif args.mem_mb:
        print(plan["usable_memory_mb"] if plan["usable_memory_mb"] is not None else "")
    else:
        print(format_summary(plan))
    return 0


if __name__ == "__main__":
    sys.exit(main())
