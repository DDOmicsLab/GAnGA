#!/usr/bin/env python3
"""
Quality checkpoint validator.
Reads metrics from QUAST, CheckM2, or FastANI output and checks against thresholds.
Writes a .done sentinel on pass; exits with code 1 on failure.
"""

import sys
import os
import csv
import json
import argparse
from datetime import datetime

def parse_args():
    p = argparse.ArgumentParser(description="Assembly quality checkpoint validator")
    p.add_argument("--tool",        required=True, choices=["quast", "checkm", "fastani", "pocp", "ezaai"])
    p.add_argument("--input",       required=True, help="Path to tool output file")
    p.add_argument("--sample",      required=True)
    p.add_argument("--stage",       required=True, help="e.g. post_assembly, post_polish")
    p.add_argument("--thresholds",  required=True, help="JSON string of thresholds")
    p.add_argument("--out-pass",    required=True, help="Sentinel file written on PASS")
    p.add_argument("--out-report",  required=True, help="Human-readable report file")
    return p.parse_args()


# ── QUAST ──────────────────────────────────────────────────────────────────────

def parse_quast(tsv_path: str) -> dict:
    """Parse QUAST report.tsv into a flat key→value dict."""
    metrics = {}
    with open(tsv_path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        for row in reader:
            if len(row) >= 2:
                metrics[row[0].strip()] = row[1].strip()
    return metrics

def check_quast(metrics: dict, thresholds: dict) -> tuple[bool, list[str], list[str]]:
    failures, warnings = [], []

    def get(key, cast=float, default=None):
        val = metrics.get(key)
        if val is None:
            return default
        try:
            return cast(val)
        except ValueError:
            return default

    n50          = get("N50")
    num_contigs  = get("# contigs (>= 0 bp)", cast=int)
    genome_frac  = get("Genome fraction (%)")
    misassembl   = get("# misassemblies", cast=int)
    total_len    = get("Total length (>= 0 bp)")
    gc_content   = get("GC (%)")

    # N50
    min_n50 = thresholds.get("min_n50", 50000)
    if n50 is not None and n50 < min_n50:
        failures.append(f"N50 {n50:,.0f} bp is below threshold {min_n50:,} bp")

    # Contig count
    max_contigs = thresholds.get("max_contigs", 500)
    if num_contigs is not None and num_contigs > max_contigs:
        failures.append(f"Contig count {num_contigs} exceeds maximum {max_contigs}")

    # Genome fraction
    min_gf = thresholds.get("min_genome_fraction", 80.0)
    if genome_frac is not None and genome_frac < min_gf:
        failures.append(f"Genome fraction {genome_frac:.1f}% is below threshold {min_gf}%")

    # Misassemblies
    max_mis = thresholds.get("max_misassemblies", 10)
    if misassembl is not None and misassembl > max_mis:
        failures.append(f"Misassemblies ({misassembl}) exceed maximum ({max_mis})")

    # GC content sanity (warn only — species-dependent)
    if gc_content is not None and (gc_content < 20 or gc_content > 80):
        warnings.append(f"GC content {gc_content:.1f}% is outside the expected 20–80% range — verify species")

    passed = len(failures) == 0
    return passed, failures, warnings


# ── CheckM2 ────────────────────────────────────────────────────────────────────

def parse_checkm(tsv_path: str) -> dict:
    """Parse CheckM2 quality_report.tsv (tab-delimited with header)."""
    with open(tsv_path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = list(reader)
    if not rows:
        raise ValueError(f"CheckM2 report is empty: {tsv_path}")
    # Take the first (only) data row
    return rows[0]

def check_checkm(metrics: dict, thresholds: dict) -> tuple[bool, list[str], list[str]]:
    failures, warnings = [], []

    def get(key, cast=float, default=None):
        val = metrics.get(key)
        if val is None:
            return default
        try:
            return cast(val)
        except ValueError:
            return default

    completeness    = get("Completeness")
    contamination   = get("Contamination")
    coding_density  = get("Coding_Density")  # CheckM2 column name

    min_comp  = thresholds.get("min_completeness", 90.0)
    max_cont  = thresholds.get("max_contamination", 5.0)
    min_coding = thresholds.get("min_coding_density", 80.0)

    if completeness is not None and completeness < min_comp:
        failures.append(f"Completeness {completeness:.1f}% is below threshold {min_comp}%")

    if contamination is not None and contamination > max_cont:
        failures.append(f"Contamination {contamination:.1f}% exceeds maximum {max_cont}%")

    if coding_density is not None and coding_density < min_coding:
        warnings.append(f"Coding density {coding_density:.1f}% is below {min_coding}% — possible assembly issue")

    passed = len(failures) == 0
    return passed, failures, warnings


# ── FastANI ────────────────────────────────────────────────────────────────────

def parse_fastani(txt_path: str) -> dict:
    """
    FastANI output format (tab-delimited, no header):
      query  reference  ANI  mapped_fragments  total_fragments
    Returns empty dict if file is empty (no significant similarity found).
    """
    with open(txt_path) as fh:
        lines = [l.strip() for l in fh if l.strip()]
    if not lines:
        return {}
    parts = lines[0].split("\t")
    if len(parts) < 5:
        return {}
    return {
        "query":       parts[0],
        "reference":   parts[1],
        "ANI":         parts[2],
        "mapped_frags": parts[3],
        "total_frags":  parts[4],
    }

def check_fastani(metrics: dict, thresholds: dict) -> tuple[bool, list[str], list[str]]:
    failures, warnings = [], []

    if not metrics:
        failures.append("FastANI produced no output — assembly may be too divergent from reference or fragmented")
        return False, failures, warnings

    ani = float(metrics.get("ANI", 0))
    mapped = int(metrics.get("mapped_frags", 0))
    total  = int(metrics.get("total_frags", 1))
    orth_frac = mapped / total if total > 0 else 0.0

    min_ani  = thresholds.get("min_ani", 95.0)
    min_frac = thresholds.get("min_orthologous_fraction", 0.5)

    if ani < min_ani:
        failures.append(
            f"ANI {ani:.2f}% is below species threshold {min_ani}% — "
            f"assembly may represent a different species"
        )

    if orth_frac < min_frac:
        failures.append(
            f"Orthologous fraction {orth_frac:.2f} ({mapped}/{total} fragments) "
            f"is below threshold {min_frac} — low genome coverage or high divergence"
        )

    passed = len(failures) == 0
    return passed, failures, warnings

# ── POCP ───────────────────────────────────────────────────────────────────────

def parse_pocp(tsv_path: str) -> dict:
    """
    Parse POCP matrix TSV (hoelzer/pocp pipeline output).
    The matrix is symmetric; we want the off-diagonal value between
    the query genome and the reference.
    Format: first column is row label, first row is header.
    Returns the POCP value and the pair it was computed from.
    """
    with open(tsv_path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)           # column names (genome labels)
        rows = list(reader)

    if not rows:
        raise ValueError(f"POCP matrix is empty: {tsv_path}")

    # Collect all off-diagonal values (the matrix may be 2×2 for one pair)
    values = []
    row_labels = [r[0] for r in rows]
    for i, row in enumerate(rows):
        for j, val in enumerate(row[1:], start=1):   # skip row-label column
            if i != (j - 1) and val not in ("", "NA", "-", "nan"):
                try:
                    values.append((row_labels[i], header[j], float(val)))
                except ValueError:
                    pass

    if not values:
        raise ValueError(f"No off-diagonal POCP values found in: {tsv_path}")

    # For a single-pair run there will be exactly two symmetric entries;
    # take the mean (they should be identical or near-identical)
    avg_pocp = sum(v for _, _, v in values) / len(values)
    label_a, label_b, _ = values[0]

    return {
        "POCP": f"{avg_pocp:.4f}",
        "pair": f"{label_a} vs {label_b}",
        "n_pairs": str(len(values)),
        "raw_values": ", ".join(f"{a}/{b}={v:.2f}" for a, b, v in values),
    }


def check_pocp(metrics: dict, thresholds: dict) -> tuple[bool, list[str], list[str]]:
    failures, warnings = [], []

    pocp = float(metrics.get("POCP", 0))
    min_pocp  = thresholds.get("min_pocp", 50.0)
    warn_pocp = thresholds.get("warn_pocp", 70.0)

    if pocp < min_pocp:
        failures.append(
            f"POCP {pocp:.2f}% is below genus threshold {min_pocp}% — "
            f"assembly and reference may belong to different genera"
        )
    elif pocp < warn_pocp:
        warnings.append(
            f"POCP {pocp:.2f}% is below species-cluster threshold {warn_pocp}% — "
            f"verify that assembly and reference are the same species"
        )

    passed = len(failures) == 0
    return passed, failures, warnings


# ── EzAAI ──────────────────────────────────────────────────────────────────────

def parse_ezaai(tsv_path: str) -> dict:
    """
    Parse EzAAI calculate output.
    Tab-delimited with header; columns typically include:
      genome_A  genome_B  AAI  shared_genes  ...
    We take the first data row (single-pair run).
    """
    with open(tsv_path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = list(reader)

    if not rows:
        raise ValueError(f"EzAAI output is empty: {tsv_path}")

    row = rows[0]

    # EzAAI column names can vary slightly by version; try common variants
    aai_value = None
    for candidate in ("AAI", "aai", "AAI_value", "average_AAI"):
        if candidate in row:
            aai_value = row[candidate]
            break

    if aai_value is None:
        raise ValueError(
            f"Could not find AAI column in EzAAI output. "
            f"Columns found: {list(row.keys())}"
        )

    # Shared / total gene counts (informational)
    shared = row.get("shared_genes", row.get("shared", "N/A"))
    total  = row.get("total_genes",  row.get("total",  "N/A"))

    genome_a = row.get("genome_A", row.get("query",     "query"))
    genome_b = row.get("genome_B", row.get("reference", "reference"))

    return {
        "AAI":          aai_value,
        "genome_A":     genome_a,
        "genome_B":     genome_b,
        "shared_genes": shared,
        "total_genes":  total,
    }


def check_ezaai(metrics: dict, thresholds: dict) -> tuple[bool, list[str], list[str]]:
    failures, warnings = [], []

    aai               = float(metrics.get("AAI", 0))
    min_aai           = thresholds.get("min_aai", 70.0)
    species_threshold = thresholds.get("species_threshold", 95.0)

    if aai < min_aai:
        failures.append(
            f"AAI {aai:.2f}% is below genus threshold {min_aai}% — "
            f"assembly and reference appear to belong to different genera"
        )
    elif aai < species_threshold:
        warnings.append(
            f"AAI {aai:.2f}% is below same-species threshold {species_threshold}% — "
            f"assembly may represent a distinct species or subspecies from the reference"
        )

    passed = len(failures) == 0
    return passed, failures, warnings


# ── Report writer ──────────────────────────────────────────────────────────────

def write_report(path, sample, stage, tool, passed, failures, warnings, metrics):
    status = "PASS ✅" if passed else "FAIL ❌"
    lines = [
        f"Quality Checkpoint Report",
        f"=========================",
        f"Sample  : {sample}",
        f"Stage   : {stage}",
        f"Tool    : {tool}",
        f"Status  : {status}",
        f"Date    : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
        "",
    ]
    if failures:
        lines += ["FAILURES (pipeline halted):"]
        lines += [f"  ✗ {f}" for f in failures]
        lines += [""]
    if warnings:
        lines += ["WARNINGS (informational):"]
        lines += [f"  ⚠ {w}" for w in warnings]
        lines += [""]
    lines += ["Raw metrics:"]
    for k, v in metrics.items():
        lines.append(f"  {k}: {v}")

    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


# ── Main ───────────────────────────────────────────────────────────────────────

PARSERS = {
    "quast":  (parse_quast,  check_quast),
    "checkm": (parse_checkm, check_checkm),
    "fastani":(parse_fastani,check_fastani),
    "pocp":   (parse_pocp,   check_pocp),
    "ezaai":  (parse_ezaai,  check_ezaai),
}

def main():
    args = parse_args()
    thresholds = json.loads(args.thresholds)

    parse_fn, check_fn = PARSERS[args.tool]

    try:
        metrics = parse_fn(args.input)
    except Exception as e:
        print(f"ERROR parsing {args.tool} output ({args.input}): {e}", file=sys.stderr)
        sys.exit(1)

    passed, failures, warnings = check_fn(metrics, thresholds)

    write_report(
        args.out_report,
        args.sample, args.stage, args.tool,
        passed, failures, warnings, metrics
    )

    if warnings:
        for w in warnings:
            print(f"[{args.sample}] WARNING: {w}", file=sys.stderr)

    if not passed:
        print(
            f"\n{'='*60}\n"
            f"QUALITY CHECKPOINT FAILED — {args.sample} ({args.stage}, {args.tool})\n"
            f"{'='*60}",
            file=sys.stderr
        )
        for f in failures:
            print(f"  ✗ {f}", file=sys.stderr)
        print(
            f"\nSee full report: {args.out_report}\n"
            f"Pipeline halted. Fix the issues above or adjust thresholds in config.yaml.\n",
            file=sys.stderr
        )
        sys.exit(1)

    # Write sentinel only on success
    os.makedirs(os.path.dirname(args.out_pass), exist_ok=True)
    with open(args.out_pass, "w") as fh:
        fh.write(f"PASS {datetime.now().isoformat()}\n")
    print(f"[{args.sample}] {args.tool} checkpoint PASSED ({args.stage})", file=sys.stderr)


if __name__ == "__main__":
    main()

