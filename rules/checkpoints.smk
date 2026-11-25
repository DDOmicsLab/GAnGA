## rules/checkpoints.smk
## Quality checkpoint rules for bacterial genome assembly pipeline.
## Included by the main Snakefile after the workflow-specific rules.
## Each rule reads tool output, evaluates thresholds from config.yaml,
## and writes a .done sentinel only on PASS — halting the pipeline on FAIL.

import json

def threshold_json(key):
    """Serialize a config threshold block to a JSON string for shell injection."""
    return json.dumps(config["quality_thresholds"][key])


# ── POST-ASSEMBLY CHECKPOINTS ──────────────────────────────────────────────────
# These three run after Unicycler (short) / Flye (long/hybrid) and gate
# the scaffolding / polishing step.

rule QC_check_quast_post_assembly:
    input:
        tsv=os.path.join(data_dir, "{sample}", qc_paths["quast_post_assembly_tsv"]),
    output:
        done=os.path.join(data_dir, "{sample}/logs/qc_quast_post_assembly.done"),
        report=os.path.join(data_dir, "{sample}/logs/qc_quast_post_assembly_report.txt"),
    params:
        thresholds=threshold_json("quast"),
        script=os.path.join(current_directory, "scripts/check_quality.py"),
    log:
        os.path.join(data_dir, "{sample}/logs/qc_quast_post_assembly.log"),
    shell:
        """
        set -euo pipefail
        python {params.script} \
            --tool quast \
            --input {input.tsv} \
            --sample {wildcards.sample} \
            --stage post_assembly \
            --thresholds '{params.thresholds}' \
            --out-pass {output.done} \
            --out-report {output.report} \
            2>&1 | tee {log}
        """


rule QC_check_checkm_post_assembly:
    input:
        tsv=os.path.join(data_dir, "{sample}", qc_paths["checkm_post_assembly_tsv"]),
    output:
        done=os.path.join(data_dir, "{sample}/logs/qc_checkm_post_assembly.done"),
        report=os.path.join(data_dir, "{sample}/logs/qc_checkm_post_assembly_report.txt"),
    params:
        thresholds=threshold_json("checkm"),
        script=os.path.join(current_directory, "scripts/check_quality.py"),
    log:
        os.path.join(data_dir, "{sample}/logs/qc_checkm_post_assembly.log"),
    shell:
        """
        set -euo pipefail
        python {params.script} \
            --tool checkm \
            --input {input.tsv} \
            --sample {wildcards.sample} \
            --stage post_assembly \
            --thresholds '{params.thresholds}' \
            --out-pass {output.done} \
            --out-report {output.report} \
            2>&1 | tee {log}
        """


rule QC_check_fastani_post_assembly:
    input:
        txt=os.path.join(data_dir, "{sample}", qc_paths["fastani_post_assembly_txt"]),
    output:
        done=os.path.join(data_dir, "{sample}/logs/qc_fastani_post_assembly.done"),
        report=os.path.join(data_dir, "{sample}/logs/qc_fastani_post_assembly_report.txt"),
    params:
        thresholds=threshold_json("fastani"),
        script=os.path.join(current_directory, "scripts/check_quality.py"),
    log:
        os.path.join(data_dir, "{sample}/logs/qc_fastani_post_assembly.log"),
    shell:
        """
        set -euo pipefail
        python {params.script} \
            --tool fastani \
            --input {input.txt} \
            --sample {wildcards.sample} \
            --stage post_assembly \
            --thresholds '{params.thresholds}' \
            --out-pass {output.done} \
            --out-report {output.report} \
            2>&1 | tee {log}
        """


# ── POST-POLISH CHECKPOINTS ────────────────────────────────────────────────────
# These five run after Pilon (short/hybrid) / Racon (long) and gate
# annotation, AMR, and all downstream analysis.

rule QC_check_quast_post_polish:
    input:
        tsv=os.path.join(data_dir, "{sample}", qc_paths["quast_post_polish_tsv"]),
    output:
        done=os.path.join(data_dir, "{sample}/logs/qc_quast_post_polish.done"),
        report=os.path.join(data_dir, "{sample}/logs/qc_quast_post_polish_report.txt"),
    params:
        thresholds=threshold_json("quast"),
        script=os.path.join(current_directory, "scripts/check_quality.py"),
    log:
        os.path.join(data_dir, "{sample}/logs/qc_quast_post_polish.log"),
    shell:
        """
        set -euo pipefail
        python {params.script} \
            --tool quast \
            --input {input.tsv} \
            --sample {wildcards.sample} \
            --stage post_polish \
            --thresholds '{params.thresholds}' \
            --out-pass {output.done} \
            --out-report {output.report} \
            2>&1 | tee {log}
        """


rule QC_check_checkm_post_polish:
    input:
        tsv=os.path.join(data_dir, "{sample}", qc_paths["checkm_post_polish_tsv"]),
    output:
        done=os.path.join(data_dir, "{sample}/logs/qc_checkm_post_polish.done"),
        report=os.path.join(data_dir, "{sample}/logs/qc_checkm_post_polish_report.txt"),
    params:
        thresholds=threshold_json("checkm"),
        script=os.path.join(current_directory, "scripts/check_quality.py"),
    log:
        os.path.join(data_dir, "{sample}/logs/qc_checkm_post_polish.log"),
    shell:
        """
        set -euo pipefail
        python {params.script} \
            --tool checkm \
            --input {input.tsv} \
            --sample {wildcards.sample} \
            --stage post_polish \
            --thresholds '{params.thresholds}' \
            --out-pass {output.done} \
            --out-report {output.report} \
            2>&1 | tee {log}
        """


rule QC_check_fastani_post_polish:
    input:
        txt=os.path.join(data_dir, "{sample}", qc_paths["fastani_post_polish_txt"]),
    output:
        done=os.path.join(data_dir, "{sample}/logs/qc_fastani_post_polish.done"),
        report=os.path.join(data_dir, "{sample}/logs/qc_fastani_post_polish_report.txt"),
    params:
        thresholds=threshold_json("fastani"),
        script=os.path.join(current_directory, "scripts/check_quality.py"),
    log:
        os.path.join(data_dir, "{sample}/logs/qc_fastani_post_polish.log"),
    shell:
        """
        set -euo pipefail
        python {params.script} \
            --tool fastani \
            --input {input.txt} \
            --sample {wildcards.sample} \
            --stage post_polish \
            --thresholds '{params.thresholds}' \
            --out-pass {output.done} \
            --out-report {output.report} \
            2>&1 | tee {log}
        """


rule QC_check_pocp:
    input:
        tsv=os.path.join(data_dir, "{sample}", qc_paths["pocp_tsv"]),
    output:
        done=os.path.join(data_dir, "{sample}/logs/qc_pocp.done"),
        report=os.path.join(data_dir, "{sample}/logs/qc_pocp_report.txt"),
    params:
        thresholds=threshold_json("pocp"),
        script=os.path.join(current_directory, "scripts/check_quality.py"),
    log:
        os.path.join(data_dir, "{sample}/logs/qc_pocp.log"),
    shell:
        """
        set -euo pipefail
        python {params.script} \
            --tool pocp \
            --input {input.tsv} \
            --sample {wildcards.sample} \
            --stage post_polish \
            --thresholds '{params.thresholds}' \
            --out-pass {output.done} \
            --out-report {output.report} \
            2>&1 | tee {log}
        """


rule QC_check_ezaai:
    input:
        tsv=os.path.join(data_dir, "{sample}", qc_paths["ezaai_tsv"]),
    output:
        done=os.path.join(data_dir, "{sample}/logs/qc_ezaai.done"),
        report=os.path.join(data_dir, "{sample}/logs/qc_ezaai_report.txt"),
    params:
        thresholds=threshold_json("ezaai"),
        script=os.path.join(current_directory, "scripts/check_quality.py"),
    log:
        os.path.join(data_dir, "{sample}/logs/qc_ezaai.log"),
    shell:
        """
        set -euo pipefail
        python {params.script} \
            --tool ezaai \
            --input {input.tsv} \
            --sample {wildcards.sample} \
            --stage post_polish \
            --thresholds '{params.thresholds}' \
            --out-pass {output.done} \
            --out-report {output.report} \
            2>&1 | tee {log}
        """
