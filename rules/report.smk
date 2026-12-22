# rules/report.smk
#
# One set of report rules for every workflow. Include this from the Snakefile after
# the mode-specific .smk file; it replaces create_absolute_paths and Quarto_report in
# short_reads.smk, long_reads.smk and hybrid_data.smk.
#
# What changed and why:
#   * absolute_paths.txt is gone. The report reads report_config.yaml (what the run
#     was) plus report/ganga_registry.yaml (where each tool writes), so adding a tool
#     no longer means editing a path list in three places and a line number in the
#     Quarto scripts.
#   * quarto_scripts/, long_quarto_scripts/ and hybrid_quarto_scripts/ are replaced by
#     one report/ directory. The mode is read from the configuration.
#   * R packages are not installed at render time. They come from envs/report.yaml.
#   * A cohort report over every genome of the run is produced by the same module.

import json
import os
import shutil

REPORT_SUBDIR = {"short": "20_report", "long": "18_report", "hybrid": "19_report"}[
    config["workflow"]
]
REPORT_MODULE = os.path.join(current_directory, "report")
COHORT_DIR = os.path.join(data_dir, "GAnGA_report")


def _report_options():
    """Reporting options, with the defaults the report itself documents."""
    opts = {
        "rgi_include_loose": False,
        "coloc_window_bp": 10000,
        "min_vf_identity": 0,
        "gc_window_bp": 5000,
        "max_track_contigs": 20,
    }
    opts.update(config.get("report_options", {}) or {})
    return opts


def _figure_settings():
    figs = {
        "width_single_mm": 85,
        "width_onehalf_mm": 114,
        "width_double_mm": 174,
        "height_mm": 70,
        "dpi_png": 300,
        "dpi_tiff": 600,
        "base_font_pt": 8,
        "font_family": "Helvetica",
        "palette": "okabe_ito",
        # Add "tiff" for 600 dpi LZW TIFFs; they are much larger than everything else.
        "formats": ["pdf", "svg", "png"],
    }
    figs.update(config.get("report_figures", {}) or {})
    return figs


def _report_config(sample, report_dir):
    """Everything the report needs to know about this run."""
    return {
        "config_version": 1,
        "mode": config["workflow"],
        "outdir": os.path.abspath(data_dir),
        "samples": samples,
        "sample_info": {
            s: {
                "genus": config["samples"][s].get("genus", ""),
                "species": config["samples"][s].get("species", ""),
                "reference_fasta": config["samples"][s].get("reference_fasta", ""),
                "R1": config["samples"][s].get("R1", ""),
                "R2": config["samples"][s].get("R2", ""),
                "L1": config["samples"][s].get("L1", ""),
            }
            for s in samples
        },
        "modules_enabled": sorted(enabled),
        "report_subdir": REPORT_SUBDIR,
        "report_dir": os.path.abspath(report_dir),
        "run": {
            "config_file": os.path.abspath(workflow.configfiles[0])
            if workflow.configfiles
            else "",
            "snakefile": os.path.abspath(workflow.snakefile),
            "preset": preset_name,
            "note": "Written by rules/report.smk.",
        },
        "figures": _figure_settings(),
        "options": _report_options(),
    }
    # The sample rendered is passed through GANGA_SAMPLE, so one configuration file
    # serves the per-sample reports and the cohort report alike.


rule report_config:
    """Write the configuration the report is driven by."""
    input:
        get_report_inputs,
        os.path.join(data_dir, "{sample}/read_stats/{sample}_seqkit_stats.tsv"),
        os.path.join(data_dir, "{sample}/software_versions.tsv"),
    output:
        os.path.join(data_dir, "{sample}/" + REPORT_SUBDIR + "/report_config.yaml"),
    params:
        cfg=lambda wc, output: json.dumps(
            _report_config(wc.sample, os.path.dirname(output[0]))
        ),
    log:
        os.path.join(data_dir, "{sample}/logs/report_config.log"),
    run:
        import yaml

        os.makedirs(os.path.dirname(output[0]), exist_ok=True)
        with open(output[0], "w") as fh:
            yaml.safe_dump(json.loads(params.cfg), fh, sort_keys=False)
        with open(log[0], "w") as fh:
            fh.write(f"wrote {output[0]}\n")


rule seqkit_read_stats:
    """Read statistics the report shows; seqkit is the only tool that reads FASTQ."""
    output:
        stats=os.path.join(data_dir, "{sample}/read_stats/{sample}_seqkit_stats.tsv"),
        readlen=os.path.join(data_dir, "{sample}/read_stats/{sample}_read_lengths.tsv"),
    params:
        reads=lambda wc: [
            p
            for p in [
                config["samples"][wc.sample].get("R1", ""),
                config["samples"][wc.sample].get("R2", ""),
                config["samples"][wc.sample].get("L1", ""),
            ]
            if p
        ],
    conda:
        "../envs/report.yaml"
    log:
        os.path.join(data_dir, "{sample}/logs/seqkit_read_stats.log"),
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {output.stats})"
        seqkit stats -a -T {params.reads} > {output.stats} 2> {log}
        seqkit fx2tab -nl {params.reads} | awk '{{print $NF}}' \
            | sort -n | uniq -c | awk 'BEGIN{{print "length\tcount"}}{{print $2"\t"$1}}' \
            > {output.readlen} 2>> {log}
        """


rule software_versions:
    """Record the version of every tool in the run, so the methods text is not guessed."""
    output:
        os.path.join(data_dir, "{sample}/software_versions.tsv"),
    conda:
        "../envs/report.yaml"
    log:
        os.path.join(data_dir, "{sample}/logs/software_versions.log"),
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {output})"
        {{
          printf 'tool\tversion\tconda_env\tdatabase\tdatabase_version\tsource\n'
          for env in {current_directory}/envs/*.yaml; do
            name=$(basename "$env" .yaml)
            printf '%s\t%s\t%s\t\t\t%s\n' "$name" \
              "$(grep -Eo '=[0-9][0-9A-Za-z._-]*' "$env" | head -1 | tr -d '=')" \
              "$name" "envs/$(basename "$env")"
          done
        }} > {output} 2> {log}
        """


rule quarto_report:
    """Render one genome's report: interactive HTML and the comprehensive PDF."""
    input:
        cfg=os.path.join(data_dir, "{sample}/" + REPORT_SUBDIR + "/report_config.yaml"),
    output:
        html=os.path.join(data_dir, "{sample}/" + REPORT_SUBDIR + "/{sample}_report.html"),
        pdf=os.path.join(data_dir, "{sample}/" + REPORT_SUBDIR + "/{sample}_report.pdf"),
    params:
        report_dir=lambda wc, output: os.path.dirname(output.html),
        module=REPORT_MODULE,
        sample="{sample}",
        mode=config["workflow"],
    conda:
        "../envs/report.yaml"
    log:
        os.path.join(data_dir, "{sample}/logs/quarto_report.log"),
    threads: 1
    shell:
        """
        set -euo pipefail
        export R_LIBS_USER="" R_LIBS_SITE="" R_PROFILE_USER="" R_PROFILE_SITE=""
        export GANGA_SAMPLE={params.sample}
        # Quarto writes its cache under HOME; give it one that exists.
        export HOME="${{HOME:-{data_dir}}}"

        cp -R {params.module}/. {params.report_dir}/
        cd {params.report_dir}
        # The PDF title page is static YAML; stamp the genome and the mode into it.
        sed -i.bak -e 's|^  title: .*|  title: "GAnGA genome report: {params.sample}"|' \
                   -e 's|^  author: .*|  author: "GAnGA, {params.mode}-read workflow"|' \
            _quarto-pdf.yml && rm -f _quarto-pdf.yml.bak
        quarto render                >> {log} 2>&1
        quarto render --profile pdf  >> {log} 2>&1
        # The page links are written relative to the report folder, so the site lives there, not in _site/.
        cp -R _site/. . && rm -rf _site
        cp index.html {params.sample}_report.html
        cp _pdf/*.pdf       {params.sample}_report.pdf
        # Keep the rendered site, the figures, the tables and the tidy data; drop the
        # project sources so the report folder holds results only.
        rm -rf R tools *.qmd _quarto.yml _quarto-pdf.yml ganga_registry.yaml .quarto \
               README.md INTEGRATION.md CHANGELOG_v2.md
        """


rule cohort_report:
    """One report over every genome of the run."""
    input:
        expand(
            os.path.join(data_dir, "{sample}/" + REPORT_SUBDIR + "/{sample}_report.html"),
            sample=samples,
        ),
    output:
        html=os.path.join(COHORT_DIR, "GAnGA_cohort_report.html"),
        pdf=os.path.join(COHORT_DIR, "GAnGA_cohort_report.pdf"),
    params:
        cohort_dir=COHORT_DIR,
        module=REPORT_MODULE,
        cfg=lambda wc: json.dumps(_report_config(samples[0], COHORT_DIR)),
        first=samples[0],
        mode=config["workflow"],
    conda:
        "../envs/report.yaml"
    log:
        os.path.join(data_dir, "logs/cohort_report.log"),
    shell:
        """
        set -euo pipefail
        export R_LIBS_USER="" R_LIBS_SITE="" R_PROFILE_USER="" R_PROFILE_SITE=""
        export GANGA_SAMPLE={params.first}
        export HOME="${{HOME:-{data_dir}}}"

        mkdir -p {params.cohort_dir}
        cp -R {params.module}/. {params.cohort_dir}/
        sed -i.bak -e 's|^  title: .*|  title: "GAnGA cohort report"|' \
                   -e 's|^  author: .*|  author: "GAnGA, {params.mode}-read workflow"|' \
            {params.cohort_dir}/_quarto-pdf.yml && rm -f {params.cohort_dir}/_quarto-pdf.yml.bak
        python -c "import json,sys,yaml; yaml.safe_dump(json.loads(sys.argv[1]), open(sys.argv[2],'w'), sort_keys=False)" \
            '{params.cfg}' {params.cohort_dir}/report_config.yaml
        cd {params.cohort_dir}
        quarto render               >> {log} 2>&1
        quarto render --profile pdf >> {log} 2>&1
        cp -R _site/. . && rm -rf _site
        cp index.html GAnGA_cohort_report.html
        cp _pdf/*.pdf       GAnGA_cohort_report.pdf
        rm -rf R tools *.qmd _quarto.yml _quarto-pdf.yml ganga_registry.yaml .quarto \
               README.md INTEGRATION.md CHANGELOG_v2.md
        """
