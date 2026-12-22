configfile: "config.yaml"

import os
import json
data_dir = config["outdir"]
current_directory = os.getcwd()

# Adjust threads and memory in config to this computer (keeps at least 2 threads free).
# Must come before the workflow-specific rules are included.
include: "rules/resources.smk"
#------------------------------------------------------------------------------------------------------

presets = config.get("presets", {})
preset_name = config.get("preset", "full")

if preset_name not in presets:
    raise ValueError(f"Unknown preset: {preset_name!r}")

enabled = set(presets[preset_name].get("modules", []))

# Explicit true/false values override the preset.
for module, value in config.get("modules", {}).items():
    if value is True:
        enabled.add(module)

for module in config.get("disabled_modules", []):
    enabled.discard(module)

samples = list(config["samples"].keys())
#------------------------------------------------------------------------------------------------------

def get_report_inputs(wildcards):
    paths = []
    for module in enabled - {"report"}:
        for p in _REPORT_MODULE_INPUTS.get(module, []):
            paths.append(
                os.path.join(data_dir, p.format(sample=wildcards.sample))
            )
    return paths
#------------------------------------------------------------------------------------------------------

# include assembly rules based on user choice
if config["workflow"] == "short":
    include: "rules/short_reads.smk"

    qc_paths = {
        "quast_post_assembly_tsv":  "03_quast/post_assembly/report.tsv",
        "checkm_post_assembly_tsv": "03_checkm/post_assembly/quality_report.tsv",
        "fastani_post_assembly_txt":"04_fastANI/04_fastANI_post_assembly.txt",
        "quast_post_polish_tsv":    "03_quast/post_polish/report.tsv",
        "checkm_post_polish_tsv":   "03_checkm/post_polish/quality_report.tsv",
        "fastani_post_polish_txt":  "04_fastANI/04_fastANI_post_polish.txt",
        "pocp_tsv":                 "05_pocp/pocp-matrix.tsv",
        "ezaai_tsv":                "05_ezaai/{sample}_aai.tsv",
    }

    # Define these for the selected workflow.
    MODULE_TARGETS = {
        "assembly": ["{sample}/02_unicycler/assembly.fasta"],
        "polishing": [
            "{sample}/08_pilon/{sample}.fasta",
            "{sample}/08_pilon/{sample}_final.fasta"
        ],
        "qc": [
            "{sample}/01_fastqc",
            "{sample}/00_trimmed_reads/Fastqc",
            "{sample}/03_checkm/post_assembly/quality_report.tsv",
            "{sample}/03_quast/post_assembly/report.tsv",
            "{sample}/03_quast/post_assembly/report.html",
            "{sample}/03_quast/post_assembly/quast.log",
            "{sample}/03_checkm/post_polish/quality_report.tsv",
            "{sample}/03_quast/post_polish/report.tsv",
            "{sample}/03_quast/post_polish/report.html",
            "{sample}/03_quast/post_polish/quast.log",
        ],
        "taxonomy": [
            "{sample}/04_fastANI/04_fastANI_post_assembly.txt",
            "{sample}/04_fastANI/04_fastANI_post_polish.txt",
            "{sample}/05_ezaai/{sample}_aai.tsv",
            "{sample}/05_pocp/pocp-matrix.tsv",
            "{sample}/11_barrnap/{sample}_rrna.fa",
            "{sample}/14_mlst/{sample}_mlst.csv",
        ],
        "annotation": [
            "{sample}/10_bakta/{sample}_bakta.faa",
            "{sample}/10_bakta/{sample}_bakta.ffn",
            "{sample}/10_bakta/{sample}_bakta.gff3",
            "{sample}/10_bakta/{sample}_bakta.tsv",
            "{sample}/10_bakta/{sample}_bakta.txt"
        ],
        "resistance": [
            "{sample}/12_rgi/{sample}_rgi.txt",
            "{sample}/12_rgi/{sample}_rgi.json"
        ],
        "prophages": [
            "{sample}/13_phigaro/rule.done",
            "{sample}/13_phigaro/{sample}_final.phigaro.tsv"
        ],
        "mobile_genetic_elements": [
            "{sample}/15_mobileog/{sample}_final.fasta.mobileOG.Alignment.Out.csv",
            "{sample}/15_mobileog/{sample}_final.fasta.summary.csv",
            "{sample}/15_mobileog/{sample}_final.fasta.tsv"
        ],
        "crispr": [
            "{sample}/16_macsyfinder/crispr/best_solution.tsv",
        ],
        "secretion_systems": [
            "{sample}/16_macsyfinder/secretion_systems/best_solution.tsv"
        ],
        "virulence": [
            "{sample}/17_panvita/Results_vfdb"
        ],
        "biosynthetic_gene_clusters": [
            "{sample}/19_antismash/index.html"
        ],
        "visual_representation": [
            "{sample}/18_genovi/rule.done"
        ],
        "report": [
            "{sample}/20_report/report_config.yaml",
            "{sample}/20_report/{sample}_report.html",
            "{sample}/20_report/{sample}_report.pdf",
        ]
        # ...
    }

    _REPORT_MODULE_INPUTS = {
        "assembly": [
            "{sample}/02_unicycler/assembly.fasta",
        ],
        "polishing": [
            "{sample}/06_ragtag/ragtag.scaffold.fasta",
            "{sample}/08_pilon/{sample}_final.fasta",
        ],
        "qc": [
            "{sample}/01_fastqc",
            "{sample}/00_trimmed_reads/Fastqc",
            "{sample}/03_checkm/post_assembly/quality_report.tsv",
            "{sample}/03_checkm/post_polish/quality_report.tsv",
            "{sample}/03_quast/post_assembly/report.tsv",
            "{sample}/03_quast/post_polish/report.tsv",
        ],
        "taxonomy": [
            "{sample}/04_fastANI/04_fastANI_post_assembly.txt",
            "{sample}/04_fastANI/04_fastANI_post_polish.txt",
            "{sample}/05_ezaai/{sample}_aai.tsv",
            "{sample}/05_pocp/pocp-matrix.tsv",
            "{sample}/11_barrnap/{sample}_rrna.fa",
        ],
        "annotation": [
            "{sample}/10_bakta/{sample}_bakta.tsv",
            "{sample}/10_bakta/{sample}_bakta.txt",
        ],
        "resistance": [
            "{sample}/12_rgi/{sample}_rgi.tsv",
            "{sample}/12_rgi/{sample}_rgi.json",
        ],
        "prophages": [
            "{sample}/13_phigaro/{sample}_final.phigaro.tsv",
        ],
        "mobile_genetic_elements": [
            "{sample}/15_mobileog/{sample}_final.fasta.summary.csv",
            "{sample}/15_mobileog/{sample}_final.fasta.mobileOG.Alignment.Out.csv",
        ],
        "crispr": [
            "{sample}/16_macsyfinder/crispr/best_solution.tsv",
        ],
        "visual_representation": [
            "{sample}/18_genovi/genovi.png",
        ],
        "biosynthetic_gene_clusters": [
            "{sample}/19_antismash/index.html",
        ],
    }


elif config["workflow"] == "long":
    include: "rules/long_reads.smk"

    qc_paths = {
        "quast_post_assembly_tsv":  "04_quast/post_assembly/report.tsv",
        "checkm_post_assembly_tsv": "04_checkm/post_assembly/quality_report.tsv",
        "fastani_post_assembly_txt":"05_fastANI/05_fastANI_post_assembly.txt",
        "quast_post_polish_tsv":    "04_quast/post_polish/report.tsv",
        "checkm_post_polish_tsv":   "04_checkm/post_polish/quality_report.tsv",
        "fastani_post_polish_txt":  "05_fastANI/05_fastANI_post_polish.txt",
        "pocp_tsv":                 "06_pocp/pocp-matrix.tsv",
        "ezaai_tsv":                "06_ezaai/{sample}_aai.tsv",
    }

    MODULE_TARGETS = {
        "assembly": [
            "{sample}/01_flye/assembly.fasta"
        ],
        "polishing": [
            "{sample}/03_racon/polish.fasta",
            "{sample}/03_racon/{sample}_final.fasta"
        ],
        "qc": [
            "{sample}/00_chopper/filtered.fastq",
            "{sample}/04_checkm/post_assembly/quality_report.tsv",
            "{sample}/04_quast/post_assembly/report.tsv",
            "{sample}/04_quast/post_assembly/report.html",
            "{sample}/04_quast/post_assembly/quast.log",
            "{sample}/04_checkm/post_polish/quality_report.tsv",
            "{sample}/04_quast/post_polish/report.tsv",
            "{sample}/04_quast/post_polish/report.html",
            "{sample}/04_quast/post_polish/quast.log",
        ],
        "taxonomy": [
            "{sample}/05_fastANI/05_fastANI_post_assembly.txt",
            "{sample}/05_fastANI/05_fastANI_post_polish.txt",
            "{sample}/06_ezaai/{sample}_aai.tsv",
            "{sample}/06_pocp/pocp-matrix.tsv",
            "{sample}/09_barrnap/{sample}_rrna.fa",
            "{sample}/12_mlst/{sample}_mlst.csv",
        ],
        "annotation": [
            "{sample}/08_bakta/{sample}_bakta.faa",
            "{sample}/08_bakta/{sample}_bakta.ffn",
            "{sample}/08_bakta/{sample}_bakta.gff3",
            "{sample}/08_bakta/{sample}_bakta.tsv",
            "{sample}/08_bakta/{sample}_bakta.txt"
        ],
        "resistance": [
            "{sample}/10_rgi/{sample}_rgi.txt",
            "{sample}/10_rgi/{sample}_rgi.json"
        ],
        "prophages": [
            "{sample}/11_phigaro/rule.done",
            "{sample}/11_phigaro/{sample}_final.phigaro.tsv"
        ],
        "mobile_genetic_elements": [
            "{sample}/13_mobileog/{sample}_final.fasta.mobileOG.Alignment.Out.csv",
            "{sample}/13_mobileog/{sample}_final.fasta.summary.csv",
            "{sample}/13_mobileog/{sample}_final.fasta.tsv"
        ],
        "crispr": [
            "{sample}/14_macsyfinder/crispr/best_solution.tsv",
        ],
        "secretion_systems": [
            "{sample}/14_macsyfinder/secretion_systems/best_solution.tsv"
        ],
        "virulence": [
            "{sample}/15_panvita/Results_vfdb"
        ],
        "biosynthetic_gene_clusters": [
            "{sample}/16_antismash/index.html"
        ],
        "visual_representation": [
            "{sample}/17_genovi/rule.done"
        ],
        "report": [
            "{sample}/18_report/report_config.yaml",
            "{sample}/18_report/{sample}_report.html",
            "{sample}/18_report/{sample}_report.pdf",
        ]
        # ...
    }

    _REPORT_MODULE_INPUTS = {
        "assembly": [
            "{sample}/01_flye/assembly.fasta",
        ],
        "polishing": [
            "{sample}/03_racon/polish.fasta",
            "{sample}/03_racon/{sample}_final.fasta",
        ],
        "qc": [
            "{sample}/00_chopper/filtered.fastq",
            "{sample}/04_checkm/post_assembly/quality_report.tsv",
            "{sample}/04_checkm/post_polish/quality_report.tsv",
            "{sample}/04_quast/post_assembly/report.tsv",
            "{sample}/04_quast/post_polish/report.tsv",
        ],
        "taxonomy": [
            "{sample}/05_fastANI/05_fastANI_post_assembly.txt",
            "{sample}/05_fastANI/05_fastANI_post_polish.txt",
            "{sample}/06_ezaai/{sample}_aai.tsv",
            "{sample}/06_pocp/pocp-matrix.tsv",
            "{sample}/09_barrnap/{sample}_rrna.fa",
        ],
        "annotation": [
            "{sample}/08_bakta/{sample}_bakta.tsv",
            "{sample}/08_bakta/{sample}_bakta.txt",
        ],
        "resistance": [
            "{sample}/10_rgi/{sample}_rgi.tsv",
            "{sample}/10_rgi/{sample}_rgi.json",
        ],
        "prophages": [
            "{sample}/11_phigaro/{sample}_final.phigaro.tsv",
        ],
        "mobile_genetic_elements": [
            "{sample}/13_mobileog/{sample}_final.fasta.summary.csv",
            "{sample}/13_mobileog/{sample}_final.fasta.mobileOG.Alignment.Out.csv",
        ],
        "crispr": [
            "{sample}/14_macsyfinder/crispr/best_solution.tsv",
        ],
        "visual_representation": [
            "{sample}/17_genovi/genovi.png",
        ],
        "biosynthetic_gene_clusters": [
            "{sample}/16_antismash/index.html",
        ],
    }

elif config["workflow"] == "hybrid":
    include: "rules/hybrid_data.smk"

    qc_paths = {
        "quast_post_assembly_tsv":  "05_quast/post_assembly/report.tsv",
        "checkm_post_assembly_tsv": "05_checkm/post_assembly/quality_report.tsv",
        "fastani_post_assembly_txt":"06_fastANI/06_fastANI_post_assembly.txt",
        "quast_post_polish_tsv":    "05_quast/post_polish/report.tsv",
        "checkm_post_polish_tsv":   "05_checkm/post_polish/quality_report.tsv",
        "fastani_post_polish_txt":  "06_fastANI/06_fastANI_post_polish.txt",
        "pocp_tsv":                 "07_pocp/pocp-matrix.tsv",
        "ezaai_tsv":                "07_ezaai/{sample}_aai.tsv",
    }

    MODULE_TARGETS = {
        "assembly": ["{sample}/02_flye/assembly.fasta"],
        "polishing": [
            "{sample}/04_pilon/{sample}.fasta",
            "{sample}/04_pilon/{sample}_final.fasta"
        ],
        "qc": [
            "{sample}/00_fastqc_pretrim",
            "{sample}/00_fastqc_posttrim",
            "{sample}/01_trimmed_reads/forward_paired.fastq.gz",
            "{sample}/01_trimmed_reads/forward_unpaired.fastq.gz",
            "{sample}/01_trimmed_reads/reverse_paired.fastq.gz",
            "{sample}/01_trimmed_reads/reverse_unpaired.fastq.gz",
            "{sample}/05_checkm/post_assembly/quality_report.tsv",
            "{sample}/05_quast/post_assembly/report.tsv",
            "{sample}/05_quast/post_assembly/report.html",
            "{sample}/05_quast/post_assembly/quast.log",
            "{sample}/05_checkm/post_polish/quality_report.tsv",
            "{sample}/05_quast/post_polish/report.tsv",
            "{sample}/05_quast/post_polish/report.html",
            "{sample}/05_quast/post_polish/quast.log",
        ],
        "taxonomy": [
            "{sample}/06_fastANI/06_fastANI_post_assembly.txt",
            "{sample}/06_fastANI/06_fastANI_post_polish.txt",
            "{sample}/07_ezaai/{sample}_aai.tsv",
            "{sample}/07_pocp/pocp-matrix.tsv",
            "{sample}/10_barrnap/{sample}_rrna.fa",
            "{sample}/14_mlst/{sample}_mlst.csv",
        ],
        "annotation": [
            "{sample}/09_bakta/{sample}_bakta.faa",
            "{sample}/09_bakta/{sample}_bakta.ffn",
            "{sample}/09_bakta/{sample}_bakta.gff3",
            "{sample}/09_bakta/{sample}_bakta.tsv",
            "{sample}/09_bakta/{sample}_bakta.txt"
        ],
        "resistance": [
            "{sample}/11_rgi/{sample}_rgi.txt",
            "{sample}/11_rgi/{sample}_rgi.json"
        ],
        "prophages": [
            "{sample}/12_phigaro/rule.done",
            "{sample}/12_phigaro/{sample}_final.phigaro.tsv"
        ],
        "mobile_genetic_elements": [
            "{sample}/13_mobileog/{sample}_final.fasta.mobileOG.Alignment.Out.csv",
            "{sample}/13_mobileog/{sample}_final.fasta.summary.csv",
            "{sample}/13_mobileog/{sample}_final.fasta.tsv"
        ],
        "crispr": [
            "{sample}/15_macsyfinder/crispr/best_solution.tsv",
        ],
        "secretion_systems": [
            "{sample}/15_macsyfinder/secretion_systems/best_solution.tsv"
        ],
        "virulence": [
            "{sample}/16_panvita/Results_vfdb"
        ],
        "biosynthetic_gene_clusters": [
            "{sample}/18_antismash/index.html"
        ],
        "visual_representation": [
            "{sample}/17_genovi/rule.done"
        ],
        "report": [
            "{sample}/19_report/report_config.yaml",
            "{sample}/19_report/{sample}_report.html",
            "{sample}/19_report/{sample}_report.pdf",
        ]
        # ...
    }

    _REPORT_MODULE_INPUTS = {
        "assembly": [
            "{sample}/02_flye/assembly.fasta",
        ],
        "polishing": [
            "{sample}/04_pilon/{sample}.fasta",
            "{sample}/04_pilon/{sample}_final.fasta",
        ],
        "qc": [
            "{sample}/00_fastqc_pretrim",
            "{sample}/00_fastqc_posttrim",
            "{sample}/05_checkm/post_assembly/quality_report.tsv",
            "{sample}/05_checkm/post_polish/quality_report.tsv",
            "{sample}/05_quast/post_assembly/report.tsv",
            "{sample}/05_quast/post_polish/report.tsv",
        ],
        "taxonomy": [
            "{sample}/06_fastANI/06_fastANI_post_assembly.txt",
            "{sample}/06_fastANI/06_fastANI_post_polish.txt",
            "{sample}/07_ezaai/{sample}_aai.tsv",
            "{sample}/07_pocp/pocp-matrix.tsv",
            "{sample}/10_barrnap/{sample}_rrna.fa",
        ],
        "annotation": [
            "{sample}/09_bakta/{sample}_bakta.tsv",
            "{sample}/09_bakta/{sample}_bakta.txt",
        ],
        "resistance": [
            "{sample}/11_rgi/{sample}_rgi.tsv",
            "{sample}/11_rgi/{sample}_rgi.json",
        ],
        "prophages": [
            "{sample}/12_phigaro/{sample}_final.phigaro.tsv",
        ],
        "mobile_genetic_elements": [
            "{sample}/13_mobileog/{sample}_final.fasta.summary.csv",
            "{sample}/13_mobileog/{sample}_final.fasta.mobileOG.Alignment.Out.csv",
        ],
        "crispr": [
            "{sample}/15_macsyfinder/crispr/best_solution.tsv",
        ],
        "visual_representation": [
            "{sample}/17_genovi/genovi.png",
        ],
        "biosynthetic_gene_clusters": [
            "{sample}/18_antismash/index.html",
        ],
    }

else:
    raise ValueError(
        f"Invalid workflow type: {config['workflow']!r}. "
        "Choose short, long, or hybrid."
    )

include: "rules/checkpoints.smk"
# One set of report rules for every workflow (per-genome and cohort reports).
include: "rules/report.smk"

#-----------------------------------------------------------------------------------------------------------
unknown = enabled - MODULE_TARGETS.keys()
if unknown:
    raise ValueError(
        f"Modules not available for workflow {config['workflow']!r}: "
        f"{sorted(unknown)}"
    )


targets = [
    os.path.join(data_dir, path.format(sample=sample))
    for module in enabled
    for path in MODULE_TARGETS[module]
    for sample in samples
]

# The cohort report covers every genome of the run, so it is a run-level target.
if "report" in enabled:
    targets += [
        os.path.join(data_dir, "GAnGA_report/GAnGA_cohort_report.html"),
        os.path.join(data_dir, "GAnGA_report/GAnGA_cohort_report.pdf"),
    ]

rule all:
    input: targets