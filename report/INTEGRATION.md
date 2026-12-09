# Wiring the report module into GAnGA

Four changes to the workflow, one new directory.

## 1. Add the module

Copy `report/` to the repository root, beside `rules/` and `scripts/`. Delete
`quarto_scripts/`, `long_quarto_scripts/` and `hybrid_quarto_scripts/`: one directory
now serves all three modes.

## 2. Add the rules

Copy `rules/report.smk` into `rules/` and include it from the `Snakefile`, after the
mode-specific file:

```python
if config["workflow"] == "short":
    include: "rules/short_reads.smk"
    ...
elif config["workflow"] == "long":
    include: "rules/long_reads.smk"
    ...
elif config["workflow"] == "hybrid":
    include: "rules/hybrid_data.smk"
    ...

include: "rules/common.smk"
include: "rules/checkpoints.smk"
include: "rules/report.smk"          # <- new, after the mode-specific rules
```

Then delete `rule create_absolute_paths` and `rule Quarto_report` from all three
mode-specific `.smk` files. Nothing else in them refers to the report.

## 3. Point the targets at the new outputs

In each `MODULE_TARGETS`, replace the `report` entry:

```python
    "report": [
        "{sample}/20_report/report_config.yaml",      # 18_report long, 19_report hybrid
        "{sample}/20_report/{sample}_report.html",
        "{sample}/20_report/{sample}_report.pdf",
    ],
```

The cohort report is a run-level target, not a per-sample one, so add it to `rule all`:

```python
rule all:
    input:
        ...,
        os.path.join(data_dir, "GAnGA_report/GAnGA_cohort_report.html"),
        os.path.join(data_dir, "GAnGA_report/GAnGA_cohort_report.pdf"),
```

Add the read statistics and the versions table to `_REPORT_MODULE_INPUTS` under `qc`
so the report waits for them:

```python
        "qc": [
            ...,
            "{sample}/read_stats/{sample}_seqkit_stats.tsv",
            "{sample}/software_versions.tsv",
        ],
```

## 4. Add the environment

Copy `envs/report.yaml` into `envs/`. `rules/report.smk` names it as the conda
environment for every report rule, so `--use-conda` is enough; there is no package
installation at render time and `scripts/install_packages.R` is no longer called by
the report. Keep it only if another part of the workflow uses it.

## Options the user can set in config.yaml

Both blocks are optional; the defaults below are what the report documents.

```yaml
report_options:
  coloc_window_bp: 10000     # window for calling a resistance gene co-located with an MGE
  gc_window_bp: 5000         # window for GC content and skew
  rgi_include_loose: false   # include RGI Loose hits in counts and figures
  min_vf_identity: 0         # minimum identity for a PanViTa hit to be placed
  max_track_contigs: 20      # contigs drawn on the static genome track

report_figures:
  formats: [pdf, svg, png]   # add tiff for 600 dpi LZW TIFFs (about 3x the total size)
  width_double_mm: 174
  base_font_pt: 8
  palette: okabe_ito
```

## What each rule produces

| Rule | Output |
| --- | --- |
| `report_config` | `{sample}/{NN}_report/report_config.yaml` - the run, the modules that were enabled, the figure settings and the options. |
| `seqkit_read_stats` | `{sample}/read_stats/*.tsv` - read counts, lengths and quality; the only place a FASTQ is read for the report. |
| `software_versions` | `{sample}/software_versions.tsv` - the versions the methods paragraph cites. |
| `quarto_report` | `{sample}/{NN}_report/{sample}_report.html` and `.pdf`, plus `figures/`, `tables/` and `data/` beside them. |
| `cohort_report` | `GAnGA_report/GAnGA_cohort_report.{html,pdf}` over every genome of the run. |

## Notes

- `absolute_paths.txt` is gone. If a downstream script of yours reads it, point it at
  `report_config.yaml` and `report/ganga_registry.yaml` instead.
- The report rules copy `report/` into the output folder, render there and then delete
  the project sources, so the report folder holds results only. Keep the module in the
  repository, not in the output.
- A module that a preset disabled is reported as disabled, not as a missing file. That
  is why `report_config.yaml` carries `modules_enabled`.
