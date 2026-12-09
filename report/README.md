# GAnGA report module

One Quarto project that renders the report for every GAnGA mode (short-read,
long-read and hybrid) and for a whole run. It reads only the files the workflow
already wrote; it never re-runs an analysis and never reads a FASTQ, SAM or BAM.

```
report/
  _quarto.yml              website profile -> _site/index.html (interactive HTML)
  _quarto-pdf.yml          book profile    -> _pdf/*.pdf (comprehensive PDF, Typst)
  ganga_registry.yaml      logical key -> directory pattern + filename pattern
  index.qmd ... 13_methods.qmd
  R/
    00_setup.R             packages, configuration, palettes, theme, formatting
    01_paths.R             mode detection, registry lookup, gp()/has()/why_missing()
    02_parsers.R           one parser per tool output, each failure-tolerant
    03_integrate.R         the cross-tool joins (the feature table and everything on it)
    04_plots.R             one function per figure, each returning a ggplot
    05_legends.R           figure export in several widths and formats, generated legends
    06_manifest.R          tables, the tidy data cache, the file manifest, provenance
    setup_entry.R          the single line every page sources
  styles.css
```

## Rendering

The workflow renders the report itself. To render by hand, from a copy of this
directory that sits inside the sample's report folder:

```bash
quarto render                   # HTML, into _site/
quarto render --profile pdf     # the comprehensive PDF, into _pdf/
```

Both profiles need `report_config.yaml` in the working directory. Two environment
variables override it: `GANGA_CONFIG` (path to a different configuration) and
`GANGA_SAMPLE` (render a different genome of the same run).

The PDF is produced by Typst, which ships inside Quarto, so no LaTeX installation is
needed. In the PDF the interactive tables become printed tables truncated to the first
25 rows, with a pointer to the full TSV, and the interactive figures become the
exported static images.

## report_config.yaml

Written by the workflow; this is what it controls.

| Key | Meaning |
| --- | --- |
| `mode` | `short`, `long` or `hybrid`. Detected from the output folder if absent. |
| `outdir` | The run's output directory; every path is resolved under it. |
| `samples` | Every genome of the run, used by the cohort page. |
| `sample_info` | Per genome: genus, species, reference, read files. |
| `modules_enabled` | Which modules the preset turned on, so that a module that was never run is reported as such instead of as a missing file. |
| `report_subdir`, `report_dir` | Where the report is written. |
| `figures` | Widths in mm, height, resolutions, base font size, font family, palette and output formats. |
| `options.coloc_window_bp` | Co-localisation window for the resistance-in-mobile-context analysis. Default 10,000. |
| `options.gc_window_bp` | Window for GC content and skew. Default 5,000. |
| `options.rgi_include_loose` | Include RGI Loose hits in counts and figures. Default false. |
| `options.min_vf_identity` | Minimum identity for a PanViTa virulence hit to be placed. Default 0. |

## Adding a tool

Three edits, in this order.

1. **Registry.** Add a key to `ganga_registry.yaml`:

   ```yaml
   mytool_results_tsv:
     dir: "mytool"             # regex, matched after the numeric prefix is stripped
     file: "*_results.tsv"     # glob; alternatives separated by |
     modes: [short, long, hybrid]
     module: my_module
     tool: MyTool
     description: What this file contains, in one sentence.
   ```

   Nothing else in the report refers to a path. `gp("mytool_results_tsv")` resolves it,
   `has()` tests it and `why_missing()` explains an absence.

2. **Parser.** Add a function to `R/02_parsers.R` that returns a tibble with stable
   column names, wrapped in `safe_parse()` so a missing or malformed file degrades to
   an empty table with a recorded reason rather than failing the render. Always select
   columns by name.

3. **Figure and page.** Add a function to `R/04_plots.R` that takes the parsed table and
   returns a `ggplot`, then call it from a page with `fig_block()`, which exports the
   figure, registers its legend and shows it.

To place a new feature class on the integrated genome view, add a block to
`build_feature_table()` in `R/03_integrate.R`: emit `contig`, `start`, `end`,
`feature_class`, `feature_id`, `name`, `detail`, `score` and `tool`. If the tool
reports Bakta locus tags rather than coordinates, join against `.locus_map(bakta)`.

## Changing a figure

Every figure is one function returning a ggplot, so a figure can be changed without
touching the page that uses it:

```r
source("R/setup_entry.R")
atlas <- build_contig_atlas()
p <- fig_contig_landscape(atlas) + ggplot2::scale_colour_brewer(palette = "Dark2")
export_figure(p, "F27_contig_landscape", height_mm = 80)
```

`export_figure()` writes every width and format named in the `figures:` block, so
changing that block changes every figure at once. `theme_ganga()` reads the same block
for the base font size and family. The palette constants (`OKABE_ITO`,
`FEATURE_COLOURS`, `REPLICON_COLOURS` and the rest) are in `R/00_setup.R`; the default
is colour-blind safe.

In the HTML report the reader can also change figures without R: the integrated genome
view has browser-side controls for the contigs, the feature classes, the minimum
identity and the co-localisation window, and every plotly figure can be zoomed,
filtered by legend entry and saved as SVG. The exported files and the printed numbers
always correspond to the defaults recorded in the legends, not to the reader's
settings.

## Report themes (HTML only)

Every HTML page has a **Theme** button at the bottom right. It opens a dropdown of
colour palettes with a preview and an **Apply** button; the choice is saved in the
browser and kept on every page. `?theme=midnight` in the URL picks one for a shared
link. The files are in `theme/`:

| File | Purpose |
| --- | --- |
| `ganga-themes.css` | One block of CSS variables per palette, plus the rules that use them. |
| `theme-init.html` | Applies the saved palette before the page paints. `data-default` sets the default. |
| `theme-switcher.html` | The button, the dropdown form and its script. |

Palettes: ocean (the default), classic, forest, plum, slate, sandstone, okabe (colour-blind safe),
midnight (dark), contrast (high contrast) and system (follows the computer's
light/dark setting). To add one, copy a block in section 1 of `ganga-themes.css` and add
a line to the `THEMES` list in `theme-switcher.html` and to the list in
`theme-init.html`. A theme never recolours figures: they keep the palette from
`R/00_setup.R` and sit on a white card, so the page matches the exported files. Tables,
CSV/Excel buttons and every download link are unchanged; only their styling differs.
The PDF profile does not use these files.

## What the report writes beside itself

| Folder | Contents |
| --- | --- |
| `figures/` | Every figure in each requested width and format, plus `figure_manifest.csv` and `figure_legends.md`. |
| `tables/` | Every displayed table as TSV, named after the table. |
| `data/` | The tidy cache: the parsed and joined tables, including `features.tsv`, `contig_atlas.tsv` and `amr_mge_context.tsv`. |

## Conventions

- Columns are selected by header name, never by position.
- A file that is absent is reported with a reason: the module was not enabled, the tool
  ran and found nothing, or the file is missing.
- Predictions are described as predictions. Contigs are called plasmid-like, never
  plasmid; a resistance determinant is never called a resistance phenotype.
- Every figure legend states the tool, the number of observations, the thresholds drawn
  and the abbreviations used.
