
# 00_setup.R -- packages, configuration, palettes, theme and export helpers.
# Every package comes from envs/report.yaml. Nothing is installed at render time.

# Load the graphics stack once, silently. On some installations textshaping warns at
# load time that it and systemfonts were built against different FreeType versions;
# the warning is harmless and, if left to the first figure of each page, is printed
# into the report. Loading here keeps it out of every output format.
invisible(suppressWarnings(suppressMessages(utils::capture.output(
  for (p in c("systemfonts", "textshaping", "ragg", "svglite"))
    try(loadNamespace(p), silent = TRUE), type = "message"))))

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(stringr)
  library(tibble); library(purrr); library(jsonlite); library(yaml); library(htmltools)
  library(plotly); library(DT); library(crosstalk); library(patchwork)
})

REPORT_R <- if (dir.exists("R")) "R" else file.path("..", "R")
IS_HTML <- knitr::is_html_output()
IS_PDF  <- !IS_HTML

knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE,
                      dev = if (IS_HTML) "ragg_png" else "cairo_pdf", dpi = 150)

for (f in c("01_paths.R", "02_parsers.R", "03_integrate.R", "04_plots.R",
            "05_legends.R", "06_manifest.R")) source(file.path(REPORT_R, f))

# ---- configuration ----------------------------------------------------------

# report_config.yaml is written by the Snakemake rule; GANGA_SAMPLE selects the
# genome for a per-sample render. The cohort report leaves it empty.
load_config <- function(file = Sys.getenv("GANGA_CONFIG", "report_config.yaml")) {
  if (!file.exists(file)) stop("report_config.yaml not found at ", file)
  cfg <- yaml::read_yaml(file)
  cfg$outdir <- normalizePath(cfg$outdir, mustWork = TRUE)
  cfg$samples <- unlist(cfg$samples)
  s <- Sys.getenv("GANGA_SAMPLE", "")
  cfg$sample <- if (nzchar(s)) s else cfg$samples[1]
  cfg$registry <- read_registry()
  cfg$mode <- detect_mode(file.path(cfg$outdir, cfg$sample), cfg$mode)
  if (is.na(cfg$mode)) stop("Mode is not declared and could not be detected")
  cfg$report_dir <- normalizePath(cfg$report_dir %||% getwd(), mustWork = FALSE)
  cfg$modules_enabled <- unlist(cfg$modules_enabled %||% character())
  cfg$options <- utils::modifyList(
    list(rgi_include_loose = FALSE, coloc_window_bp = 10000, min_vf_identity = 0,
         gc_window_bp = 5000, max_track_contigs = 20), cfg$options %||% list())
  cfg
}

gc_cfg <- load_config()
mode <- gc_cfg$mode
sample_name <- gc_cfg$sample
cohort_samples <- gc_cfg$samples
is_cohort <- length(cohort_samples) > 1
is_short <- mode == "short"; is_long <- mode == "long"; is_hybrid <- mode == "hybrid"
has_short_reads <- mode %in% c("short", "hybrid")
has_long_reads  <- mode %in% c("long", "hybrid")
OPT <- gc_cfg$options

module_on <- function(m) !length(gc_cfg$modules_enabled) || m %in% gc_cfg$modules_enabled

# ---- figure settings --------------------------------------------------------

fig_defaults <- list(width_single_mm = 85, width_onehalf_mm = 114, width_double_mm = 174,
                     height_mm = 70, dpi_png = 300, dpi_tiff = 600, base_font_pt = 8,
                     font_family = "Helvetica", palette = "okabe_ito",
                     formats = c("pdf", "svg", "png", "tiff"))
FIG <- utils::modifyList(fig_defaults, gc_cfg$figures %||% list())
meta_fig <- rmarkdown::metadata$figures
if (!is.null(meta_fig)) FIG <- utils::modifyList(FIG, meta_fig)
FIG$formats <- unlist(FIG$formats)
FIG$dir <- "figures"
TAB <- list(dir = "tables")
DATA <- list(dir = "data")
for (d in c(FIG$dir, TAB$dir, DATA$dir)) dir.create(d, showWarnings = FALSE)

# ---- palettes and theme -----------------------------------------------------

OKABE_ITO <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
               "#0072B2", "#D55E00", "#CC79A7", "#000000")
PALETTES <- list(okabe_ito = OKABE_ITO,
                 viridis = c("#440154", "#443983", "#31688E", "#21918C",
                             "#35B779", "#90D743", "#FDE725", "#000000"))
fig_pal <- function(n = 8) rep(PALETTES[[FIG$palette]] %||% OKABE_ITO, length.out = n)

# Colours fixed across every figure in the report.
STAGE_COLOURS   <- c("post-assembly" = OKABE_ITO[2], "post-polish" = OKABE_ITO[6])
READ_COLOURS    <- c(raw = OKABE_ITO[1], trimmed = OKABE_ITO[3])
CUTOFF_COLOURS  <- c(Perfect = OKABE_ITO[5], Strict = OKABE_ITO[1], Loose = "grey70")
CIRCULAR_COLOURS <- c(circular = OKABE_ITO[3], linear = OKABE_ITO[2], unknown = "grey60")
FEATURE_COLOURS <- c("AMR gene" = "#D55E00", "Virulence factor" = "#CC79A7",
                     "Mobile element" = "#E69F00", "Prophage" = "#0072B2",
                     "CRISPR-Cas gene" = "#009E73", "Secretion system gene" = "#56B4E9",
                     "BGC region" = "#F0E442", "rRNA" = "#000000")
REPLICON_COLOURS <- c("chromosome-like" = "#0072B2", "plasmid-like" = "#D55E00",
                      "small contig" = "grey70", "undetermined" = "grey40")

theme_ganga <- function(base_size = FIG$base_font_pt, base_family = FIG$font_family) {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "grey30", linewidth = 0.3),
          axis.text = element_text(size = base_size - 1),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text = element_text(size = base_size, face = "bold"),
          legend.key.size = grid::unit(0.8, "lines"),
          plot.title = element_text(size = base_size + 1, face = "bold"),
          plot.tag = element_text(size = base_size + 2, face = "bold"))
}
theme_set(theme_ganga())

# ---- small formatting helpers ----------------------------------------------

fmt_int <- function(x) ifelse(is.na(x), "not available",
  format(round(as.numeric(x)), big.mark = ",", trim = TRUE, scientific = FALSE))
fmt_num <- function(x, d = 2) ifelse(is.na(x), "not available",
  formatC(as.numeric(x), format = "f", digits = d, big.mark = ","))
fmt_pct <- function(x, d = 2) ifelse(is.na(x), "not available",
  paste0(formatC(as.numeric(x), format = "f", digits = d), "%"))
lab_bp <- function(x) format(x, big.mark = ",", scientific = FALSE)
short_label <- function(x, n = 42) {
  x <- as.character(x)
  ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "\u2026"), x)
}
