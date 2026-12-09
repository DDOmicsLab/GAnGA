
# 05_legends.R -- figure export, data-driven legends and table display.
#
# Quarto renders every page in its own R session, so the figure manifest is
# accumulated on disk rather than in memory. The figure number comes from the
# catalogue identifier (F05_... is Figure 5), which keeps numbering stable
# whatever order the pages are rendered in.

MM_PER_INCH <- 25.4
legend_number <- function(id) as.integer(sub("^F0?([0-9]+).*$", "\\1", id))
FIG_MANIFEST <- function() file.path(FIG$dir, "figure_manifest.csv")
FIG_LEGENDS  <- function() file.path(FIG$dir, "figure_legends.md")

fig_widths_mm <- function() c(single = FIG$width_single_mm, onehalf = FIG$width_onehalf_mm,
                              double = FIG$width_double_mm)

# Write one ggplot to figures/ in every requested format at every journal width.
export_figure <- function(plot, id, height_mm = FIG$height_mm, formats = FIG$formats) {
  dir.create(FIG$dir, showWarnings = FALSE, recursive = TRUE)
  out <- list()
  for (nm in names(fig_widths_mm())) {
    wmm <- fig_widths_mm()[[nm]]
    win <- wmm / MM_PER_INCH; hin <- height_mm / MM_PER_INCH
    for (fmt in formats) {
      f <- file.path(FIG$dir, sprintf("%s_%smm.%s", id, round(wmm), fmt))
      ok <- try(suppressWarnings(suppressMessages(
        write_one_format(plot, f, fmt, win, hin))), silent = TRUE)
      if (inherits(ok, "try-error")) next
      out[[length(out) + 1L]] <- tibble(figure = id, width = nm, width_mm = wmm,
                                        format = fmt, file = f)
    }
  }
  if (!length(out)) return(tibble(figure = character(), width = character(),
    width_mm = numeric(), format = character(), file = character()))
  dplyr::bind_rows(out)
}

write_one_format <- function(plot, file, fmt, win, hin) {
  switch(fmt,
    pdf  = ggsave(file, plot, device = grDevices::cairo_pdf, width = win, height = hin, units = "in"),
    svg  = ggsave(file, plot, device = svglite::svglite, width = win, height = hin, units = "in"),
    png  = ggsave(file, plot, device = ragg::agg_png, width = win, height = hin,
                  units = "in", dpi = FIG$dpi_png),
    tiff = { ragg::agg_tiff(file, width = win, height = hin, units = "in", res = FIG$dpi_tiff,
                            compression = "lzw", background = "white")
             on.exit(grDevices::dev.off(), add = TRUE); print(plot) },
    stop("unknown format: ", fmt))
  invisible(file)
}

# Standard phrase naming a tool, its version and its database.
tool_phrase <- function(tool, versions = SOFTWARE) {
  r <- versions[versions$tool == tool, ]
  if (!nrow(r)) return(sprintf("%s (version not recorded)", tool))
  v <- r$version[1]; db <- r$database[1]; dbv <- r$database_version[1]
  s <- sprintf("%s %s", tool,
               if (is.na(v) || !nzchar(v) || v == "not recorded") "(version not recorded)" else v)
  if (!is.na(db) && nzchar(db) && !db %in% c("NA", "not recorded"))
    s <- sprintf("%s with the %s database %s", s, db,
                 if (is.na(dbv) || !nzchar(dbv) || dbv == "not recorded")
                   "(version not recorded)" else dbv)
  s
}

# Assemble a legend from its parts; empty parts are dropped.
build_legend <- function(what, panels = NULL, n_obs = NULL, tool = NULL, thresholds = NULL,
                         abbreviations = NULL, statistic = NULL, source_files = NULL,
                         extra = NULL, sample = NULL) {
  # A cohort figure passes sample = NULL explicitly and names no single genome.
  if (missing(sample)) sample <- gc_cfg$sample
  parts <- c(what, panels,
    if (!is.null(sample)) sprintf("Sample %s.", sample),
    if (!is.null(n_obs)) sprintf("n = %s.", format(n_obs, big.mark = ",")),
    if (!is.null(tool)) sprintf("Computed with %s.", tool),
    thresholds,
    if (!is.null(statistic)) sprintf("Statistic: %s.", statistic),
    if (!is.null(abbreviations)) sprintf("Abbreviations: %s.", abbreviations),
    if (!is.null(source_files)) sprintf("Data source: %s.", paste(source_files, collapse = ", ")),
    extra)
  paste(parts[nzchar(parts)], collapse = " ")
}

THRESHOLDS <- list(
  ani = "The dashed marker shows the 95-96% ANI species boundary (Richter and Rossello-Mora, 2009; Jain et al., 2018).",
  pocp = "The dashed marker shows the 50% POCP genus boundary (Qin et al., 2014).",
  aai = "AAI has no universal genus cut-off and is interpreted together with ANI and POCP.",
  refseq = "The shaded area marks completeness of at least 90% and contamination of at most 5%, the values used in this report to judge readiness for NCBI RefSeq (the 90% floor of the RefSeq CheckM completeness check and the widely used 5% contamination limit for isolate genomes; Parks et al., 2015).",
  checkm = "CheckM estimates for a single isolate depend on the lineage-specific marker set used.",
  rgi = "Only RGI Perfect and Strict hits are counted; a resistance genotype does not establish a resistance phenotype.",
  prediction = "All entries are computational predictions that were not experimentally verified.",
  coloc = "Co-localisation with a mobile element is suggestive of mobilisation potential and is not evidence that the gene has been or can be transferred.",
  plasmid = "Replicon assignment is a heuristic based on contig length, read depth, circularity and plasmid-associated mobileOG-db hits; contigs are described as plasmid-like, never as plasmids.",
  coding_density = "Bacterial genomes typically show a coding density of 85 to 90 per cent; values well below that range, together with many short coding sequences, are the expected signature of residual indel errors in an assembly that was not polished with short reads.")

# Record a figure and rewrite the manifest and the legend file.
register_figure <- function(id, title, legend, files = NULL, source_table = NA_character_) {
  dir.create(FIG$dir, showWarnings = FALSE, recursive = TRUE)
  row <- tibble(figure_number = legend_number(id), figure_id = id, title = title,
    legend = legend,
    files = paste(if (is.null(files)) character() else basename(files$file), collapse = "; "),
    source_table = source_table)
  old <- if (file.exists(FIG_MANIFEST()))
    readr::read_csv(FIG_MANIFEST(), show_col_types = FALSE, progress = FALSE) else row[0, ]
  all <- dplyr::arrange(dplyr::bind_rows(dplyr::filter(old, figure_id != id), row),
                        figure_number, figure_id)
  readr::write_csv(all, FIG_MANIFEST())
  md <- c(sprintf("# Figure legends -- %s (%s-read mode)", gc_cfg$sample, gc_cfg$mode), "")
  for (i in seq_len(nrow(all)))
    md <- c(md, sprintf("**Figure %d. %s** %s", all$figure_number[i], all$title[i],
                        all$legend[i]), "",
            sprintf("*Exported files:* %s", all$files[i]), "")
  writeLines(md, FIG_LEGENDS())
  invisible(row)
}

legend_block <- function(id) {
  if (!file.exists(FIG_MANIFEST())) return(htmltools::HTML(""))
  d <- readr::read_csv(FIG_MANIFEST(), show_col_types = FALSE, progress = FALSE)
  r <- d[d$figure_id == id, ]
  if (!nrow(r)) return(htmltools::HTML(""))
  txt <- sprintf("**Figure %d. %s** %s", r$figure_number[1], r$title[1], r$legend[1])
  if (IS_PDF) return(knitr::asis_output(paste0("\n", txt, "\n\n")))
  htmltools::HTML(sprintf('<p class="fig-legend">%s</p>',
    sub("\\*\\*(.*?)\\*\\*", "<strong>\\1</strong>", txt)))
}

download_links <- function(files) {
  if (IS_PDF || !nrow(files)) return(htmltools::HTML(""))
  files <- dplyr::arrange(files, width_mm, format)
  parts <- sprintf('<a href="%s" download>%s %s&nbsp;mm</a>',
                   file.path(basename(FIG$dir), basename(files$file)),
                   toupper(files$format), round(files$width_mm))
  htmltools::HTML(paste0('<p class="fig-downloads"><small>Download: ',
                         paste(parts, collapse = " &middot; "), "</small></p>"))
}

# One call per figure: export, register the legend, then show the interactive
# version in HTML or the static figure in PDF.
# Typst resolves image paths against the project directory, so an absolute path is
# rejected. Images are referenced relative to the page: a file produced by a tool is
# copied into the figures folder first.
pdf_image_path <- function(f) {
  if (is.na(f) || !nzchar(f)) return("")
  dir.create(FIG$dir, showWarnings = FALSE, recursive = TRUE)
  target <- file.path(FIG$dir, basename(f))
  if (!identical(normalizePath(dirname(f), mustWork = FALSE),
                 normalizePath(FIG$dir, mustWork = FALSE)))
    file.copy(f, target, overwrite = TRUE)
  file.path(basename(FIG$dir), basename(f))
}

# ---- multi-panel figures ------------------------------------------------------
#
# A faceted figure is a multi-panel figure. Every panel is lettered in its strip,
# (a), (b), ..., so it can be cited as Figure 6a, and the legend gains one clause per
# panel. Callers can describe each panel through `panel_desc`, a vector named by the
# facet label; panels without a description are listed by their title.

panel_letters <- function(n) {
  if (n <= 26) return(letters[seq_len(n)])
  c(letters, paste0(rep(letters, each = 26), letters))[seq_len(n)]
}

is_wrap_facet <- function(plot) inherits(plot, "ggplot") &&
  (inherits(plot$facet, "FacetWrap") ||
   (inherits(plot$facet, "FacetGrid") && length(plot$facet$params$rows) == 1 &&
    !length(plot$facet$params$cols)))

facet_vars <- function(plot) if (inherits(plot$facet, "FacetWrap"))
  names(plot$facet$params$facets) else names(plot$facet$params$rows)

# Facet labels in panel order (the order the letters are assigned in).
facet_panel_labels <- function(plot) {
  if (!is_wrap_facet(plot)) return(character())
  b <- try(suppressWarnings(ggplot2::ggplot_build(plot)), silent = TRUE)
  if (inherits(b, "try-error")) return(character())
  lay <- b$layout$layout
  vars <- facet_vars(plot)
  if (!length(vars) || !all(vars %in% names(lay))) return(character())
  lab <- do.call(paste, c(lapply(vars, function(v) as.character(lay[[v]])), sep = ", "))
  lab[order(as.integer(lay$PANEL))]
}

insert_after_first_sentence <- function(legend, text) {
  m <- regexpr("\\.\\s", legend)
  if (m < 0) return(paste(legend, text))
  paste0(substr(legend, 1, m), " ", text, " ", substr(legend, m + 2, nchar(legend)))
}

letter_panels <- function(plot) {
  if (length(facet_panel_labels(plot)) < 2) return(plot)
  plot$facet$params$labeller <- function(labels) {
    lab <- ggplot2::label_value(labels, multi_line = FALSE)
    lapply(lab, function(x) sprintf("(%s) %s", panel_letters(length(x)), x))
  }
  if (inherits(plot$facet, "FacetGrid"))
    return(plot + theme(strip.text.y.right = element_text(angle = 0, hjust = 0, face = "bold")))
  plot + theme(strip.text = element_text(hjust = 0, face = "bold"))
}

# "Panel (a), ...; panel (b), ..." for the legend.
panel_sentence <- function(labels, panel_desc = NULL) {
  if (length(labels) < 2) return("")
  L <- panel_letters(length(labels))
  desc <- vapply(labels, function(l) {
    d <- if (!is.null(panel_desc) && !is.na(panel_desc[l])) panel_desc[[l]] else l
    d }, character(1))
  paste0(paste(sprintf("(%s) %s", L, desc), collapse = "; "), ".")
}

# In print the report numbers its own figures (Figure 6 is F06 on every page and in
# every export), so the image is placed without a Quarto caption, which would add a
# second number, and the legend follows as a left-aligned paragraph.
# Tall figures are scaled to fit 195 mm of height, so the figure and its legend can
# stay on one page.
pdf_figure <- function(path, legend, aspect = NA_real_) {
  size <- if (!is.na(aspect) && 170 * aspect > 195) "height: 195mm" else "width: 100%"
  knitr::asis_output(sprintf(
    "\n```{=typst}\n#align(center, block(breakable: false)[#image(%s, %s)])\n```\n\n%s\n\n",
    typst_str(path), size, legend))
}

# Pages size some panels by their row count. Past about 300 mm the graphics
# devices refuse the canvas and the figure silently fails to export, so the
# height is clamped here rather than at each call site.
MAX_FIG_HEIGHT_MM <- 300

fig_block <- function(plot, id, title, legend, height_mm = FIG$height_mm,
                      interactive = TRUE, tooltip = "all", source_table = NA_character_,
                      panel_desc = NULL, panels_text = NULL) {
  if (is.null(plot)) return(invisible(NULL))
  height_mm <- max(40, min(height_mm, MAX_FIG_HEIGHT_MM))
  # Multi-panel figures: letter the panels and describe each one in the legend.
  labs_ <- facet_panel_labels(plot)
  if (length(labs_) >= 2) {
    plot <- letter_panels(plot)
    legend <- insert_after_first_sentence(legend, paste("Panels:", panel_sentence(labs_, panel_desc)))
  } else if (!is.null(panels_text)) {
    # Composed figures (patchwork) carry their own tags and panel text.
    legend <- insert_after_first_sentence(legend, panels_text)
  }
  files <- export_figure(plot, id, height_mm = height_mm)
  register_figure(id, title, legend, files, source_table)
  if (IS_PDF) {
    png <- files$file[files$format == "png" & files$width == "double"]
    if (!length(png)) png <- files$file[files$format == "png"]
    if (!length(png) || is.na(png[1]) || !nzchar(png[1])) return(legend_block(id))
    cap <- {
      d <- readr::read_csv(FIG_MANIFEST(), show_col_types = FALSE, progress = FALSE)
      r <- d[d$figure_id == id, ]
      if (nrow(r)) sprintf("**Figure %d. %s** %s", r$figure_number[1], r$title[1],
                           r$legend[1]) else title
    }
    return(pdf_figure(pdf_image_path(png[1]), cap,
                      aspect = height_mm / FIG$width_double_mm))
  }
  w <- if (interactive) {
    ww <- try(plotly::ggplotly(plot, tooltip = tooltip), silent = TRUE)
    if (inherits(ww, "try-error")) static_image(files, id)
    else plotly::config(ww, displaylogo = FALSE,
                        toImageButtonOptions = list(format = "svg", filename = id))
  } else static_image(files, id)
  htmltools::tagList(w, legend_block(id), download_links(files))
}

static_image <- function(files, id) {
  png <- files$file[files$format == "png" & files$width == "double"]
  if (!length(png)) png <- files$file[files$format == "png"]
  if (!length(png)) return(htmltools::HTML(""))
  htmltools::HTML(sprintf('<img src="%s" alt="%s" style="width:100%%;max-width:1000px;">',
                          file.path(basename(FIG$dir), basename(png[1])), id))
}

# An existing image produced by a tool, with a generated legend.
image_block <- function(key, id, title, legend, sample = NULL) {
  if (!has(key, sample)) return(missing_callout(key, title, sample))
  src <- rel_link(key, sample)
  register_figure(id, title, legend, tibble(file = gp(key, sample)))
  if (IS_PDF) {
    f <- gp(key, sample)
    cap <- sprintf("**%s** %s", title, legend)
    if (grepl("\\.(png|jpg|jpeg|svg)$", f, ignore.case = TRUE))
      return(pdf_figure(pdf_image_path(f), cap))
    return(legend_block(id))
  }
  htmltools::tagList(
    htmltools::HTML(sprintf('<img src="%s" alt="%s" style="width:100%%;max-width:900px;">',
                            src, title)),
    legend_block(id),
    htmltools::HTML(sprintf('<p class="fig-downloads"><small>Source file:
      <a href="%s" download>%s</a> &middot; <code>%s</code></small></p>',
      src, basename(gp(key, sample)), gp(key, sample))))
}
