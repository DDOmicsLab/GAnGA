
# 06_manifest.R -- table display, the tidy data cache, the file manifest and the
# data handed to Observable for the interactive figures.

TABLES <- new.env(parent = emptyenv()); TABLES$items <- list()

# Show a table and always write it to tables/<id>.tsv. In PDF output the
# interactive widget is replaced by a printed table.
show_table <- function(d, id, caption, digits_percent = NULL, page = 10, max_pdf_rows = 25) {
  dir.create(TAB$dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(TAB$dir, paste0(id, ".tsv"))
  readr::write_tsv(d, f)
  TABLES$items[[id]] <- list(id = id, caption = caption, file = f, nrow = nrow(d))
  if (!nrow(d)) {
    msg <- sprintf("%s: no rows to display. An empty table was still written to %s.",
                   caption, file.path(basename(TAB$dir), basename(f)))
    return(if (IS_PDF) knitr::asis_output(paste0("\n*", msg, "*\n\n"))
           else htmltools::HTML(sprintf("<p><em>%s</em></p>", msg)))
  }
  if (IS_PDF) {
    max_cols <- 10L
    shown <- utils::head(d, max_pdf_rows)
    notes <- character()
    if (nrow(d) > max_pdf_rows)
      notes <- c(notes, sprintf("first %d of %s rows", max_pdf_rows,
                                format(nrow(d), big.mark = ",")))
    if (ncol(shown) > max_cols) {
      notes <- c(notes, sprintf("first %d of %d columns", max_cols, ncol(shown)))
      shown <- shown[, seq_len(max_cols), drop = FALSE]
    }
    cap <- if (length(notes))
      sprintf("%s (%s; the full table is in %s)", caption, paste(notes, collapse = ", "),
              file.path(basename(TAB$dir), basename(f))) else caption
    return(typst_table(shown, cap, digits_percent = digits_percent))
  }
  # Columns that hold <a href> links are left unescaped so the links work; every other column is escaped.
  esc <- !vapply(d, function(x) is.character(x) && any(grepl("^<a href=", x)), logical(1))
  dt <- DT::datatable(d, caption = caption, rownames = FALSE, filter = "top",
    escape = if (all(esc)) TRUE else which(esc),
    extensions = "Buttons", class = "compact stripe hover",
    options = list(pageLength = page, scrollX = TRUE, dom = "Bfrtip",
      buttons = list(list(extend = "csv", filename = id),
                     list(extend = "excel", filename = id))))
  pct <- intersect(digits_percent %||% character(), names(d))
  if (length(pct)) dt <- DT::formatRound(dt, pct, digits = 2)
  num <- setdiff(names(d)[vapply(d, is.numeric, logical(1))], pct)
  big <- num[vapply(d[num], function(x) any(abs(x) >= 1e4, na.rm = TRUE), logical(1))]
  if (length(big)) dt <- DT::formatCurrency(dt, big, currency = "", interval = 3,
                                            mark = ",", digits = 0)
  dt
}

# ---- printed tables for the PDF ------------------------------------------------
#
# Tables are written as native Typst tables: ruled cells, a shaded header that repeats
# on every page, column widths proportional to their content, numbers right-aligned,
# and long tokens (paths, identifiers) allowed to wrap. Cell text is passed as Typst
# strings, so no character in the data can be read as markup.

typst_str <- function(x) {
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub('"', '\\\\"', x)
  x <- gsub("[\r\n\t]+", " ", x)
  paste0('"', x, '"')
}

# Allow line breaks inside long unbroken tokens.
soft_wrap <- function(x, n = 18) {
  long <- !is.na(x) & nchar(x) > n
  x[long] <- gsub("([_/,;:|.=-])", "\\1\u200b", x[long], perl = TRUE)
  # Unbroken runs such as sequences get a break opportunity every 20 characters.
  x[long] <- gsub("([^\\s\u200b]{16})(?=[^\\s\u200b])", "\\1\u200b", x[long], perl = TRUE)
  x
}

# Longest piece of a cell that cannot be broken across lines.
longest_word <- function(v) {
  if (!length(v)) return(0)
  max(vapply(strsplit(soft_wrap(v), "[\\s\u200b]+", perl = TRUE),
             function(w) if (length(w)) max(nchar(w)) else 0, numeric(1)))
}

format_cells <- function(d, digits_percent = NULL) {
  out <- lapply(names(d), function(nm) {
    v <- d[[nm]]
    if (is.numeric(v)) {
      r <- ifelse(is.na(v), "", ifelse(abs(v - round(v)) < 1e-9 & abs(v) < 1e15,
        format(round(v), big.mark = ",", scientific = FALSE, trim = TRUE),
        if (nm %in% (digits_percent %||% character()))
          formatC(v, format = "f", digits = 2, big.mark = ",")
        else formatC(v, format = "fg", digits = 4, big.mark = ",")))
      trimws(r)
    } else if (is.logical(v)) ifelse(is.na(v), "", ifelse(v, "yes", "no"))
    else if (inherits(v, "POSIXct") || inherits(v, "Date")) format(v)
    else ifelse(is.na(v), "", as.character(v))
  })
  names(out) <- names(d)
  tibble::as_tibble(out)
}

typst_table <- function(d, caption, digits_percent = NULL, font_pt = 7) {
  # Columns of numbers stored as text (QUAST writes them so) are typeset as numbers.
  for (nm in names(d)) if (is.character(d[[nm]])) {
    v <- d[[nm]][!is.na(d[[nm]]) & nzchar(d[[nm]])]
    if (length(v) && all(grepl("^-?[0-9]+(\\.[0-9]+)?$", v)))
      d[[nm]] <- suppressWarnings(as.numeric(d[[nm]]))
  }
  num <- vapply(d, is.numeric, logical(1))
  cells <- format_cells(d, digits_percent)
  hdr <- gsub("_", " ", names(d))
  # Column widths, in characters. Each column gets at least its longest unbreakable
  # word (cell text or bold header) and grows towards its typical cell length while
  # page width remains; if even the minimum does not fit, the font is reduced.
  hword <- vapply(hdr, function(h) max(nchar(strsplit(h, " ")[[1]])), numeric(1))
  minw <- vapply(seq_along(cells), function(j)
    max(longest_word(cells[[j]]), hword[j] * 1.15, 3) + 0.5, numeric(1))
  want <- vapply(seq_along(cells), function(j) {
    v <- cells[[j]]
    cl <- if (length(v)) stats::quantile(nchar(v), 0.9, names = FALSE) else 0
    max(min(cl, 45), minw[j])
  }, numeric(1))
  text_pt <- 482                       # A4 with 2 cm margins
  budget <- function(pt) (text_pt - 8 * length(cells)) / (0.57 * pt)
  if (sum(minw) > budget(font_pt)) font_pt <- max(5, floor(10 * font_pt * budget(font_pt) / sum(minw)) / 10)
  b <- budget(font_pt)
  alloc <- if (sum(want) <= b) want else
    minw + (want - minw) * max(0, b - sum(minw)) / max(sum(want - minw), 1e-9)
  spec <- sprintf("%.2ffr", alloc / min(alloc))
  cols <- paste0("(", paste(spec, collapse = ", "), if (length(spec) == 1) "," else "", ")")
  aligns <- paste0("(", paste(ifelse(num, "right", "left"), collapse = ", "),
                   if (length(num) == 1) "," else "", ")")
  head_cells <- paste(sprintf("[*#%s*]", typst_str(hdr)), collapse = ", ")
  body <- vapply(seq_len(nrow(cells)), function(i)
    paste(typst_str(soft_wrap(unlist(cells[i, ], use.names = FALSE))), collapse = ", "),
    character(1))
  txt <- c("", "```{=typst}",
    "#[",
    "#show figure: set block(breakable: true)",
    "#show figure.where(kind: table): set figure.caption(position: top)",
    sprintf("#set text(size: %spt, hyphenate: false)", font_pt),
    "#set par(justify: false)",
    "#figure(",
    "  kind: table, supplement: [Table],",
    sprintf("  caption: %s,", typst_str(caption)),
    "  table(",
    sprintf("    columns: %s,", cols),
    sprintf("    align: %s,", aligns),
    "    stroke: 0.4pt + luma(150),",
    "    inset: (x: 4pt, y: 3pt),",
    "    fill: (x, y) => if y == 0 { luma(225) } else if calc.even(y) { luma(247) },",
    sprintf("    table.header(%s),", head_cells),
    paste0("    ", body, ","),
    "  )",
    ")",
    "]",
    "```", "")
  knitr::asis_output(paste(txt, collapse = "\n"))
}

# A table linked to figures on the same page through crosstalk.
shared_table <- function(sd, id, caption, page = 10) {
  if (IS_PDF) return(show_table(sd$origData(), id, caption))
  dir.create(TAB$dir, showWarnings = FALSE, recursive = TRUE)
  readr::write_tsv(sd$origData(), file.path(TAB$dir, paste0(id, ".tsv")))
  TABLES$items[[id]] <- list(id = id, caption = caption,
    file = file.path(TAB$dir, paste0(id, ".tsv")), nrow = nrow(sd$origData()))
  DT::datatable(sd, caption = caption, rownames = FALSE, filter = "top",
                extensions = "Buttons", class = "compact stripe hover",
                options = list(pageLength = page, scrollX = TRUE, dom = "Bfrtip",
                               buttons = list("csv", "excel")))
}

# The tidy data cache: every parsed table written once so users can reuse it.
write_cache <- function(name, d) {
  dir.create(DATA$dir, showWarnings = FALSE, recursive = TRUE)
  readr::write_tsv(d, file.path(DATA$dir, paste0(name, ".tsv")))
  invisible(d)
}

cache_links <- function(names_) {
  if (IS_PDF) return(knitr::asis_output(""))
  ok <- names_[file.exists(file.path(DATA$dir, paste0(names_, ".tsv")))]
  if (!length(ok)) return(htmltools::HTML(""))
  htmltools::HTML(paste0('<p><small>Tidy data for reuse: ',
    paste(sprintf('<a href="%s" download>%s.tsv</a>',
                  file.path(basename(DATA$dir), paste0(ok, ".tsv")), ok), collapse = " &middot; "),
    "</small></p>"))
}

# ---- file manifest ----------------------------------------------------------

# Directories listed as one unit, with their entry point linked.
COLLAPSE_DIRS <- c("clusterblast", "knownclusterblast", "subclusterblast", "smcogs",
  "css", "images", "js", "svg", "html", "regions", "site_libs", "diamond_output",
  "protein_files", "hmmer_results", "icarus_viewers", "basic_stats", "contigs_reports",
  "aligned_stats", "genome_stats", "circos", "prokka", "diamond", "pocp", "Positions",
  "Tabular_1", "Tabular_2", "genovi", "00-assembly", "10-consensus", "20-repeat",
  "30-contigger", "40-polishing", "Icons", "Images")
BIG_BINARY_RE <- "\\.(bam|sam|fastq|fastq\\.gz|fq|fq\\.gz|zip)$"

is_collapsible <- function(n) n %in% COLLAPSE_DIRS || grepl("_fastqc$", n)

dir_entry_point <- function(path) {
  for (f in c("index.html", "fastqc_report.html", "report.html"))
    if (file.exists(file.path(path, f))) return(file.path(path, f))
  path
}

# Quarto's own working files inside the report directory: present while the report
# renders, gone or moved by the time a reader opens it, so they are not listed.
QUARTO_ARTEFACTS <- "^(_site|_pdf|\\.quarto|site_libs|search\\.json|.*\\.(typ|rmarkdown|knit\\.md)|(index|[0-9]{2}_[a-z0-9_]+)\\.html)$"

scan_sample_dir <- function(root) {
  rows <- list()
  report_dir <- normalizePath(gc_cfg$report_dir, mustWork = FALSE)
  walk <- function(dir) {
    in_report <- identical(normalizePath(dir, mustWork = FALSE), report_dir)
    for (e in sort(list.files(dir, full.names = TRUE, no.. = TRUE))) {
      nm <- basename(e)
      if (nm %in% c(".DS_Store", ".snakemake_timestamp", "_report_src", "_site")) next
      if (in_report && grepl(QUARTO_ARTEFACTS, nm)) next
      if (dir.exists(e)) {
        if (is_collapsible(nm)) {
          inner <- list.files(e, recursive = TRUE, full.names = TRUE)
          rows[[length(rows) + 1L]] <<- tibble(path = e, is_dir = TRUE,
            link_target = dir_entry_point(e),
            size = sum(file.info(inner)$size, na.rm = TRUE),
            mtime = file.info(e)$mtime, n_files = length(inner))
        } else walk(e)
      } else {
        fi <- file.info(e)
        rows[[length(rows) + 1L]] <<- tibble(path = e, is_dir = FALSE, link_target = e,
          size = fi$size, mtime = fi$mtime, n_files = NA_integer_)
      }
    }
  }
  walk(root)
  if (!length(rows)) return(tibble(path = character(), is_dir = logical(),
    link_target = character(), size = numeric(), mtime = as.POSIXct(character()),
    n_files = integer()))
  dplyr::bind_rows(rows)
}

human_size <- function(b) ifelse(is.na(b), "not available",
  ifelse(b >= 1024^3, sprintf("%.1f GB", b / 1024^3),
    ifelse(b >= 1024^2, sprintf("%.1f MB", b / 1024^2),
      ifelse(b >= 1024, sprintf("%.1f kB", b / 1024), sprintf("%d B", as.integer(b))))))

# The recommended way to open each kind of file.
recommended_viewer <- function(path, is_dir) {
  ext <- tolower(tools::file_ext(path))
  dplyr::case_when(
    is_dir ~ "open the linked entry point in a web browser",
    ext == "html" ~ "web browser",
    ext %in% c("tsv", "csv", "tab") ~ "spreadsheet or R",
    ext %in% c("gbk", "gbff", "embl", "gff3") ~ "Artemis, SnapGene or a genome browser",
    ext %in% c("bam", "sam") ~ "IGV, or samtools on the command line",
    ext %in% c("fasta", "fa", "fna", "ffn", "faa") ~ "sequence viewer or text editor",
    ext %in% c("fastq", "gz") ~ "download only; read with seqkit",
    ext == "gfa" ~ "Bandage",
    ext %in% c("png", "svg", "pdf", "tiff") ~ "image or PDF viewer",
    ext == "json" ~ "R, Python or a JSON viewer",
    ext == "log" ~ "text editor",
    TRUE ~ "text editor")
}

# Map each path to the registry entry that produced it, for step and tool labels.
registry_lookup <- function(rel_paths, cfg = gc_cfg) {
  step <- sub("/.*", "", rel_paths)
  tool <- rep(NA_character_, length(rel_paths))
  module <- rep(NA_character_, length(rel_paths))
  desc <- rep(NA_character_, length(rel_paths))
  for (key in names(cfg$registry)) {
    spec <- cfg$registry[[key]]
    hit <- grepl(spec$dir, step) & is.na(tool)
    if (nzchar(spec$file %||% "")) {
      pat <- utils::glob2rx(sub(".*/", "", strsplit(spec$file, "|", fixed = TRUE)[[1]][1]))
      hit <- hit & grepl(pat, basename(rel_paths))
    }
    tool[hit] <- spec$tool; module[hit] <- spec$module; desc[hit] <- spec$description
  }
  list(tool = tool, module = module, description = desc)
}

build_file_manifest <- function(sample = gc_cfg$sample, cfg = gc_cfg) {
  root <- file.path(cfg$outdir, sample)
  scan <- scan_sample_dir(root)
  if (!nrow(scan)) return(tibble())
  rel <- sub(paste0("^", root, "/"), "", scan$path)
  step_dir <- sub("/.*", "", rel)
  look <- registry_lookup(rel, cfg)
  status <- ifelse(scan$is_dir, ifelse(scan$n_files > 0, "present", "empty"),
             ifelse(!file.exists(scan$path), "missing",
               ifelse(scan$size == 0, "empty", "present")))
  tibble(
    step = ifelse(grepl("^[0-9]+_", step_dir), sub("_.*", "", step_dir), ""),
    analysis_step = step_dir,
    tool = dplyr::coalesce(look$tool, "not registered"),
    module = dplyr::coalesce(look$module, "unknown"),
    file = basename(scan$path),
    relative_path = vapply(scan$link_target, function(x) rel_to(x, cfg$report_dir), character(1)),
    format = ifelse(scan$is_dir, "directory", toupper(tools::file_ext(scan$path))),
    description = dplyr::coalesce(look$description,
      "Supporting file; not read by the report. See the tool documentation."),
    recommended_viewer = ifelse(grepl(BIG_BINARY_RE, scan$path),
      paste0("download only - ", recommended_viewer(scan$path, scan$is_dir)),
      recommended_viewer(scan$path, scan$is_dir)),
    size = human_size(scan$size), size_bytes = scan$size,
    modified = format(scan$mtime, "%Y-%m-%d %H:%M"), status = status,
    absolute_path = scan$path)
}

check_links <- function(manifest, cfg = gc_cfg) {
  target <- file.path(cfg$report_dir, manifest$relative_path)
  ok <- file.exists(target) | dir.exists(target)
  tibble(total_links = nrow(manifest), resolved = sum(ok), broken = sum(!ok),
         broken_files = paste(utils::head(manifest$relative_path[!ok], 10), collapse = "; "))
}

manifest_for_display <- function(m) {
  if (IS_PDF) return(dplyr::select(m, step, analysis_step, tool, file, format, size, status))
  dplyr::transmute(m, step, analysis_step, tool, module,
    file = sprintf('<a href="%s">%s</a>', relative_path, file),
    format, description, recommended_viewer, size, modified, status, absolute_path)
}

# ---- provenance -------------------------------------------------------------

# Versions harvested from the outputs and logs that record them, for runs made
# before the software_versions rule existed. Nothing is guessed.
.first_match <- function(file, pattern, n_bytes = 4000L) {
  if (is.na(file) || !file.exists(file)) return(NA_character_)
  txt <- try(readChar(file, n_bytes, useBytes = TRUE), silent = TRUE)
  if (inherits(txt, "try-error")) return(NA_character_)
  m <- regmatches(txt, regexec(pattern, txt))[[1]]
  if (length(m) > 1) m[2] else NA_character_
}

harvest_versions <- function(sample = gc_cfg$sample) {
  vr <- function(tool, version, db = NA_character_, dbv = NA_character_, src = NA_character_)
    tibble(tool = tool, version = version %||% NA_character_, conda_env = NA_character_,
           database = db, database_version = dbv, source = src)
  qd <- gp("quast_post_polish_dir", sample)
  cd <- gp("checkm_post_polish_dir", sample)
  asm_log <- gp("assembler_log", sample)
  bak <- gp("bakta_tsv", sample)
  mc <- gp("macsyfinder_crispr_best_solution_tsv", sample)
  mt <- gp("macsyfinder_secretion_best_solution_tsv", sample)
  rj <- gp("antismash_regions_js", sample)
  dplyr::bind_rows(
    vr("QUAST", .first_match(if (is.na(qd)) NA else file.path(qd, "quast.log"),
                             "Version: ([0-9.]+)"), src = "quast.log"),
    if (gc_cfg$mode == "short")
      vr("Unicycler", .first_match(asm_log, "Unicycler version: v?([0-9.]+)"), src = "unicycler.log")
    else vr("Flye", .first_match(asm_log, "Flye ([0-9.]+)"), src = "flye.log"),
    vr("CheckM2", .first_match(if (is.na(cd)) NA else file.path(cd, "checkm2.log"),
                               "CheckM2 version ([0-9.]+)"),
       db = "CheckM2 UniRef100 KO", src = "checkm2.log"),
    vr("Bakta", .first_match(bak, "# Software: v?([0-9.]+)"), db = "Bakta DB",
       dbv = .first_match(bak, "# Database: (v[0-9.]+, \\w+)"), src = "Bakta TSV header"),
    vr("MacSyFinder", .first_match(mc, "# macsyfinder ([0-9.]+)"), db = "CasFinder models",
       dbv = .first_match(mc, "# models : CasFinder-([0-9.]+)"), src = "MacSyFinder TSV header"),
    vr("MacSyFinder (TXSScan)", .first_match(mt, "# macsyfinder ([0-9.]+)"),
       db = "TXSScan models", dbv = .first_match(mt, "# models : TXSScan-([0-9.]+)"),
       src = "MacSyFinder TSV header"),
    vr("antiSMASH", .first_match(rj, '"antismash_version":\\s*"([0-9.]+)"', 200000L),
       db = "MIBiG", src = "antiSMASH regions.js"),
    vr("RGI", NA, db = "CARD", src = "not recorded by the tool output"),
    vr("Phigaro", NA, src = "not recorded by the tool output"),
    vr("mobileOG-db", NA, db = "mobileOG-db", src = "not recorded by the tool output"),
    vr("PanViTa", NA, db = "VFDB", src = "not recorded by the tool output"),
    vr("GenoVi", NA, src = "not recorded by the tool output"),
    vr("mlst", NA, db = "PubMLST", src = "not recorded by the tool output"),
    vr("FastANI", NA, src = "not recorded by the tool output"),
    vr("EzAAI", NA, src = "not recorded by the tool output"),
    vr("Barrnap", NA, src = "not recorded by the tool output"),
    if (has_short_reads) vr("Trimmomatic", NA, src = "not recorded by the tool output"),
    if (has_short_reads) vr("FastQC", NA, src = "not recorded by the tool output"),
    if (has_long_reads) vr("Chopper", NA, src = "not recorded by the tool output"),
    if (is_short) vr("RagTag", NA, src = "not recorded by the tool output"),
    if (is_long) vr("Racon", NA, src = "not recorded by the tool output"))
}

# Methods paragraph the user can paste into a manuscript.
methods_paragraph <- function(sw = SOFTWARE) {
  v <- function(t) { r <- sw[sw$tool == t, ]
    if (!nrow(r) || is.na(r$version[1])) t else sprintf("%s v%s", t, r$version[1]) }
  pre <- switch(gc_cfg$mode,
    short = sprintf("Illumina reads were assessed with FastQC and trimmed with Trimmomatic, assembled de novo with %s, ordered against the supplied reference with RagTag, and polished with Pilon after the trimmed reads were mapped back with BWA and samtools", v("Unicycler")),
    long = sprintf("Long reads were filtered with Chopper, assembled de novo with %s, and polished with Racon after the filtered reads were mapped back with Minimap2", v("Flye")),
    hybrid = sprintf("Illumina reads were assessed with FastQC and trimmed with Trimmomatic, long reads were filtered with Chopper, the long reads were assembled de novo with %s, and the assembly was polished with Pilon after the trimmed Illumina reads were mapped back with BWA and samtools", v("Flye")))
  sprintf("%s. Assembly metrics were computed with %s and genome completeness and contamination with %s, both before and after polishing. Average nucleotide identity to the reference was computed with FastANI, average amino-acid identity with EzAAI, and the percentage of conserved proteins with the POCP script bundled with GAnGA. The polished genome was annotated with %s, ribosomal RNA genes were predicted with Barrnap, and the sequence type was determined with mlst against PubMLST. Antimicrobial resistance determinants were identified with RGI against CARD, virulence factors with PanViTa against VFDB, prophages with Phigaro, mobile genetic elements against mobileOG-db, CRISPR-Cas systems and protein secretion systems with %s using the CasFinder and TXSScan models, and biosynthetic gene clusters with %s. A circular genome map was drawn with GenoVi and read statistics were computed with seqkit. All analyses were run through the GAnGA Snakemake workflow and this report was generated directly from the tool outputs without manual curation.",
    pre, v("QUAST"), v("CheckM2"), v("Bakta"), v("MacSyFinder"), v("antiSMASH"))
}
