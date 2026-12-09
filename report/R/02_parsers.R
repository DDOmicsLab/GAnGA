
# 02_parsers.R -- one small parser per tool output.
# Contract: every parser returns a tibble with the documented columns. On a missing,
# empty or unreadable file it returns that tibble with zero rows and records why,
# so a single missing output can never stop the render. Columns are selected by
# header name, never by position.

PARSE_NOTES <- new.env(parent = emptyenv()); PARSE_NOTES$items <- list()

note_missing <- function(key, reason = NULL, sample = NULL) {
  PARSE_NOTES$items[[length(PARSE_NOTES$items) + 1L]] <- list(
    key = key, path = gp(key, sample), reason = reason %||% why_missing(key, sample),
    tool = gc_cfg$registry[[key]]$tool %||% "unknown",
    module = gc_cfg$registry[[key]]$module %||% "unknown")
  invisible(NULL)
}

# Quarto callout naming the file, the tool and the reason it is not shown.
missing_callout <- function(key, what = NULL, sample = NULL) {
  st <- why_missing(key, sample)
  if (st == "present") return(invisible(NULL))
  spec <- gc_cfg$registry[[key]] %||% list()
  what <- what %||% key
  pth <- gp(key, sample)
  pth <- if (is.na(pth)) "no matching file in the sample folder" else sprintf("<code>%s</code>", pth)
  body <- sprintf("%s is not shown because %s. Expected from %s (module <code>%s</code>, registry key <code>%s</code>): %s.",
                  what, st, spec$tool %||% "an unknown tool", spec$module %||% "unknown", key, pth)
  if (IS_PDF) return(knitr::asis_output(paste0("\n> **Not shown.** ", body, "\n\n")))
  htmltools::HTML(sprintf(
    '<div class="callout callout-style-default callout-warning"><div class="callout-header">
     <div class="callout-title-container">Not shown: %s</div></div>
     <div class="callout-body-container callout-body"><p>%s</p></div></div>', what, body))
}

# Wrap a parser body: on any error return the prototype and record the reason.
safe_parse <- function(key, proto, expr, sample = NULL) {
  if (!has(key, sample)) { note_missing(key, sample = sample); return(proto) }
  out <- try(expr, silent = TRUE)
  if (inherits(out, "try-error")) {
    note_missing(key, paste("the file could not be read:", trimws(as.character(out))), sample)
    return(proto)
  }
  out
}

# Warn, rather than fail silently, when an expected column is absent.
need_cols <- function(d, cols, what) {
  missing <- setdiff(cols, names(d))
  if (length(missing))
    warning(sprintf("%s: expected column(s) not found: %s", what, paste(missing, collapse = ", ")),
            call. = FALSE)
  invisible(d)
}

# ---- reads ------------------------------------------------------------------

PROTO_SEQKIT <- tibble(file = character(), stage = character(), num_seqs = numeric(),
  sum_len = numeric(), min_len = numeric(), avg_len = numeric(), max_len = numeric(),
  N50 = numeric(), Q20_pct = numeric(), Q30_pct = numeric(), GC_pct = numeric())

parse_seqkit_stats <- function(key = "seqkit_stats_tsv", sample = NULL) {
  safe_parse(key, PROTO_SEQKIT, {
    d <- readr::read_tsv(gp(key, sample), show_col_types = FALSE, progress = FALSE)
    names(d) <- gsub("[()%]", "", names(d))
    names(d)[names(d) == "Q20"] <- "Q20_pct"
    names(d)[names(d) == "Q30"] <- "Q30_pct"
    names(d)[names(d) == "GC"]  <- "GC_pct"
    need_cols(d, c("file", "num_seqs", "sum_len"), "seqkit stats")
    d$stage <- infer_read_stage(d$file)
    d
  }, sample)
}

infer_read_stage <- function(f) {
  b <- basename(as.character(f))
  dplyr::case_when(
    grepl("paired", b) & grepl("forward|_R1|_1\\.", b) ~ "trimmed R1",
    grepl("paired", b) & grepl("reverse|_R2|_2\\.", b) ~ "trimmed R2",
    grepl("^filtered", b) ~ "filtered long",
    grepl("_R1|_1\\.", b) ~ "raw R1",
    grepl("_R2|_2\\.", b) ~ "raw R2",
    TRUE ~ "raw long")
}

PROTO_READLEN <- tibble(read_id = character(), length = numeric(), quality = numeric())
parse_seqkit_readlen <- function(key = "seqkit_readlen_tsv", sample = NULL) {
  safe_parse(key, PROTO_READLEN, {
    readr::read_tsv(gp(key, sample), col_names = c("read_id", "length", "quality"),
                    col_types = "cdd", progress = FALSE)
  }, sample)
}

PROTO_RETENTION <- tibble(metric = character(), reads = numeric(), percent = numeric())

parse_trimmomatic_log <- function(sample = NULL) {
  f <- file.path(gp("log_dir", sample), "trimmomatic.log")
  if (is.na(f) || !file.exists(f)) return(PROTO_RETENTION)
  l <- grep("^Input Read Pairs:", readLines(f, warn = FALSE), value = TRUE)
  if (!length(l)) return(PROTO_RETENTION)
  l <- l[length(l)]
  nums <- as.numeric(regmatches(l, gregexpr("[0-9]+(?=[ (])", l, perl = TRUE))[[1]])
  pcts <- as.numeric(gsub("[()%]", "", regmatches(l, gregexpr("\\([0-9.]+%\\)", l))[[1]]))
  tibble(metric = c("input read pairs", "both surviving", "forward only surviving",
                    "reverse only surviving", "dropped"),
         reads = nums[seq_len(5)], percent = c(100, pcts[seq_len(4)]))
}

parse_chopper_log <- function(sample = NULL) {
  f <- file.path(gp("log_dir", sample), "chopper.log")
  if (is.na(f) || !file.exists(f)) return(PROTO_RETENTION)
  l <- grep("^Kept", readLines(f, warn = FALSE), value = TRUE)
  if (!length(l)) return(PROTO_RETENTION)
  n <- as.numeric(regmatches(l[length(l)], gregexpr("[0-9]+", l[length(l)]))[[1]])
  tibble(metric = c("input reads", "kept reads", "discarded reads"),
         reads = c(n[2], n[1], n[2] - n[1]),
         percent = c(100, 100 * n[1] / n[2], 100 * (n[2] - n[1]) / n[2]))
}

parse_fastqc <- function(key, module = "Per base sequence quality", sample = NULL) {
  safe_parse(key, tibble(), {
    fastqcr::qc_read(gp(key, sample), modules = module, verbose = FALSE)[[1]]
  }, sample)
}

parse_fastqc_summary <- function(key, sample = NULL) {
  safe_parse(key, tibble(status = character(), module = character(), sample = character()), {
    fastqcr::qc_read(gp(key, sample), modules = "summary", verbose = FALSE)$summary
  }, sample)
}

# ---- assembly ---------------------------------------------------------------

PROTO_CONTIGS <- tibble(contig = character(), length = numeric(), coverage = numeric(),
                        circular = logical(), repeat_contig = logical())

# Contig lengths from a FASTA. Unicycler headers also carry depth and circularity.
read_fasta_contigs <- function(key, sample = NULL) {
  safe_parse(key, PROTO_CONTIGS, {
    lines <- readLines(gp(key, sample), warn = FALSE)
    h <- which(startsWith(lines, ">"))
    if (!length(h)) stop("no FASTA headers")
    ends <- c(h[-1] - 1L, length(lines))
    lens <- vapply(seq_along(h), function(i)
      if (ends[i] <= h[i]) 0 else sum(nchar(lines[(h[i] + 1L):ends[i]])), numeric(1))
    ht <- sub("^>", "", lines[h])
    depth <- suppressWarnings(as.numeric(sub(".*depth=([0-9.]+)x?.*", "\\1", ht)))
    depth[!grepl("depth=", ht)] <- NA_real_
    circ <- grepl("circular=true", ht, fixed = TRUE)
    circ[!grepl("circular=", ht)] <- NA
    tibble(contig = sub("\\s.*$", "", ht), length = lens, coverage = depth,
           circular = circ, repeat_contig = NA)
  }, sample)
}

# Flye assembly_info.txt is authoritative for depth and circularity.
parse_flye_info <- function(key = "assembly_info_txt", sample = NULL) {
  safe_parse(key, PROTO_CONTIGS, {
    d <- readr::read_tsv(gp(key, sample), show_col_types = FALSE, progress = FALSE)
    names(d) <- sub("^#", "", names(d))
    need_cols(d, c("seq_name", "length", "cov.", "circ."), "Flye assembly_info.txt")
    tibble(contig = d$seq_name, length = as.numeric(d$length),
           coverage = as.numeric(d[["cov."]]), circular = d[["circ."]] == "Y",
           repeat_contig = d[["repeat"]] == "Y")
  }, sample)
}

# Per-contig sequence, used for GC content and GC skew windows.
read_fasta_seqs <- function(key, sample = NULL) {
  f <- gp(key, sample)
  if (is.na(f) || !file.exists(f)) return(list())
  lines <- readLines(f, warn = FALSE)
  h <- which(startsWith(lines, ">"))
  if (!length(h)) return(list())
  ends <- c(h[-1] - 1L, length(lines))
  setNames(lapply(seq_along(h), function(i)
    if (ends[i] <= h[i]) "" else paste(lines[(h[i] + 1L):ends[i]], collapse = "")),
    sub("\\s.*$", "", sub("^>", "", lines[h])))
}

PROTO_QUAST <- tibble(metric = character(), value = character(), stage = character())
parse_quast <- function(key, stage, sample = NULL) {
  safe_parse(key, PROTO_QUAST, {
    raw <- readr::read_tsv(gp(key, sample), show_col_types = FALSE, progress = FALSE,
                           col_types = readr::cols(.default = readr::col_character()))
    d <- if (ncol(raw) == 2 && names(raw)[1] == "Assembly")
      tibble(metric = raw[[1]], value = raw[[2]])
    else tibble(metric = names(raw)[-1], value = unlist(raw[1, -1], use.names = FALSE))
    dplyr::mutate(dplyr::filter(d, nzchar(metric), !is.na(metric)), stage = stage)
  }, sample)
}

quast_value <- function(q, metric) {
  v <- q$value[q$metric == metric]
  if (!length(v)) return(NA_real_)
  suppressWarnings(as.numeric(v[1]))
}

PROTO_RAGTAG <- tibble(metric = character(), value = numeric())
parse_ragtag_stats <- function(key = "ragtag_stats", sample = NULL) {
  safe_parse(key, PROTO_RAGTAG, {
    d <- readr::read_tsv(gp(key, sample), show_col_types = FALSE, progress = FALSE)
    tibble(metric = names(d), value = as.numeric(unlist(d[1, ], use.names = FALSE)))
  }, sample)
}

# ---- genome quality ---------------------------------------------------------

PROTO_CHECKM <- tibble(bin = character(), completeness = numeric(), contamination = numeric(),
  strain_heterogeneity = numeric(), marker_set = character(), genome_size = numeric(),
  gc = numeric(), n_contigs = numeric(), coding_density = numeric(),
  mean_gene_length = numeric(), total_cds = numeric(), stage = character(), tool = character())

parse_checkm <- function(key, stage, want = NULL, sample = NULL) {
  safe_parse(key, PROTO_CHECKM, {
    f <- gp(key, sample)
    if (grepl("^Name\\tCompleteness", readLines(f, n = 1, warn = FALSE))) {   # CheckM2
      d <- readr::read_tsv(f, show_col_types = FALSE, progress = FALSE)
      need_cols(d, c("Name", "Completeness", "Contamination", "Coding_Density"), "CheckM2")
      out <- tibble(bin = d$Name, completeness = d$Completeness, contamination = d$Contamination,
        strain_heterogeneity = NA_real_, marker_set = d$Completeness_Model_Used,
        genome_size = d$Genome_Size, gc = 100 * d$GC_Content, n_contigs = d$Total_Contigs,
        coding_density = 100 * d$Coding_Density, mean_gene_length = d$Average_Gene_Length,
        total_cds = d$Total_Coding_Sequences, stage = stage, tool = "CheckM2")
    } else {                                                                   # CheckM1
      d <- utils::read.table(f, header = FALSE, fill = TRUE, comment.char = "-",
                             stringsAsFactors = FALSE)
      d <- d[grepl("^[A-Za-z]", d$V1), ]
      out <- tibble(bin = d$V1, completeness = as.numeric(d[[ncol(d) - 2]]),
        contamination = as.numeric(d[[ncol(d) - 1]]),
        strain_heterogeneity = as.numeric(d[[ncol(d)]]), marker_set = as.character(d$V2),
        genome_size = NA_real_, gc = NA_real_, n_contigs = NA_real_, coding_density = NA_real_,
        mean_gene_length = NA_real_, total_cds = NA_real_, stage = stage, tool = "CheckM1")
    }
    if (!is.null(want) && nrow(out) > 1) {
      pick <- which(out$bin %in% c(want, paste0(want, "_final")))
      out <- if (length(pick)) out[pick[length(pick)], ] else out[1, ]
    }
    out
  }, sample)
}

# ---- taxonomy ---------------------------------------------------------------

PROTO_FASTANI <- tibble(query = character(), reference = character(), ani = numeric(),
  matched_fragments = numeric(), total_fragments = numeric(),
  aligned_fraction = numeric(), stage = character())

parse_fastani <- function(key, stage, sample = NULL) {
  safe_parse(key, PROTO_FASTANI, {
    d <- readr::read_tsv(gp(key, sample), col_names = c("query", "reference", "ani",
      "matched_fragments", "total_fragments"), col_types = "ccddd", progress = FALSE)
    dplyr::mutate(d, aligned_fraction = 100 * matched_fragments / total_fragments, stage = stage)
  }, sample)
}

PROTO_EZAAI <- tibble(label_1 = character(), label_2 = character(), aai = numeric(),
  cds_1 = numeric(), cds_2 = numeric(), matched = numeric(), proteome_cov = numeric())
parse_ezaai <- function(key = "ezaai_tsv", sample = NULL) {
  safe_parse(key, PROTO_EZAAI, {
    d <- readr::read_tsv(gp(key, sample), show_col_types = FALSE, progress = FALSE)
    need_cols(d, c("Label 1", "Label 2", "AAI"), "EzAAI")
    tibble(label_1 = d$`Label 1`, label_2 = d$`Label 2`, aai = d$AAI,
           cds_1 = d$`CDS count 1`, cds_2 = d$`CDS count 2`, matched = d$`Matched count`,
           proteome_cov = 100 * d$`Proteome cov.`)
  }, sample)
}

PROTO_POCP <- tibble(genome_1 = character(), genome_2 = character(), pocp = numeric())
parse_pocp <- function(key = "pocp_matrix_tsv", sample = NULL) {
  safe_parse(key, PROTO_POCP, {
    d <- readr::read_tsv(gp(key, sample), show_col_types = FALSE, progress = FALSE)
    long <- tidyr::pivot_longer(d, -1, names_to = "genome_2", values_to = "pocp")
    names(long)[1] <- "genome_1"
    dplyr::filter(long, genome_1 != genome_2)
  }, sample)
}

PROTO_MLST <- tibble(file = character(), scheme = character(), st = character(),
                     allele = character(), allele_id = character())
parse_mlst <- function(key = "mlst_csv", sample = NULL) {
  safe_parse(key, PROTO_MLST, {
    f <- strsplit(readLines(gp(key, sample), warn = FALSE)[1], "\t", fixed = TRUE)[[1]]
    if (length(f) < 3) stop("unexpected mlst line")
    alleles <- if (length(f) > 3) f[-(1:3)] else NA_character_
    tibble(file = f[1], scheme = f[2], st = f[3],
           allele = ifelse(is.na(alleles), NA_character_, sub("\\(.*", "", alleles)),
           allele_id = ifelse(is.na(alleles), NA_character_, sub(".*\\((.*)\\)", "\\1", alleles)))
  }, sample)
}

PROTO_RRNA <- tibble(gene = character(), contig = character(), start = numeric(),
  end = numeric(), strand = character(), length = numeric(), sequence = character())
parse_barrnap <- function(key = "barrnap_fasta", sample = NULL) {
  safe_parse(key, PROTO_RRNA, {
    lines <- readLines(gp(key, sample), warn = FALSE)
    h <- which(startsWith(lines, ">"))
    if (!length(h)) stop("no rRNA sequences")
    ends <- c(h[-1] - 1L, length(lines))
    seqs <- vapply(seq_along(h), function(i)
      paste(lines[(h[i] + 1L):ends[i]], collapse = ""), character(1))
    ht <- sub("^>", "", lines[h]); loc <- sub(".*::", "", ht)
    tibble(gene = sub("::.*", "", ht), contig = sub(":.*", "", loc),
           start = as.numeric(sub(".*:([0-9]+)-.*", "\\1", loc)),
           end = as.numeric(sub(".*-([0-9]+)\\(.*", "\\1", loc)),
           strand = sub(".*\\((.)\\)$", "\\1", loc), length = nchar(seqs), sequence = seqs)
  }, sample)
}

# ---- annotation -------------------------------------------------------------

PROTO_BAKTA_SUM <- tibble(item = character(), value = character(), section = character())
parse_bakta_summary <- function(key = "bakta_txt", sample = NULL) {
  safe_parse(key, PROTO_BAKTA_SUM, {
    sec <- ""; out <- list()
    for (l in readLines(gp(key, sample), warn = FALSE)) {
      if (!nzchar(trimws(l)) || !grepl(":", l, fixed = TRUE)) next
      kv <- strsplit(l, ":", fixed = TRUE)[[1]]
      kk <- trimws(kv[1]); vv <- trimws(paste(kv[-1], collapse = ":"))
      if (!nzchar(vv)) { sec <- kk; next }
      out[[length(out) + 1L]] <- tibble(item = kk, value = vv, section = sec)
    }
    dplyr::bind_rows(out)
  }, sample)
}

bakta_feature_counts <- function(s) {
  want <- c("CDSs", "hypotheticals", "pseudogenes", "tRNAs", "tmRNAs", "rRNAs", "ncRNAs",
            "ncRNA regions", "CRISPR arrays", "sORFs", "oriCs", "oriVs", "oriTs",
            "signal peptides", "gaps")
  d <- dplyr::filter(s, item %in% want)
  if (!nrow(d)) return(tibble(feature = character(), count = numeric()))
  tibble(feature = d$item, count = suppressWarnings(as.numeric(d$value)))
}

PROTO_BAKTA <- tibble(contig = character(), type = character(), start = numeric(),
  stop = numeric(), strand = character(), locus_tag = character(), gene = character(),
  product = character(), dbxrefs = character(), length = numeric())

parse_bakta_features <- function(key = "bakta_tsv", sample = NULL) {
  safe_parse(key, PROTO_BAKTA, {
    d <- readr::read_tsv(gp(key, sample), comment = "#", col_names = c("contig", "type",
      "start", "stop", "strand", "locus_tag", "gene", "product", "dbxrefs"),
      col_types = readr::cols(.default = readr::col_character()), progress = FALSE)
    d <- dplyr::filter(d, contig != "#Sequence Id", !is.na(start), grepl("^[0-9]+$", start))
    dplyr::mutate(d, start = as.numeric(start), stop = as.numeric(stop),
                  length = abs(stop - start) + 1)
  }, sample)
}

COG_NAMES <- c(
  A = "RNA processing and modification", B = "Chromatin structure and dynamics",
  C = "Energy production and conversion", D = "Cell cycle control and mitosis",
  E = "Amino acid metabolism and transport", F = "Nucleotide metabolism and transport",
  G = "Carbohydrate metabolism and transport", H = "Coenzyme metabolism",
  I = "Lipid metabolism", J = "Translation, ribosome structure and biogenesis",
  K = "Transcription", L = "Replication, recombination and repair",
  M = "Cell wall, membrane and envelope biogenesis", N = "Cell motility",
  O = "Post-translational modification, protein turnover, chaperones",
  P = "Inorganic ion transport and metabolism",
  Q = "Secondary metabolite biosynthesis, transport and catabolism",
  R = "General function prediction only", S = "Function unknown",
  T = "Signal transduction", U = "Intracellular trafficking and secretion",
  V = "Defence mechanisms", W = "Extracellular structures",
  X = "Mobilome: prophages and transposons", Y = "Nuclear structure", Z = "Cytoskeleton",
  Unclassified = "Unclassified")

PROTO_COG <- tibble(category = character(), supergroup = character(), count = numeric(),
                    percent = numeric(), source = character())

parse_genovi_cog <- function(key = "genovi_cog_counts_csv", sample = NULL) {
  safe_parse(key, PROTO_COG, {
    raw <- utils::read.csv(gp(key, sample), header = FALSE, check.names = FALSE,
                           stringsAsFactors = FALSE)
    sg <- as.character(raw[1, -1]); codes <- as.character(raw[2, -1])
    sg[is.na(sg)] <- ""; last <- ""
    for (i in seq_along(sg)) { if (nzchar(sg[i])) last <- sg[i] else sg[i] <- last }
    sg[!nzchar(sg)] <- "Unclassified"
    m <- matrix(suppressWarnings(as.numeric(unlist(raw[-(1:2), -1], use.names = FALSE))),
                ncol = length(codes), byrow = TRUE)
    counts <- colSums(m, na.rm = TRUE)
    tibble(category = codes, supergroup = sg, count = counts,
           percent = 100 * counts / sum(counts), source = "GenoVi")
  }, sample)
}

# Fallback when GenoVi failed: COG letters from the Bakta cross-references.
cog_from_bakta <- function(features) {
  if (!nrow(features)) return(PROTO_COG)
  x <- features$dbxrefs[features$type == "cds"]; x <- x[!is.na(x)]
  cats <- sub("COG:", "", regmatches(x, regexpr("COG:[A-Z]+", x)))
  lf <- unlist(strsplit(cats, ""))
  if (!length(lf)) return(PROTO_COG)
  tb <- as.data.frame(table(lf), stringsAsFactors = FALSE)
  tibble(category = tb[[1]], supergroup = "from Bakta COG cross-references",
         count = tb[[2]], percent = 100 * tb[[2]] / sum(tb[[2]]), source = "Bakta")
}

PROTO_GENOVI_STATS <- tibble(replicon = character(), size_bp = numeric(),
  gc_percent = numeric(), cds = numeric(), trna = numeric(), rrna = numeric())
parse_genovi_stats <- function(key = "genovi_general_stats_csv", sample = NULL) {
  safe_parse(key, PROTO_GENOVI_STATS, {
    d <- utils::read.csv(gp(key, sample), check.names = FALSE, stringsAsFactors = FALSE)
    tibble(replicon = as.character(d[[1]]), size_bp = as.numeric(d[[2]]),
           gc_percent = as.numeric(d[[3]]), cds = as.numeric(d[[4]]),
           trna = as.numeric(d[[5]]), rrna = as.numeric(d[[6]]))
  }, sample)
}

# ---- resistome --------------------------------------------------------------

PROTO_RGI <- tibble(orf_id = character(), contig = character(), start = numeric(),
  stop = numeric(), strand = character(), cut_off = character(), best_hit_aro = character(),
  aro = character(), identity = numeric(), ref_coverage = numeric(), model_type = character(),
  drug_class = character(), resistance_mechanism = character(), amr_gene_family = character(),
  nudged = character())

parse_rgi <- function(key = "rgi_txt", include_loose = NULL, sample = NULL) {
  include_loose <- include_loose %||% isTRUE(OPT$rgi_include_loose)
  out <- safe_parse(key, PROTO_RGI, {
    cols <- readr::cols_only(
      ORF_ID = readr::col_character(), Contig = readr::col_character(),
      Start = readr::col_double(), Stop = readr::col_double(),
      Orientation = readr::col_character(), Cut_Off = readr::col_character(),
      Best_Hit_ARO = readr::col_character(), ARO = readr::col_character(),
      Best_Identities = readr::col_double(), Model_type = readr::col_character(),
      `Drug Class` = readr::col_character(), `Resistance Mechanism` = readr::col_character(),
      `AMR Gene Family` = readr::col_character(),
      `Percentage Length of Reference Sequence` = readr::col_double(),
      Nudged = readr::col_character())
    d <- readr::read_tsv(gp(key, sample), col_types = cols, progress = FALSE)
    tibble(orf_id = d$ORF_ID, contig = d$Contig, start = d$Start, stop = d$Stop,
      strand = d$Orientation, cut_off = d$Cut_Off, best_hit_aro = d$Best_Hit_ARO,
      aro = d$ARO, identity = d$Best_Identities,
      ref_coverage = d$`Percentage Length of Reference Sequence`, model_type = d$Model_type,
      drug_class = d$`Drug Class`, resistance_mechanism = d$`Resistance Mechanism`,
      amr_gene_family = d$`AMR Gene Family`, nudged = d$Nudged)
  }, sample)
  if (!include_loose) out <- dplyr::filter(out, cut_off %in% c("Perfect", "Strict"))
  out
}

# CARD lists several drug classes or mechanisms per hit, separated by semicolons.
split_terms <- function(d, col) {
  if (!nrow(d)) return(tibble(term = character(), cut_off = character()))
  x <- strsplit(ifelse(is.na(d[[col]]), "unclassified", d[[col]]), ";\\s*")
  tibble(term = unlist(x), cut_off = rep(d$cut_off, lengths(x)))
}

# ---- virulome ---------------------------------------------------------------

PROTO_VF <- tibble(gene = character(), identity = numeric(), strain = character())
parse_panvita_matrix <- function(key = "panvita_matrix_csv", sample = NULL) {
  safe_parse(key, PROTO_VF, {
    d <- utils::read.csv(gp(key, sample), check.names = FALSE, stringsAsFactors = FALSE)
    d <- d[, colSums(!is.na(d)) > 0, drop = FALSE]
    strain <- as.character(d[[1]]); vals <- d[, -1, drop = FALSE]
    long <- tidyr::pivot_longer(tibble::as_tibble(vals), dplyr::everything(),
                                names_to = "gene", values_to = "identity")
    long$strain <- rep(strain, each = ncol(vals))
    dplyr::filter(long, !is.na(identity))[, c("gene", "identity", "strain")]
  }, sample)
}

PROTO_VF_MECH <- tibble(mechanism = character(), core = numeric(), accessory = numeric(),
                        exclusive = numeric())
parse_panvita_mechanisms <- function(key = "panvita_mechanisms_csv", sample = NULL) {
  safe_parse(key, PROTO_VF_MECH, {
    d <- utils::read.csv(gp(key, sample), check.names = FALSE, stringsAsFactors = FALSE)
    tibble(mechanism = as.character(d[[1]]), core = as.numeric(d[[2]]),
           accessory = as.numeric(d[[3]]), exclusive = as.numeric(d[[4]]))
  }, sample)
}

# PanViTa keys its alignment tables on Bakta locus tags, which is what lets the
# report place virulence factors on the genome. Tabular_2 holds the retained hits.
PROTO_VF_HITS <- tibble(locus_tag = character(), vfdb_hit = character(),
  identity = numeric(), coverage = numeric(), evalue = numeric(), retained = logical())

parse_panvita_hits <- function(sample = NULL) {
  read_one <- function(key, retained) {
    safe_parse(key, PROTO_VF_HITS, {
      d <- readr::read_tsv(gp(key, sample), col_names = FALSE, progress = FALSE,
                           col_types = readr::cols(.default = readr::col_character()))
      tibble(locus_tag = d$X1, vfdb_hit = d$X2,
             identity = suppressWarnings(as.numeric(d$X3)),
             coverage = suppressWarnings(as.numeric(d$X4)),
             evalue = suppressWarnings(as.numeric(d$X11)), retained = retained)
    }, sample)
  }
  all_hits <- read_one("panvita_tabular1_tab", FALSE)
  kept <- read_one("panvita_tabular2_tab", TRUE)
  if (nrow(kept)) {
    all_hits <- dplyr::filter(all_hits, !locus_tag %in% kept$locus_tag)
    all_hits <- dplyr::bind_rows(kept, all_hits)
  }
  all_hits
}

# ---- mobilome ---------------------------------------------------------------

PROTO_PHIGARO <- tibble(contig = character(), prophage_id = character(), begin = numeric(),
  end = numeric(), length = numeric(), transposable = character(), taxonomy = character())
parse_phigaro <- function(key = "phigaro_tsv", sample = NULL) {
  safe_parse(key, PROTO_PHIGARO, {
    d <- readr::read_tsv(gp(key, sample), show_col_types = FALSE, progress = FALSE)
    if (!nrow(d)) return(PROTO_PHIGARO)
    need_cols(d, c("scaffold", "begin", "end"), "Phigaro")
    tibble(contig = d$scaffold, prophage_id = d$id, begin = as.numeric(d$begin),
           end = as.numeric(d$end), length = as.numeric(d$end) - as.numeric(d$begin) + 1,
           transposable = as.character(d$transposable), taxonomy = d$taxonomy)
  }, sample)
}

PROTO_MOBILEOG <- tibble(contig = character(), bacteriophages = numeric(),
  insertion_sequences = numeric(), integrative_elements = numeric(), multiple = numeric(),
  plasmids = numeric(), total_hits = numeric(), unique_orfs = numeric())
parse_mobileog_summary <- function(key = "mobileog_summary_csv", sample = NULL) {
  safe_parse(key, PROTO_MOBILEOG, {
    d <- utils::read.csv(gp(key, sample), check.names = FALSE, stringsAsFactors = FALSE)
    g <- function(n) if (n %in% names(d)) as.numeric(d[[n]]) else rep(NA_real_, nrow(d))
    tibble(contig = as.character(d[["Specific Contig"]]), bacteriophages = g("Bacteriophages"),
      insertion_sequences = g("Insertion sequences"),
      integrative_elements = g("Integrative elements"), multiple = g("Multiple"),
      plasmids = g("Plasmids"), total_hits = g("Total Number of Hits"),
      unique_orfs = g("Amount of Unique ORFs"))
  }, sample)
}

# The alignment CSV has a duplicated header name and ragged trailing fields, so it is
# read with sanitised names and accessed by name.
PROTO_MOBILEOG_ALN <- tibble(gene = character(), mobileog_id = character(),
  major_category = character(), minor_category = character(), contig = character(),
  orf = character(), start = numeric(), end = numeric(), identity = numeric(),
  evalue = numeric(), source_database = character(), evidence = character())
parse_mobileog_alignment <- function(key = "mobileog_alignment_csv", sample = NULL) {
  safe_parse(key, PROTO_MOBILEOG_ALN, {
    d <- utils::read.csv(gp(key, sample), check.names = TRUE, stringsAsFactors = FALSE)
    g <- function(n) if (n %in% names(d)) d[[n]] else rep(NA, nrow(d))
    orf <- as.character(g("Contig.ORF.Name"))
    tibble(gene = as.character(g("Gene.Name")), mobileog_id = as.character(g("mobileOG.ID")),
      major_category = as.character(g("Major.mobileOG.Category")),
      minor_category = as.character(g("Minor.mobileOG.Category")),
      # mobileOG names an ORF "<contig>_<index>"; the contig is what the rest of the
      # report joins on, so the index is stripped and the ORF id kept beside it.
      contig = sub("_[0-9]+$", "", orf), orf = orf,
      start = suppressWarnings(as.numeric(g("ORF_Start"))),
      end = suppressWarnings(as.numeric(g("ORF_End"))),
      identity = suppressWarnings(as.numeric(g("Pident"))),
      evalue = suppressWarnings(as.numeric(g("e.value"))),
      source_database = as.character(g("Source.Database")),
      evidence = as.character(g("Evidence.Type")))
  }, sample)
}

PROTO_MACSY <- tibble(replicon = character(), system_id = character(), model = character(),
  gene_name = character(), hit_id = character(), hit_pos = numeric(),
  gene_status = character(), wholeness = numeric(), score = numeric(), loci = numeric())
parse_macsyfinder <- function(key, sample = NULL) {
  safe_parse(key, PROTO_MACSY, {
    lines <- readLines(gp(key, sample), warn = FALSE)
    hdr <- which(startsWith(lines, "replicon\t"))
    if (!length(hdr)) {                       # "no systems found" is a result, not a failure
      note_missing(key, "the tool ran and found no system", sample)
      return(PROTO_MACSY)
    }
    d <- readr::read_tsv(I(lines[hdr[1]:length(lines)]), show_col_types = FALSE,
                         progress = FALSE, comment = "#")
    d <- dplyr::filter(d, !is.na(sys_id))
    tibble(replicon = d$replicon, system_id = d$sys_id, model = sub(".*/", "", d$model_fqn),
      gene_name = d$gene_name, hit_id = d$hit_id, hit_pos = as.numeric(d$hit_pos),
      gene_status = d$hit_status, wholeness = as.numeric(d$sys_wholeness),
      score = as.numeric(d$sys_score), loci = as.numeric(d$sys_loci))
  }, sample)
}

macsy_systems <- function(d) {
  if (!nrow(d)) return(tibble(system_id = character(), model = character(),
    wholeness = numeric(), score = numeric(), n_genes = numeric(), loci = numeric()))
  dplyr::summarise(dplyr::group_by(d, system_id, model), wholeness = max(wholeness),
    score = max(score), n_genes = dplyr::n(), loci = max(loci), .groups = "drop")
}

PROTO_CRISPR_CI <- tibble(sequence = character(), subtype = character(), score = numeric())
parse_crispr_casidentifier <- function(key = "crispr_prediction_csv", sample = NULL) {
  safe_parse(key, PROTO_CRISPR_CI, {
    d <- utils::read.csv(gp(key, sample), check.names = FALSE, stringsAsFactors = FALSE)
    long <- tidyr::pivot_longer(tibble::as_tibble(d), -1, names_to = "subtype",
                                values_to = "score")
    names(long)[1] <- "sequence"
    dplyr::filter(long, !is.na(score))
  }, sample)
}

# ---- secondary metabolism ---------------------------------------------------

PROTO_BGC <- tibble(region = character(), contig = character(), start = numeric(),
  end = numeric(), length = numeric(), type = character(), products = character(),
  most_similar_cluster = character(), similarity_percent = numeric())

# regions.js is 1-13 MB; the full antiSMASH JSON is an order of magnitude larger.
parse_antismash <- function(key = "antismash_regions_js", sample = NULL) {
  safe_parse(key, PROTO_BGC, {
    txt <- paste(readLines(gp(key, sample), warn = FALSE), collapse = "\n")
    rec <- jsonlite::fromJSON(sub(";\\s*$", "", regmatches(txt,
      regexpr("(?s)(?<=var recordData = ).*?\\](?=;)", txt, perl = TRUE))),
      simplifyVector = FALSE)
    res_txt <- regmatches(txt, regexpr("(?s)(?<=var resultsData = ).*?\\}(?=;)", txt, perl = TRUE))
    res <- if (length(res_txt)) jsonlite::fromJSON(res_txt, simplifyVector = FALSE) else list()
    rows <- list()
    for (r in rec) for (g in r$regions) {
      sim <- best_mibig_hit(res[[g$anchor %||% ""]])
      rows[[length(rows) + 1L]] <- tibble(
        region = sprintf("%s region %03d", r$seq_id, g$idx), contig = r$seq_id,
        start = as.numeric(g$start), end = as.numeric(g$end),
        length = as.numeric(g$end) - as.numeric(g$start) + 1,
        type = paste(unlist(g$products), collapse = ", "),
        products = paste(unlist(g$product_categories), collapse = ", "),
        most_similar_cluster = sim$cluster, similarity_percent = sim$similarity)
    }
    if (!length(rows)) return(PROTO_BGC)
    dplyr::bind_rows(rows)
  }, sample)
}

# Similarity = share of genes in the matched MIBiG cluster linked to a query gene.
best_mibig_hit <- function(anchor_results) {
  empty <- list(cluster = NA_character_, similarity = NA_real_)
  cc <- anchor_results[["antismash.modules.cluster_compare"]]
  if (is.null(cc)) return(empty)
  best <- empty
  for (db in cc) for (m in db) {
    refs <- m$reference_clusters
    if (is.null(refs)) next
    for (nm in names(refs)) {
      genes <- refs[[nm]]$genes
      if (!length(genes)) next
      linked <- sum(vapply(genes, function(g) length(g$linked) > 0, logical(1)))
      sim <- 100 * linked / length(genes)
      if (is.na(best$similarity) || sim > best$similarity)
        best <- list(cluster = sub(":.*", "", nm), similarity = sim)
    }
  }
  best
}

# ---- provenance -------------------------------------------------------------

PROTO_VERSIONS <- tibble(tool = character(), version = character(), conda_env = character(),
  database = character(), database_version = character(), source = character())
parse_software_versions <- function(key = "software_versions_tsv", sample = NULL) {
  safe_parse(key, PROTO_VERSIONS, {
    readr::read_tsv(gp(key, sample), show_col_types = FALSE, progress = FALSE)
  }, sample)
}
