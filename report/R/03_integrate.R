
# 03_integrate.R -- cross-tool joins.
#
# Everything here rests on one idea: every tool's hits can be placed on the
# coordinate system of the final polished assembly, either because the tool reports
# contig coordinates directly (RGI, Phigaro, mobileOG-db, antiSMASH, Barrnap) or
# because it reports a Bakta locus tag that the Bakta table resolves to coordinates
# (PanViTa virulence factors, MacSyFinder CRISPR-Cas and secretion-system genes).
# The joined table is written to data/features.tsv so users can reuse it.

FEATURE_CLASSES <- c("AMR gene", "Virulence factor", "Mobile element", "Prophage",
                     "CRISPR-Cas gene", "Secretion system gene", "BGC region", "rRNA")

PROTO_FEATURES <- tibble(sample = character(), contig = character(), start = numeric(),
  end = numeric(), strand = character(), feature_class = character(),
  feature_id = character(), name = character(), detail = character(),
  score = numeric(), tool = character())

# Resolve Bakta locus tags to contig coordinates.
.locus_map <- function(bakta) {
  if (!nrow(bakta)) return(tibble(locus_tag = character(), contig = character(),
                                  start = numeric(), end = numeric(), strand = character()))
  dplyr::transmute(dplyr::filter(bakta, !is.na(locus_tag), nzchar(locus_tag)),
                   locus_tag, contig, start, end = stop, strand)
}

# One tidy table of every placed feature in a genome.
build_feature_table <- function(sample = gc_cfg$sample, bakta = NULL) {
  bakta <- bakta %||% parse_bakta_features(sample = sample)
  lm <- .locus_map(bakta)
  parts <- list()

  rgi <- parse_rgi(sample = sample)
  if (nrow(rgi)) parts$amr <- tibble(sample = sample, contig = rgi$contig,
    start = pmin(rgi$start, rgi$stop), end = pmax(rgi$start, rgi$stop), strand = rgi$strand,
    feature_class = "AMR gene", feature_id = rgi$aro, name = rgi$best_hit_aro,
    detail = rgi$drug_class, score = rgi$identity, tool = "RGI")

  vf <- parse_panvita_hits(sample = sample)
  vf <- dplyr::filter(vf, retained | identity >= (OPT$min_vf_identity %||% 0))
  vf <- dplyr::inner_join(vf, lm, by = "locus_tag")
  if (nrow(vf)) parts$vf <- tibble(sample = sample, contig = vf$contig, start = vf$start,
    end = vf$end, strand = vf$strand, feature_class = "Virulence factor",
    feature_id = vf$locus_tag, name = sub("\\(.*", "", vf$vfdb_hit), detail = vf$vfdb_hit,
    score = vf$identity, tool = "PanViTa (VFDB)")

  mob <- parse_mobileog_alignment(sample = sample)
  mob <- dplyr::filter(mob, !is.na(start), !is.na(end), !is.na(contig))
  if (nrow(mob)) parts$mge <- tibble(sample = sample, contig = mob$contig,
    start = pmin(mob$start, mob$end), end = pmax(mob$start, mob$end), strand = NA_character_,
    feature_class = "Mobile element", feature_id = mob$mobileog_id, name = mob$gene,
    detail = mob$major_category, score = mob$identity, tool = "mobileOG-db")

  phi <- parse_phigaro(sample = sample)
  if (nrow(phi)) parts$phage <- tibble(sample = sample, contig = phi$contig,
    start = phi$begin, end = phi$end, strand = NA_character_, feature_class = "Prophage",
    feature_id = phi$prophage_id, name = phi$prophage_id, detail = phi$taxonomy,
    score = NA_real_, tool = "Phigaro")

  for (nm in c("CRISPR-Cas gene", "Secretion system gene")) {
    key <- if (nm == "CRISPR-Cas gene") "macsyfinder_crispr_best_solution_tsv"
           else "macsyfinder_secretion_best_solution_tsv"
    ms <- parse_macsyfinder(key, sample = sample)
    if (!nrow(ms)) next
    ms <- dplyr::inner_join(dplyr::rename(ms, locus_tag = hit_id), lm, by = "locus_tag")
    if (!nrow(ms)) next
    parts[[nm]] <- tibble(sample = sample, contig = ms$contig, start = ms$start,
      end = ms$end, strand = ms$strand, feature_class = nm, feature_id = ms$system_id,
      name = ms$gene_name, detail = ms$model, score = ms$wholeness,
      tool = "MacSyFinder")
  }

  bgc <- parse_antismash(sample = sample)
  if (nrow(bgc)) parts$bgc <- tibble(sample = sample, contig = bgc$contig, start = bgc$start,
    end = bgc$end, strand = NA_character_, feature_class = "BGC region",
    feature_id = bgc$region, name = bgc$type, detail = bgc$most_similar_cluster,
    score = bgc$similarity_percent, tool = "antiSMASH")

  rr <- parse_barrnap(sample = sample)
  if (nrow(rr)) parts$rrna <- tibble(sample = sample, contig = rr$contig, start = rr$start,
    end = rr$end, strand = rr$strand, feature_class = "rRNA", feature_id = rr$gene,
    name = rr$gene, detail = NA_character_, score = NA_real_, tool = "Barrnap")

  if (!length(parts)) return(PROTO_FEATURES)
  out <- dplyr::bind_rows(parts)
  dplyr::arrange(dplyr::filter(out, !is.na(start), !is.na(end)), contig, start)
}

# ---- I1: contig atlas and replicon triage ----------------------------------

# Depth and circularity come from Flye for long and hybrid runs and from the
# Unicycler FASTA headers for short runs; both are merged with the polished contigs.
contig_basics <- function(sample = gc_cfg$sample) {
  pol <- read_fasta_contigs("polished_fasta", sample)
  info <- parse_flye_info(sample = sample)
  if (!nrow(info)) info <- read_fasta_contigs("assembly_fasta", sample)
  seqs <- read_fasta_seqs("polished_fasta", sample)
  gc <- if (length(seqs)) tibble(contig = names(seqs),
    gc_percent = vapply(seqs, function(s) {
      s <- toupper(s); 100 * (lengths(regmatches(s, gregexpr("[GC]", s)))) / max(1, nchar(s))
    }, numeric(1))) else tibble(contig = character(), gc_percent = numeric())
  if (!nrow(pol)) return(tibble())
  out <- dplyr::left_join(dplyr::select(pol, contig, length), gc, by = "contig")
  # Flye and Pilon keep contig names, so a direct join works; fall back on order.
  cov <- dplyr::select(info, contig, coverage, circular, repeat_contig)
  if (sum(out$contig %in% cov$contig) == 0 && nrow(cov) == nrow(out)) cov$contig <- out$contig
  dplyr::left_join(out, cov, by = "contig")
}

# Conservative, evidence-stating replicon triage. Never calls a plasmid outright.
classify_replicons <- function(basics, features, plasmid_max_bp = 5e5) {
  if (!nrow(basics)) return(basics)
  ref_depth <- stats::weighted.mean(basics$coverage[basics$length >= max(basics$length) * 0.5],
                                    basics$length[basics$length >= max(basics$length) * 0.5],
                                    na.rm = TRUE)
  mge_plasmid <- features %>%
    dplyr::filter(feature_class == "Mobile element", grepl("plasmid", detail, ignore.case = TRUE)) %>%
    dplyr::count(contig, name = "plasmid_mge_hits")
  d <- dplyr::left_join(basics, mge_plasmid, by = "contig")
  d$plasmid_mge_hits[is.na(d$plasmid_mge_hits)] <- 0
  d$depth_ratio <- if (all(is.na(d$coverage))) NA_real_ else d$coverage / ref_depth
  longest <- d$contig[which.max(d$length)]

  ev <- vector("list", nrow(d)); cls <- character(nrow(d))
  for (i in seq_len(nrow(d))) {
    e <- character()
    if (isTRUE(d$circular[i])) e <- c(e, "circular")
    if (!is.na(d$depth_ratio[i]) && d$depth_ratio[i] >= 1.5) e <- c(e, "elevated read depth")
    if (d$plasmid_mge_hits[i] > 0) e <- c(e, sprintf("%d plasmid-associated mobileOG hit(s)",
                                                     d$plasmid_mge_hits[i]))
    cls[i] <- if (d$contig[i] == longest && d$length[i] >= 1e6) "chromosome-like"
      else if (d$length[i] <= plasmid_max_bp && length(e) >= 2) "plasmid-like"
      else if (d$length[i] < 1e4 && !length(e)) "small contig"
      else if (d$length[i] >= 1e6) "chromosome-like"
      else "undetermined"
    ev[[i]] <- if (length(e)) paste(e, collapse = "; ") else "no plasmid evidence"
  }
  d$replicon_class <- cls; d$replicon_evidence <- unlist(ev)
  d
}

# The contig atlas: one row per contig with every feature class counted.
build_contig_atlas <- function(sample = gc_cfg$sample, features = NULL, bakta = NULL) {
  basics <- contig_basics(sample)
  if (!nrow(basics)) return(tibble())
  features <- features %||% build_feature_table(sample, bakta)
  bakta <- bakta %||% parse_bakta_features(sample = sample)
  cds <- if (nrow(bakta)) dplyr::count(dplyr::filter(bakta, type == "cds"), contig, name = "n_cds")
         else tibble(contig = character(), n_cds = integer())
  counts <- features %>% dplyr::count(contig, feature_class) %>%
    tidyr::pivot_wider(names_from = feature_class, values_from = n, values_fill = 0)
  atlas <- basics %>% dplyr::left_join(cds, by = "contig") %>%
    dplyr::left_join(counts, by = "contig")
  for (fc in FEATURE_CLASSES) if (!fc %in% names(atlas)) atlas[[fc]] <- 0
  # Only counts are zero-filled: a missing read depth means unknown, not zero.
  count_cols <- c(FEATURE_CLASSES, "n_cds")
  for (cc in intersect(count_cols, names(atlas)))
    atlas[[cc]][is.na(atlas[[cc]])] <- 0
  atlas <- classify_replicons(atlas, features)
  dplyr::arrange(atlas, dplyr::desc(length))
}

# ---- I2: AMR-MGE co-localisation -------------------------------------------

# Bakta products that indicate a recombination or mobility function.
MOBILITY_PRODUCT_RE <- "integrase|transposase|recombinase|resolvase|relaxase|conjugal|conjugative|IS[0-9]{2,}|insertion sequence|mobilisation|mobilization"

# For every AMR determinant: how far is the nearest mobility signal, is it inside a
# prophage, and does it sit on a contig that looks like a plasmid?
amr_mge_context <- function(sample = gc_cfg$sample, features = NULL, atlas = NULL,
                            bakta = NULL, window = NULL) {
  window <- window %||% OPT$coloc_window_bp
  features <- features %||% build_feature_table(sample, bakta)
  bakta <- bakta %||% parse_bakta_features(sample = sample)
  amr <- dplyr::filter(features, feature_class == "AMR gene")
  proto <- tibble(sample = character(), gene = character(), aro = character(),
    contig = character(), start = numeric(), end = numeric(), drug_class = character(),
    nearest_mge = character(), distance_to_mge_bp = numeric(), inside_prophage = character(),
    mobility_gene_within_window = character(), replicon_class = character(),
    mobilisation_context = character())
  if (!nrow(amr)) return(proto)

  mge <- dplyr::filter(features, feature_class == "Mobile element")
  # Bakta CDS whose product names a mobility function, which mobileOG-db can miss.
  mobil <- if (nrow(bakta)) dplyr::filter(bakta, type == "cds",
      grepl(MOBILITY_PRODUCT_RE, product, ignore.case = TRUE)) else bakta
  phage <- dplyr::filter(features, feature_class == "Prophage")
  atlas <- atlas %||% build_contig_atlas(sample, features, bakta)

  gap <- function(s1, e1, s2, e2) ifelse(e1 < s2, s2 - e1, ifelse(e2 < s1, s1 - e2, 0))

  rows <- lapply(seq_len(nrow(amr)), function(i) {
    a <- amr[i, ]
    m <- dplyr::filter(mge, contig == a$contig)
    dmge <- if (nrow(m)) gap(a$start, a$end, m$start, m$end) else numeric(0)
    j <- if (length(dmge)) which.min(dmge) else NA_integer_
    b <- dplyr::filter(mobil, contig == a$contig)
    dmob <- if (nrow(b)) gap(a$start, a$end, b$start, b$stop) else numeric(0)
    ph <- dplyr::filter(phage, contig == a$contig, start <= a$start, end >= a$end)
    rc <- atlas$replicon_class[match(a$contig, atlas$contig)]
    inside <- if (nrow(ph)) ph$feature_id[1] else NA_character_
    near_mob <- if (length(dmob) && min(dmob) <= window)
      b$product[which.min(dmob)] else NA_character_
    ctx <- character()
    if (!is.na(inside)) ctx <- c(ctx, "inside a predicted prophage")
    if (length(dmge) && min(dmge) <= window) ctx <- c(ctx, sprintf("mobileOG-db hit within %s bp", format(window, big.mark = ",")))
    if (!is.na(near_mob)) ctx <- c(ctx, "mobility-associated gene nearby")
    if (!is.na(rc) && rc == "plasmid-like") ctx <- c(ctx, "on a plasmid-like contig")
    tibble(sample = sample, gene = a$name, aro = a$feature_id, contig = a$contig,
      start = a$start, end = a$end, drug_class = a$detail,
      nearest_mge = if (!is.na(j)) m$name[j] else NA_character_,
      distance_to_mge_bp = if (!is.na(j)) dmge[j] else NA_real_,
      inside_prophage = inside,
      mobility_gene_within_window = near_mob,
      replicon_class = rc,
      mobilisation_context = if (length(ctx)) paste(ctx, collapse = "; ") else "no mobility signal detected")
  })
  dplyr::bind_rows(rows)
}

# ---- I3: prophage cargo -----------------------------------------------------

# What each predicted prophage carries, and whether cargo is denser inside
# prophages than in the rest of the genome.
prophage_cargo <- function(sample = gc_cfg$sample, features = NULL, bakta = NULL,
                           atlas = NULL) {
  features <- features %||% build_feature_table(sample, bakta)
  bakta <- bakta %||% parse_bakta_features(sample = sample)
  atlas <- atlas %||% build_contig_atlas(sample, features, bakta)
  phage <- dplyr::filter(features, feature_class == "Prophage")
  cargo_classes <- c("AMR gene", "Virulence factor", "Mobile element",
                     "CRISPR-Cas gene", "Secretion system gene", "BGC region")
  proto <- tibble(prophage_id = character(), contig = character(), start = numeric(),
    end = numeric(), length = numeric(), taxonomy = character(), n_cds = numeric())
  if (!nrow(phage)) return(list(per_prophage = proto, cargo = PROTO_FEATURES[0, ],
                                enrichment = tibble()))

  cargo <- dplyr::inner_join(
    dplyr::filter(features, feature_class %in% cargo_classes),
    dplyr::transmute(phage, contig, p_start = start, p_end = end, prophage_id = feature_id),
    by = "contig", relationship = "many-to-many")
  cargo <- dplyr::filter(cargo, start >= p_start, end <= p_end)

  per <- phage %>% dplyr::transmute(prophage_id = feature_id, contig, start, end,
    length = end - start + 1, taxonomy = detail)
  per$n_cds <- vapply(seq_len(nrow(per)), function(i) sum(
    bakta$type == "cds" & bakta$contig == per$contig[i] &
    bakta$start >= per$start[i] & bakta$stop <= per$end[i]), numeric(1))
  for (fc in cargo_classes) {
    per[[fc]] <- vapply(per$prophage_id, function(id)
      sum(cargo$prophage_id == id & cargo$feature_class == fc), numeric(1))
  }

  # Density inside prophages versus the rest of the genome, per 100 kb.
  total_bp <- sum(atlas$length, na.rm = TRUE)
  phage_bp <- sum(per$length, na.rm = TRUE)
  enr <- dplyr::bind_rows(lapply(cargo_classes, function(fc) {
    n_in <- sum(cargo$feature_class == fc)
    n_all <- sum(features$feature_class == fc)
    tibble(feature_class = fc, inside_prophages = n_in, elsewhere = n_all - n_in,
      per_100kb_inside = if (phage_bp > 0) 1e5 * n_in / phage_bp else NA_real_,
      per_100kb_elsewhere = if (total_bp > phage_bp)
        1e5 * (n_all - n_in) / (total_bp - phage_bp) else NA_real_)
  }))
  enr$fold_enrichment <- enr$per_100kb_inside / enr$per_100kb_elsewhere
  list(per_prophage = per, cargo = cargo, enrichment = enr,
       prophage_bp = phage_bp, genome_bp = total_bp)
}

# ---- I4: defence repertoire versus mobilome --------------------------------

# GAnGA detects CRISPR-Cas only (CasFinder models), so this is deliberately
# described as a CRISPR-Cas panel rather than a full defence-system survey.
defence_vs_mobilome <- function(sample = gc_cfg$sample, features = NULL, bakta = NULL) {
  features <- features %||% build_feature_table(sample, bakta)
  bakta <- bakta %||% parse_bakta_features(sample = sample)
  cas <- dplyr::filter(features, feature_class == "CRISPR-Cas gene")
  # Bakta writes three CRISPR feature types; only "crispr" is an array, the others
  # are the individual repeats and spacers inside it.
  arrays  <- if (nrow(bakta)) dplyr::filter(bakta, type == "crispr") else bakta
  spacers <- if (nrow(bakta)) dplyr::filter(bakta, type == "crispr-spacer") else bakta
  phage <- dplyr::filter(features, feature_class == "Prophage")
  mge <- dplyr::filter(features, feature_class == "Mobile element")
  systems <- macsy_systems(parse_macsyfinder("macsyfinder_crispr_best_solution_tsv",
                                             sample = sample))
  # Are the Cas genes in one locus or several? Clustering is the defence-island signal.
  n_loci <- 0
  if (nrow(cas)) {
    cl <- cas %>% dplyr::arrange(contig, start) %>%
      dplyr::mutate(gap = start - dplyr::lag(end, default = -Inf),
                    new = is.na(gap) | gap > 20000 | contig != dplyr::lag(contig, default = ""),
                    locus = cumsum(new))
    n_loci <- dplyr::n_distinct(cl$locus)
  }
  tibble(sample = sample,
    crispr_systems = nrow(systems),
    crispr_subtypes = paste(sort(unique(systems$model)), collapse = ", "),
    cas_genes = nrow(cas), cas_loci = n_loci,
    crispr_arrays = nrow(arrays), crispr_spacers = nrow(spacers),
    prophages = nrow(phage),
    prophage_bp = sum(phage$end - phage$start + 1, na.rm = TRUE),
    mge_hits = nrow(mge),
    mge_categories = dplyr::n_distinct(mge$detail))
}

# ---- CRISPR-Cas locus architecture -------------------------------------------
#
# One row per CRISPR-Cas locus: the Cas genes of each MacSyFinder system, placed by
# their Bakta locus tags, plus every Bakta CRISPR array within the co-localisation
# window of those genes. Arrays with no Cas gene nearby are reported as orphan
# arrays, which are common and often degenerate or act in trans.

CAS_MODULES <- c("Adaptation", "crRNA processing", "Interference", "Ancillary or unclassified",
                 "CRISPR array")

cas_family <- function(x) {
  f <- sub("_.*$", "", x)
  sub("gr[0-9]+$", "", f)
}
cas_module <- function(fam) {
  f <- tolower(fam)
  dplyr::case_when(
    grepl("^cas(1|2|4)$", f) ~ "Adaptation",
    grepl("^cas6", f) ~ "crRNA processing",
    grepl("^(cas3|cas5|cas7|cas8|cas9|cas10|cas11|cas12|cas13|cse|csm|cmr|csy|csn|csf|cst|csh|csa|csc|csb|csx|csd|cas14|cas7-11)", f) ~ "Interference",
    TRUE ~ "Ancillary or unclassified")
}
pretty_cas_model <- function(m) {
  m <- sub("^CAS_", "", m)
  m <- sub("^Class([12])-Subtype-", "Class \\1, subtype ", m)
  m <- sub("^Class([12])-Type-", "Class \\1, type ", m)
  gsub("_", " ", m)
}

crispr_loci <- function(sample = gc_cfg$sample, features = NULL, bakta = NULL,
                        window_bp = OPT$coloc_window_bp %||% 10000, pad_bp = 500) {
  bakta <- bakta %||% parse_bakta_features(sample = sample)
  features <- features %||% build_feature_table(sample, bakta)
  empty <- tibble(sample = character(), locus = character(), locus_title = character(),
    contig = character(), element = character(), name = character(), module = character(),
    start = numeric(), end = numeric(), strand = character(), n_spacers = numeric(),
    detail = character(), x0 = numeric(), x1 = numeric())
  cas <- dplyr::filter(features, feature_class == "CRISPR-Cas gene")
  arrays <- if (nrow(bakta)) dplyr::filter(bakta, type == "crispr") else bakta
  spacers <- if (nrow(bakta)) dplyr::filter(bakta, type == "crispr-spacer") else bakta
  repeats <- if (nrow(bakta)) dplyr::filter(bakta, type == "crispr-repeat") else bakta
  if (!nrow(cas) && !nrow(arrays)) return(empty)
  # Cas loci: genes of one system on one contig, split where they are > 20 kb apart.
  loci <- if (nrow(cas)) cas %>% dplyr::arrange(feature_id, contig, start) %>%
    dplyr::group_by(feature_id, contig) %>%
    dplyr::mutate(gap = start - dplyr::lag(end, default = -Inf), part = cumsum(gap > 20000)) %>%
    dplyr::group_by(feature_id, detail, contig, part) %>%
    dplyr::summarise(start = min(start), end = max(end), .groups = "drop") %>%
    dplyr::arrange(contig, start) else
    tibble(feature_id = character(), detail = character(), contig = character(),
           part = integer(), start = numeric(), end = numeric())
  loci$locus <- if (nrow(loci)) sprintf("L%d", seq_len(nrow(loci))) else character()
  if (nrow(arrays)) {
    arrays <- dplyr::mutate(arrays, end = stop,
      n_spacers = vapply(seq_len(dplyr::n()), function(i) sum(spacers$contig == contig[i] &
        spacers$start >= start[i] & spacers$stop <= stop[i]), numeric(1)),
      n_repeats = vapply(seq_len(dplyr::n()), function(i) sum(repeats$contig == contig[i] &
        repeats$start >= start[i] & repeats$stop <= stop[i]), numeric(1)))
    # Nearest Cas locus within the window, if any.
    arrays$locus <- vapply(seq_len(nrow(arrays)), function(i) {
      l <- loci[loci$contig == arrays$contig[i], ]
      if (!nrow(l)) return(NA_character_)
      dist <- pmax(0, pmax(l$start - arrays$end[i], arrays$start[i] - l$end))
      if (min(dist) > window_bp) NA_character_ else l$locus[which.min(dist)]
    }, character(1))
    orphan <- is.na(arrays$locus)
    if (any(orphan)) arrays$locus[orphan] <- sprintf("A%d", seq_len(sum(orphan)))
  }
  genes <- if (nrow(cas)) {
    g <- cas
    g$locus <- vapply(seq_len(nrow(g)), function(i) {
      l <- loci[loci$feature_id == g$feature_id[i] & loci$contig == g$contig[i] &
                loci$start <= g$start[i] & loci$end >= g$end[i], ]
      if (nrow(l)) l$locus[1] else NA_character_ }, character(1))
    fam <- cas_family(g$name)
    tibble(sample = sample, locus = g$locus, contig = g$contig, element = "Cas gene",
      name = fam, module = cas_module(fam), start = g$start, end = g$end,
      strand = g$strand, n_spacers = NA_real_, detail = g$detail)
  } else NULL
  arr <- if (nrow(arrays)) tibble(sample = sample, locus = arrays$locus,
    contig = arrays$contig, element = "CRISPR array",
    name = sprintf("array, %d spacers", as.integer(arrays$n_spacers)),
    module = "CRISPR array", start = arrays$start, end = arrays$end, strand = NA_character_,
    n_spacers = arrays$n_spacers, detail = arrays$product) else NULL
  el <- dplyr::bind_rows(genes, arr)
  if (!nrow(el)) return(empty)
  # Titles and window coordinates per locus.
  meta <- el %>% dplyr::group_by(locus) %>% dplyr::summarise(contig = contig[1],
      lstart = min(start), lend = max(end),
      model = paste(unique(stats::na.omit(detail[element == "Cas gene"])), collapse = ", "),
      n_arrays = sum(element == "CRISPR array"),
      n_sp = sum(n_spacers, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(kind = ifelse(grepl("^L", locus), "cas", "orphan"),
      ord = as.integer(sub("^[LA]", "", locus)) + ifelse(kind == "orphan", 1e4, 0)) %>%
    dplyr::arrange(ord)
  meta$idx <- seq_len(nrow(meta))
  meta$locus_title <- ifelse(meta$kind == "cas",
    sprintf("Locus %d: %s; %s:%s-%s; %d array%s, %d spacers", meta$idx,
      pretty_cas_model(meta$model), meta$contig, format(meta$lstart, big.mark = ","),
      format(meta$lend, big.mark = ","), meta$n_arrays, ifelse(meta$n_arrays == 1, "", "s"),
      as.integer(meta$n_sp)),
    sprintf("Locus %d: orphan CRISPR array (no Cas gene within %s kb); %s:%s-%s; %d spacers",
      meta$idx, format(window_bp / 1000), meta$contig, format(meta$lstart, big.mark = ","),
      format(meta$lend, big.mark = ","), as.integer(meta$n_sp)))
  el <- dplyr::left_join(el, dplyr::select(meta, locus, lstart, locus_title, idx), by = "locus")
  el$x0 <- (el$start - el$lstart + pad_bp) / 1000
  el$x1 <- (el$end - el$lstart + pad_bp) / 1000
  el <- dplyr::arrange(el, idx, start)
  attr(el, "repeats") <- if (nrow(repeats) && nrow(arrays)) {
    r <- dplyr::inner_join(dplyr::select(repeats, contig, rstart = start, rstop = stop),
      dplyr::select(dplyr::filter(el, element == "CRISPR array"), contig, start, end, lstart, locus, locus_title, idx),
      by = "contig", relationship = "many-to-many")
    r <- dplyr::filter(r, rstart >= start, rstop <= end)
    dplyr::mutate(r, x = ((rstart + rstop) / 2 - lstart + pad_bp) / 1000, sample = sample)
  } else NULL
  el
}

# ---- I6: assembly-quality-aware annotation flag -----------------------------

# Long-read assemblies polished only with long reads retain indels that frameshift
# genes, which inflates the CDS count and depresses the coding density. Published
# benchmarks show near-perfect accuracy needs short-read polishing, so the report
# states the risk rather than letting the user read the CDS count as biology.
EXPECTED_CODING_DENSITY <- c(low = 85, high = 90)

annotation_quality <- function(sample = gc_cfg$sample, bakta = NULL) {
  bakta <- bakta %||% parse_bakta_features(sample = sample)
  ck <- parse_checkm("checkm_post_polish_tsv", "post-polish", sample, sample)
  summ <- bakta_feature_counts(parse_bakta_summary(sample = sample))
  cds <- dplyr::filter(bakta, type == "cds")
  gv <- function(f) { v <- summ$count[summ$feature == f]; if (length(v)) v[1] else NA_real_ }
  dens <- if (nrow(ck)) ck$coding_density[1] else NA_real_
  short_cds <- if (nrow(cds)) 100 * mean(cds$length < 300) else NA_real_
  hyp <- gv("hypotheticals"); ncds <- gv("CDSs")
  polisher <- switch(gc_cfg$mode, short = "Pilon (short reads)",
                     long = "Racon (long reads only)", hybrid = "Pilon (short reads)")
  flags <- character()
  if (!is.na(dens) && dens < EXPECTED_CODING_DENSITY[["low"]])
    flags <- c(flags, sprintf("coding density %.1f%% is below the %d-%d%% expected for a bacterial genome",
                              dens, EXPECTED_CODING_DENSITY[["low"]], EXPECTED_CODING_DENSITY[["high"]]))
  if (!is.na(short_cds) && short_cds > 30)
    flags <- c(flags, sprintf("%.1f%% of coding sequences are shorter than 300 bp", short_cds))
  if (!is.na(hyp) && !is.na(ncds) && ncds > 0 && 100 * hyp / ncds > 30)
    flags <- c(flags, sprintf("%.1f%% of coding sequences are hypothetical", 100 * hyp / ncds))
  if (gc_cfg$mode == "long")
    flags <- c(flags, "this assembly was polished with long reads only, which is the condition under which residual indel errors are expected")
  tibble(sample = sample, mode = gc_cfg$mode, polisher = polisher,
    coding_density_percent = dens,
    mean_gene_length_bp = if (nrow(ck)) ck$mean_gene_length[1] else NA_real_,
    cds_count = ncds, cds_from_checkm = if (nrow(ck)) ck$total_cds[1] else NA_real_,
    median_cds_length_bp = if (nrow(cds)) stats::median(cds$length) else NA_real_,
    short_cds_percent = short_cds,
    hypothetical_percent = if (!is.na(hyp) && !is.na(ncds) && ncds > 0) 100 * hyp / ncds else NA_real_,
    pseudogenes = gv("pseudogenes"),
    concern = length(flags) > 0,
    notes = if (length(flags)) paste(flags, collapse = "; ") else
      "no indel-error signature detected in the annotation statistics")
}

# ---- I7: taxonomy concordance ----------------------------------------------

ANI_SPECIES_LOW <- 95; ANI_SPECIES_HIGH <- 96; POCP_GENUS <- 50; ANI_FRACTION_MIN <- 60

taxonomy_concordance <- function(sample = gc_cfg$sample) {
  ani <- parse_fastani("fastani_post_polish_txt", "post-polish", sample)
  aai <- parse_ezaai(sample = sample)
  pocp <- parse_pocp(sample = sample)
  mlst <- parse_mlst(sample = sample)
  info <- gc_cfg$sample_info[[sample]] %||% list()
  declared <- trimws(paste(info$genus %||% "", info$species %||% ""))
  a <- if (nrow(ani)) ani$ani[1] else NA_real_
  af <- if (nrow(ani)) ani$aligned_fraction[1] else NA_real_
  pc <- if (nrow(pocp)) pocp$pocp[1] else NA_real_
  scheme <- if (nrow(mlst)) mlst$scheme[1] else NA_character_
  notes <- character()
  if (!is.na(a) && a >= ANI_SPECIES_LOW)
    notes <- c(notes, "ANI is consistent with the genome and the reference being the same species")
  if (!is.na(a) && a < ANI_SPECIES_LOW)
    notes <- c(notes, "ANI is below the species boundary, so either the isolate is a different species or the supplied reference is not the closest relative")
  if (!is.na(af) && af < ANI_FRACTION_MIN)
    notes <- c(notes, sprintf("only %.1f%% of fragments aligned, which weakens the ANI estimate", af))
  if (!is.na(pc) && pc < POCP_GENUS)
    notes <- c(notes, "POCP is below the 50% genus boundary")
  if (!is.na(scheme) && scheme != "-" && nzchar(declared)) {
    gen <- tolower(substr(declared, 1, 3))
    if (!grepl(gen, tolower(scheme), fixed = TRUE))
      notes <- c(notes, sprintf("the MLST scheme (%s) does not obviously match the declared organism (%s); check the sample sheet", scheme, declared))
  }
  if (is.na(scheme) || scheme == "-")
    notes <- c(notes, "no PubMLST scheme matched, which is expected for species without a scheme")
  tibble(sample = sample, declared_organism = if (nzchar(declared)) declared else NA_character_,
    reference = if (nrow(ani)) basename(ani$reference[1]) else NA_character_,
    ani_percent = a, ani_aligned_fraction = af,
    aai_percent = if (nrow(aai)) aai$aai[1] else NA_real_, pocp_percent = pc,
    mlst_scheme = scheme, sequence_type = if (nrow(mlst)) mlst$st[1] else NA_character_,
    concordant = !any(grepl("different species|does not obviously match", notes)),
    notes = paste(notes, collapse = "; "))
}

# ---- GC content and skew, for the genome track ------------------------------

# Cumulative GC skew marks the replication origin and terminus on a closed replicon.
gc_windows <- function(seq, window = NULL) {
  window <- window %||% OPT$gc_window_bp
  n <- nchar(seq)
  if (n < 2 * window) return(tibble(position = numeric(), gc_percent = numeric(),
                                    gc_skew = numeric(), cumulative_skew = numeric()))
  starts <- seq(1, n - window + 1, by = window)
  chunks <- substring(seq, starts, pmin(starts + window - 1, n))
  g <- vapply(chunks, function(s) lengths(regmatches(s, gregexpr("G", s, ignore.case = TRUE))), numeric(1))
  c_ <- vapply(chunks, function(s) lengths(regmatches(s, gregexpr("C", s, ignore.case = TRUE))), numeric(1))
  skew <- ifelse(g + c_ > 0, (g - c_) / (g + c_), 0)
  tibble(position = starts + window / 2,
         gc_percent = 100 * (g + c_) / nchar(chunks),
         gc_skew = skew, cumulative_skew = cumsum(skew))
}

# ---- I5: cohort convergence -------------------------------------------------

# One row per genome combining resistance, virulence and mobility, so that
# isolates combining both on mobile-looking contigs stand out.
cohort_profile <- function(samples = gc_cfg$samples) {
  rows <- lapply(samples, function(s) {
    out <- try({
      bak <- parse_bakta_features(sample = s)
      feat <- build_feature_table(s, bak)
      atlas <- build_contig_atlas(s, feat, bak)
      ctx <- amr_mge_context(s, feat, atlas, bak)
      ck <- parse_checkm("checkm_post_polish_tsv", "post-polish", s, s)
      q <- parse_quast("quast_post_polish_transposed_tsv", "post-polish", s)
      if (!nrow(q)) q <- parse_quast("quast_post_polish_tsv", "post-polish", s)
      ml <- parse_mlst(sample = s)
      ani <- parse_fastani("fastani_post_polish_txt", "post-polish", s)
      tibble(sample = s,
        sequence_type = if (nrow(ml)) paste0(ml$scheme[1], " ST", ml$st[1]) else NA_character_,
        genome_size_bp = quast_value(q, "Total length"),
        contigs = quast_value(q, "# contigs"), n50_bp = quast_value(q, "N50"),
        gc_percent = quast_value(q, "GC (%)"),
        completeness_percent = if (nrow(ck)) ck$completeness[1] else NA_real_,
        contamination_percent = if (nrow(ck)) ck$contamination[1] else NA_real_,
        ani_percent = if (nrow(ani)) ani$ani[1] else NA_real_,
        amr_genes = sum(feat$feature_class == "AMR gene"),
        virulence_factors = sum(feat$feature_class == "Virulence factor"),
        mge_hits = sum(feat$feature_class == "Mobile element"),
        prophages = sum(feat$feature_class == "Prophage"),
        bgc_regions = sum(feat$feature_class == "BGC region"),
        plasmid_like_contigs = sum(atlas$replicon_class == "plasmid-like"),
        amr_in_mobile_context = sum(ctx$mobilisation_context != "no mobility signal detected"),
        amr_on_plasmid_like = sum(ctx$replicon_class == "plasmid-like", na.rm = TRUE))
    }, silent = TRUE)
    if (inherits(out, "try-error")) NULL else out
  })
  dplyr::bind_rows(rows)
}

# Gene-level presence tables for the cohort heatmaps.
cohort_gene_matrix <- function(samples = gc_cfg$samples, what = c("amr", "virulence")) {
  what <- match.arg(what)
  rows <- lapply(samples, function(s) {
    out <- try({
      if (what == "amr") {
        d <- parse_rgi(sample = s)
        if (!nrow(d)) NULL else tibble(sample = s, gene = unique(d$best_hit_aro), value = 1)
      } else {
        d <- parse_panvita_matrix(sample = s)
        if (!nrow(d)) NULL else tibble(sample = s, gene = d$gene, value = d$identity)
      }
    }, silent = TRUE)
    if (inherits(out, "try-error")) NULL else out
  })
  dplyr::bind_rows(rows)
}

# CRISPR-Cas loci of every genome, for the cohort panel.
cohort_crispr_loci <- function(samples = gc_cfg$samples) {
  reps <- list()
  rows <- lapply(samples, function(s) {
    out <- try({
      bak <- parse_bakta_features(sample = s)
      feat <- build_feature_table(s, bak)
      el <- crispr_loci(s, feat, bak)
      if (!is.null(attr(el, "repeats"))) reps[[s]] <<- attr(el, "repeats")
      el
    }, silent = TRUE)
    if (inherits(out, "try-error")) NULL else out
  })
  el <- dplyr::bind_rows(rows)
  attr(el, "repeats") <- dplyr::bind_rows(reps)
  el
}

# Hierarchical clustering of a long (sample, gene, value) table. Absent genes and
# values below `min_value` count as 0. Returns the matrix, both clusterings and the
# rows kept for display.
cluster_gene_matrix <- function(d, min_value = NULL, binary = FALSE, max_rows = 120,
                                method = "average", samples = NULL) {
  if (!nrow(d)) return(NULL)
  if (!is.null(min_value)) d <- dplyr::filter(d, value >= min_value)
  if (!nrow(d)) return(NULL)
  d <- dplyr::summarise(dplyr::group_by(d, sample, gene), value = max(value), .groups = "drop")
  m <- tidyr::pivot_wider(d, names_from = sample, values_from = value, values_fill = 0)
  mat <- as.matrix(m[, -1, drop = FALSE]); rownames(mat) <- m$gene
  # Genomes with no hit at all are kept as empty columns, so every genome is shown.
  miss <- setdiff(samples %||% character(), colnames(mat))
  if (length(miss)) mat <- cbind(mat, matrix(0, nrow(mat), length(miss),
                                             dimnames = list(rownames(mat), miss)))
  if (binary) mat[mat > 0] <- 1
  dist_fun <- function(x) {
    dd <- if (binary) stats::dist(x, method = "binary") else stats::dist(x)
    dd[!is.finite(dd)] <- if (binary) 1 else max(dd[is.finite(dd)], 0)
    dd
  }
  n_all <- nrow(mat)
  # Genomes are clustered on every gene that passed the filter.
  hc_s <- if (ncol(mat) > 1) stats::hclust(dist_fun(t(mat)), method = method) else NULL
  # Too many genes to label legibly: keep the most variable ones for display.
  shown <- mat
  if (nrow(mat) > max_rows) {
    # Rows are taken in turn from each genome (its most widely shared genes first),
    # so no genome loses its whole repertoire from the drawing.
    pres <- rowSums(mat > 0)
    queues <- lapply(colnames(mat), function(sm) {
      g <- rownames(mat)[mat[, sm] > 0]
      g[order(-pres[g], -mat[g, sm])] })
    keep <- character()
    while (length(keep) < max_rows && any(lengths(queues))) {
      for (i in seq_along(queues)) {
        queues[[i]] <- setdiff(queues[[i]], keep)
        if (length(queues[[i]]) && length(keep) < max_rows) {
          keep <- c(keep, queues[[i]][1]); queues[[i]] <- queues[[i]][-1] }
      }
    }
    shown <- mat[rownames(mat) %in% keep, , drop = FALSE]
  }
  hc_g <- if (nrow(shown) > 1) stats::hclust(dist_fun(shown), method = method) else NULL
  list(mat = shown, n_all = n_all, n_shown = nrow(shown), hc_samples = hc_s, hc_genes = hc_g,
       binary = binary, min_value = min_value)
}

# ---- overview summary --------------------------------------------------------

# Everything the identity card needs, from one pass over the parsers.
genome_summary <- function(sample = gc_cfg$sample, features = NULL, atlas = NULL,
                           bakta = NULL) {
  bakta <- bakta %||% parse_bakta_features(sample = sample)
  features <- features %||% build_feature_table(sample, bakta)
  atlas <- atlas %||% build_contig_atlas(sample, features, bakta)
  q <- parse_quast("quast_post_polish_transposed_tsv", "post-polish", sample)
  if (!nrow(q)) q <- parse_quast("quast_post_polish_tsv", "post-polish", sample)
  ck <- parse_checkm("checkm_post_polish_tsv", "post-polish", sample, sample)
  ani <- parse_fastani("fastani_post_polish_txt", "post-polish", sample)
  ml <- parse_mlst(sample = sample)
  bk <- bakta_feature_counts(parse_bakta_summary(sample = sample))
  g <- function(f) { v <- bk$count[bk$feature == f]; if (length(v)) v[1] else NA_real_ }
  rgi_all <- parse_rgi(include_loose = TRUE, sample = sample)
  nfc <- function(fc) sum(features$feature_class == fc)
  cr <- macsy_systems(parse_macsyfinder("macsyfinder_crispr_best_solution_tsv", sample = sample))
  sec <- macsy_systems(parse_macsyfinder("macsyfinder_secretion_best_solution_tsv", sample = sample))
  tibble(sample = sample, mode = gc_cfg$mode,
    genome_size_bp = quast_value(q, "Total length") %|na|% sum(atlas$length, na.rm = TRUE),
    n_contigs = quast_value(q, "# contigs") %|na|% nrow(atlas),
    n_circular = if (all(is.na(atlas$circular))) NA_real_ else sum(atlas$circular, na.rm = TRUE),
    n_plasmid_like = sum(atlas$replicon_class == "plasmid-like"),
    n50_bp = quast_value(q, "N50"), gc_percent = quast_value(q, "GC (%)"),
    mean_coverage = if (all(is.na(atlas$coverage))) NA_real_ else
      stats::weighted.mean(atlas$coverage, atlas$length, na.rm = TRUE),
    completeness_percent = if (nrow(ck)) ck$completeness[1] else NA_real_,
    contamination_percent = if (nrow(ck)) ck$contamination[1] else NA_real_,
    strain_heterogeneity = if (nrow(ck)) ck$strain_heterogeneity[1] else NA_real_,
    checkm_tool = if (nrow(ck)) ck$tool[1] else NA_character_,
    ani_percent = if (nrow(ani)) ani$ani[1] else NA_real_,
    ani_aligned_fraction = if (nrow(ani)) ani$aligned_fraction[1] else NA_real_,
    sequence_type = if (nrow(ml) && !is.na(ml$st[1]) && ml$st[1] != "-")
      paste0(ml$scheme[1], " ST", ml$st[1]) else NA_character_,
    n_cds = g("CDSs"), n_trna = g("tRNAs"), n_rrna = g("rRNAs"),
    n_amr_perfect = sum(rgi_all$cut_off == "Perfect", na.rm = TRUE),
    n_amr_strict = sum(rgi_all$cut_off == "Strict", na.rm = TRUE),
    n_amr_loose = sum(rgi_all$cut_off == "Loose", na.rm = TRUE),
    n_virulence = nfc("Virulence factor"), n_prophage = nfc("Prophage"),
    n_mge = nfc("Mobile element"), n_crispr_systems = nrow(cr),
    n_secretion_systems = nrow(sec), n_bgc = nfc("BGC region"))
}

`%|na|%` <- function(a, b) if (length(a) && !is.na(a)) a else b

# ---- NCBI RefSeq readiness, reported in the MIGS framework -----------------
#
# The verdict follows the MIGS specification for isolate genomes (Field et al.,
# 2008) and checks the assembly against the sequence requirements of a GenBank
# genome submission and the published RefSeq exclusion criteria for prokaryotes.
# MIMAG (Bowers et al., 2017) is deliberately not used: it was written for
# metagenome-assembled genomes, not for isolates.

REFSEQ <- list(min_contig_bp = 200, min_n50_bp = 5000, max_contigs = 2000, max_l50 = 500,
               min_completeness = 90, max_contamination = 5, min_ani = 96, ani_grey = 95,
               min_ani_af = 80, min_size_bp = 3e5, max_size_bp = 1.5e7,
               min_genes_per_kb = 0.5, max_genes_per_kb = 1.5)

# Contig lengths, terminal Ns and gap runs of the polished genome.
fasta_qc <- function(sample = gc_cfg$sample, key = "polished_fasta") {
  seqs <- read_fasta_seqs(key, sample)
  if (!length(seqs)) return(tibble(contig = character(), length = numeric(),
    leading_n = numeric(), trailing_n = numeric(), n_bases = numeric(), gap_runs = numeric()))
  s <- unlist(seqs, use.names = FALSE)
  tibble(contig = names(seqs), length = nchar(s),
    leading_n = nchar(s) - nchar(sub("^[Nn]+", "", s, perl = TRUE)),
    trailing_n = nchar(s) - nchar(sub("[Nn]+$", "", s, perl = TRUE)),
    n_bases = nchar(s) - nchar(gsub("[Nn]", "", s, perl = TRUE)),
    gap_runs = lengths(regmatches(s, gregexpr("[Nn]{10,}", s, perl = TRUE))))
}

# One row per criterion: what is required, what was observed, and whether it is met.
# `met` is NA when the value needed to judge it is not available.
refseq_verdict <- function(s, fq = NULL, q = NULL, sample = gc_cfg$sample) {
  fq <- fq %||% fasta_qc(sample)
  if (is.null(q)) {
    q <- parse_quast("quast_post_polish_transposed_tsv", "post-polish", sample)
    if (!nrow(q)) q <- parse_quast("quast_post_polish_tsv", "post-polish", sample)
  }
  n_contigs <- if (nrow(fq)) nrow(fq) else s$n_contigs
  n50 <- s$n50_bp; l50 <- quast_value(q, "L50")
  shortest <- if (nrow(fq)) min(fq$length) else NA_real_
  n_short <- if (nrow(fq)) sum(fq$length < REFSEQ$min_contig_bp) else NA_real_
  n_term <- if (nrow(fq)) sum(fq$leading_n > 0 | fq$trailing_n > 0) else NA_real_
  size <- s$genome_size_bp
  genes <- sum(c(s$n_cds, s$n_trna, s$n_rrna), na.rm = TRUE)
  gpk <- if (is.na(s$n_cds) || is.na(size) || size <= 0) NA_real_ else genes / (size / 1000)
  ani <- s$ani_percent; af <- s$ani_aligned_fraction
  ani_met <- if (is.na(ani)) NA else ani >= REFSEQ$min_ani && (is.na(af) || af >= REFSEQ$min_ani_af)
  okv <- function(x) if (length(x) && !is.na(x)) x else NA
  crit <- tibble(
    group = c("Sequence", "Sequence", "Contiguity", "Contiguity", "Completeness",
              "Contamination", "Taxonomy", "Genome size", "Annotation"),
    criterion = c(
      "Contig length",
      "Terminal Ns",
      "Contiguity (contig N50)",
      "Fragmentation (contig number and L50)",
      "Completeness (CheckM)",
      "Contamination (CheckM)",
      "Average nucleotide identity to the reference",
      "Genome size",
      "Gene density"),
    requirement = c(
      sprintf("every contig at least %d bp", REFSEQ$min_contig_bp),
      "no contig begins or ends with N",
      sprintf("contig N50 at least %s bp", fmt_int(REFSEQ$min_n50_bp)),
      sprintf("at most %s contigs and contig L50 at most %d", fmt_int(REFSEQ$max_contigs), REFSEQ$max_l50),
      sprintf("at least %d%%", REFSEQ$min_completeness),
      sprintf("at most %d%%", REFSEQ$max_contamination),
      sprintf("ANI at least %d%% with at least %d%% of the genome aligned", REFSEQ$min_ani, REFSEQ$min_ani_af),
      "between 0.3 and 15 Mb",
      sprintf("%.1f to %.1f genes per kb", REFSEQ$min_genes_per_kb, REFSEQ$max_genes_per_kb)),
    observed = c(
      if (is.na(shortest)) "not available" else sprintf("shortest contig %s bp; %s contig%s below %d bp",
        fmt_int(shortest), fmt_int(n_short), if (isTRUE(n_short == 1)) "" else "s", REFSEQ$min_contig_bp),
      if (is.na(n_term)) "not available" else sprintf("%s contig%s with terminal Ns; %s internal gap%s of 10 or more Ns",
        fmt_int(n_term), if (isTRUE(n_term == 1)) "" else "s", fmt_int(sum(fq$gap_runs)),
        if (sum(fq$gap_runs) == 1) "" else "s"),
      if (is.na(n50)) "not available" else sprintf("%s bp", fmt_int(n50)),
      sprintf("%s contigs; L50 %s", fmt_int(n_contigs), fmt_int(l50)),
      fmt_pct(s$completeness_percent),
      fmt_pct(s$contamination_percent),
      if (is.na(ani)) "not available" else sprintf("%.2f%% over %s of fragments", ani, fmt_pct(af)),
      if (is.na(size)) "not available" else sprintf("%.2f Mb", size / 1e6),
      if (is.na(gpk)) "not available" else sprintf("%.2f genes per kb", gpk)),
    met = c(
      okv(n_short == 0), okv(n_term == 0),
      okv(n50 >= REFSEQ$min_n50_bp),
      okv(n_contigs <= REFSEQ$max_contigs && (is.na(l50) || l50 <= REFSEQ$max_l50)),
      okv(s$completeness_percent >= REFSEQ$min_completeness),
      okv(s$contamination_percent <= REFSEQ$max_contamination),
      okv(ani_met),
      okv(size >= REFSEQ$min_size_bp && size <= REFSEQ$max_size_bp),
      okv(gpk >= REFSEQ$min_genes_per_kb && gpk <= REFSEQ$max_genes_per_kb)),
    basis = c(
      "GenBank genome submission requirement",
      "GenBank genome submission requirement",
      "RefSeq exclusion criterion: fragmented assembly",
      "RefSeq exclusion criterion: fragmented assembly",
      "RefSeq CheckM completeness check (90% floor)",
      "Widely used isolate threshold; NCBI screens contamination separately",
      "NCBI taxonomy check against the type assembly",
      "RefSeq exclusion criterion: genome length (absolute bounds)",
      "RefSeq exclusion criterion: abnormal gene-to-sequence ratio"))
  # ANI between 95 and 96 per cent is inconclusive in the NCBI taxonomy check.
  ani_inconclusive <- !is.na(ani) && ani >= REFSEQ$ani_grey && ani < REFSEQ$min_ani
  crit$status <- ifelse(is.na(crit$met), "not assessable", ifelse(crit$met, "met", "not met"))
  if (ani_inconclusive) crit$status[crit$group == "Taxonomy"] <- "inconclusive"
  failed <- crit$criterion[crit$status %in% c("not met")]
  overall <- if (length(failed)) "does not meet the RefSeq criteria" else
    if (any(crit$status %in% c("not assessable", "inconclusive"))) "meets every criterion that could be assessed" else
    "meets the RefSeq criteria"
  list(criteria = crit, overall = overall, failed = failed,
       genes_per_kb = gpk, n_contigs = n_contigs)
}

# MIGS descriptors (Field et al., 2008) that the workflow itself can fill in. The
# environmental and collection fields of MIGS are BioSample attributes that only
# the submitter knows, and are listed as such.
migs_descriptors <- function(s, verdict = NULL, sw = SOFTWARE) {
  v <- function(t) { r <- sw[sw$tool == t, ]
    if (!nrow(r) || is.na(r$version[1]) || r$version[1] %in% c("", "not recorded")) t
    else sprintf("%s %s", t, r$version[1]) }
  asm <- switch(gc_cfg$mode,
    short = sprintf("%s; scaffolded with RagTag; polished with Pilon", v("Unicycler")),
    long = sprintf("%s; polished with Racon", v("Flye")),
    hybrid = sprintf("%s (long reads); polished with Pilon (short reads)", v("Flye")))
  seq <- switch(gc_cfg$mode,
    short = "Illumina paired-end reads",
    long = "Single-end long reads (Oxford Nanopore or PacBio)",
    hybrid = "Illumina paired-end reads and single-end long reads (Oxford Nanopore or PacBio)")
  circ <- if (is.na(s$n_circular)) 0 else s$n_circular
  status <- if (!is.na(s$n_contigs) && s$n_contigs > 0 && circ == s$n_contigs)
    "Complete (every contig circular)" else "Draft (whole-genome shotgun)"
  cov <- if (is.na(s$mean_coverage)) "coverage not recorded" else sprintf("%.0fx coverage", s$mean_coverage)
  tibble(
    `MIGS field` = c("investigation_type", "seq_meth", "assembly", "finishing_strategy",
                     "estim_size", "extrachrom_elements", "annot", "num_replicons",
                     "Submitter-supplied fields"),
    Value = c("bacteria_archaea", seq, asm,
      sprintf("%s; %s; %s contigs", status, cov, fmt_int(s$n_contigs)),
      if (is.na(s$genome_size_bp)) "not available" else sprintf("%s bp", fmt_int(s$genome_size_bp)),
      sprintf("%s plasmid-like contig%s (heuristic)", fmt_int(s$n_plasmid_like),
              if (isTRUE(s$n_plasmid_like == 1)) "" else "s"),
      v("Bakta"),
      sprintf("%s circular contig%s", fmt_int(circ), if (circ == 1) "" else "s"),
      "project_name, lat_lon, geo_loc_name, collection_date, env_broad_scale, env_local_scale, env_medium, isol_growth_condt, host and isolation source: these MIGS fields describe the sample and must be entered in the BioSample record"))
}

# Cards for the overview page.
value_card <- function(label, value, unit = NULL) {
  v <- if (is.null(value) || length(value) == 0 || is.na(value)) "not available" else value
  htmltools::HTML(sprintf(
    '<div class="card-stat"><span class="value">%s%s</span><span class="label">%s</span></div>',
    v, if (!is.null(unit) && v != "not available") paste0(" ", unit) else "", label))
}
cards <- function(...) htmltools::HTML(paste0('<div class="cards">',
  paste(unlist(list(...)), collapse = ""), "</div>"))
