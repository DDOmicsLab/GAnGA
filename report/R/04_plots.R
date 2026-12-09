
# 04_plots.R -- one function per figure. Each returns a single ggplot object, so the
# exported publication figure and the interactive version always show the same data.

# ---- stage and assembly figures --------------------------------------------

fig_per_base_quality <- function(d) {
  ggplot(d, aes(position, median_quality, colour = stage, group = stage)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 28, ymax = Inf, fill = "#009E73", alpha = 0.08) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 20, ymax = 28, fill = "#E69F00", alpha = 0.08) +
    geom_line(linewidth = 0.5) +
    scale_colour_manual(values = READ_COLOURS, name = NULL) +
    facet_wrap(~ read, ncol = 1) +
    labs(x = "Position in read (bp)", y = "Median Phred quality score")
}

fig_read_profiles <- function(d) {
  ggplot(d, aes(x, y, colour = stage, group = interaction(stage, read))) +
    geom_line(aes(linetype = read), linewidth = 0.45) +
    scale_colour_manual(values = READ_COLOURS, name = NULL) +
    scale_linetype_manual(values = c(R1 = "solid", R2 = "22"), name = NULL) +
    facet_wrap(~ panel, scales = "free", ncol = 1) +
    labs(x = NULL, y = NULL)
}

fig_read_retention <- function(d) {
  ggplot(d, aes(stage, value, fill = quantity)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    scale_fill_manual(values = c(reads = OKABE_ITO[5], bases = OKABE_ITO[1]), name = NULL) +
    scale_y_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale()),
                       expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "Count (reads or bases)")
}

fig_long_reads <- function(d, n50_log10) {
  ggplot(d, aes(value)) +
    geom_histogram(bins = 60, fill = OKABE_ITO[5], colour = NA) +
    geom_vline(data = data.frame(panel = "Read length (bp, log10 scale)", v = n50_log10),
               aes(xintercept = v), linetype = "dashed", colour = OKABE_ITO[6]) +
    facet_wrap(~ panel, scales = "free", ncol = 1) +
    labs(x = NULL, y = "Number of reads")
}

nx_curve <- function(lengths, stage) {
  if (!length(lengths)) return(tibble(x = numeric(), length = numeric(), stage = character()))
  l <- sort(as.numeric(lengths), decreasing = TRUE)
  tibble(x = cumsum(l) / sum(l) * 100, length = l, stage = stage)
}

fig_nx <- function(d) {
  ggplot(d, aes(x, length, colour = stage)) +
    geom_step(linewidth = 0.6, direction = "vh") +
    scale_colour_manual(values = STAGE_COLOURS, name = NULL) +
    scale_y_log10(labels = lab_bp) +
    labs(x = "Percentage of assembly covered (%)", y = "Contig length (bp, log10 scale)")
}

QUAST_LABELS <- c("Total length" = "Total length (bp)", "# contigs" = "Contigs",
  "N50" = "N50 (bp)", "L50" = "L50 (contigs)", "Largest contig" = "Largest contig (bp)",
  "GC (%)" = "GC content (%)", "Genome fraction (%)" = "Genome fraction (%)",
  "# misassemblies" = "Misassemblies", "# mismatches per 100 kbp" = "Mismatches per 100 kb",
  "# indels per 100 kbp" = "Indels per 100 kb")

fig_quast_metrics <- function(d) {
  lv <- intersect(names(QUAST_LABELS), unique(d$metric))
  d <- dplyr::filter(d, metric %in% lv)
  d$metric <- factor(QUAST_LABELS[d$metric], levels = QUAST_LABELS[lv])
  ggplot(d, aes(stage, value, fill = stage)) +
    geom_col(width = 0.65) +
    geom_text(aes(label = formatC(value, format = "fg", big.mark = ",", digits = 4)),
              vjust = -0.35, size = FIG$base_font_pt / 3.2) +
    scale_fill_manual(values = STAGE_COLOURS, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18)),
                       labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    facet_wrap(~ metric, scales = "free_y", ncol = 3) +
    labs(x = NULL, y = "Value (unit given in the panel title)")
}

fig_checkm_quality <- function(d) {
  ggplot(d, aes(completeness, contamination, colour = stage, shape = stage)) +
    annotate("rect", xmin = 90, xmax = 100, ymin = 0, ymax = 5, fill = OKABE_ITO[3], alpha = 0.15) +
    annotate("text", x = 89, y = 5.6, label = "RefSeq-ready region", hjust = 1,
             size = FIG$base_font_pt / 3.2, colour = "grey20") +
    geom_point(size = 2.4) +
    scale_colour_manual(values = STAGE_COLOURS, name = NULL) +
    scale_shape_manual(values = c("post-assembly" = 16, "post-polish" = 17), name = NULL) +
    coord_cartesian(xlim = c(0, 100),
                    ylim = c(0, max(12, max(d$contamination, na.rm = TRUE) * 1.1))) +
    labs(x = "Completeness (%)", y = "Contamination (%)")
}

# ---- I1: contig atlas -------------------------------------------------------

# Length against depth, sized by cargo, coloured by the replicon triage.
# Read depth is only available when the assembler recorded it in the contig names
# (Flye) and the polisher kept them. When it is not, GC content takes the y axis.
fig_contig_landscape <- function(atlas) {
  atlas$cargo <- atlas[["AMR gene"]] + atlas[["Virulence factor"]]
  has_depth <- "coverage" %in% names(atlas) && any(is.finite(atlas$coverage))
  atlas$y <- if (has_depth) atlas$coverage else atlas$gc_percent
  ggplot(atlas, aes(length, y, colour = replicon_class, size = cargo,
                    text = paste0(contig, "\n", replicon_evidence))) +
    geom_point(alpha = 0.85) +
    scale_colour_manual(values = REPLICON_COLOURS, name = NULL) +
    scale_size_continuous(range = c(1.2, 5), name = "AMR + VF genes") +
    scale_x_log10(labels = lab_bp) +
    labs(x = "Contig length (bp, log10 scale)",
         y = if (has_depth) "Read depth (x)" else "GC content (%)")
}

# Cargo composition of every contig, which is where putative plasmids show up.
# A fragmented assembly can have hundreds of contigs; only the most loaded ones
# are drawn, and the page legend says how many were left out.
MAX_CARGO_CONTIGS <- 40

fig_contig_cargo <- function(atlas, classes = c("AMR gene", "Virulence factor",
                                                "Mobile element", "Prophage", "BGC region")) {
  d <- atlas %>% dplyr::select(contig, length, replicon_class, dplyr::all_of(classes)) %>%
    tidyr::pivot_longer(dplyr::all_of(classes), names_to = "feature_class", values_to = "n") %>%
    dplyr::filter(n > 0)
  keep <- d %>% dplyr::count(contig, wt = n, name = "total") %>%
    dplyr::arrange(dplyr::desc(total)) %>% utils::head(MAX_CARGO_CONTIGS)
  n_dropped <- dplyr::n_distinct(d$contig) - nrow(keep)
  d <- dplyr::filter(d, contig %in% keep$contig)
  attr(d, "n_dropped") <- n_dropped
  ggplot(d, aes(n, stats::reorder(contig, length), fill = feature_class)) +
    geom_col(width = 0.75) +
    scale_fill_manual(values = FEATURE_COLOURS, name = NULL) +
    labs(x = "Number of features", y = NULL)
}

# ---- I2: AMR-MGE co-localisation -------------------------------------------

fig_amr_context <- function(ctx) {
  d <- ctx %>% dplyr::mutate(
    d_kb = ifelse(is.na(distance_to_mge_bp), NA_real_, distance_to_mge_bp / 1000),
    context = dplyr::case_when(
      !is.na(inside_prophage) ~ "Inside a prophage",
      !is.na(replicon_class) & replicon_class == "plasmid-like" ~ "On a plasmid-like contig",
      !is.na(d_kb) & d_kb * 1000 <= OPT$coloc_window_bp ~ "Near a mobile element",
      TRUE ~ "No mobility signal"),
    gene = short_label(gene, 34))
  ggplot(d, aes(d_kb, stats::reorder(gene, -d_kb), colour = context,
                text = mobilisation_context)) +
    geom_vline(xintercept = OPT$coloc_window_bp / 1000, linetype = "dashed", colour = "grey40") +
    geom_point(size = 2) +
    scale_colour_manual(values = c("Inside a prophage" = FEATURE_COLOURS[["Prophage"]],
      "On a plasmid-like contig" = REPLICON_COLOURS[["plasmid-like"]],
      "Near a mobile element" = FEATURE_COLOURS[["Mobile element"]],
      "No mobility signal" = "grey60"), name = NULL) +
    scale_x_continuous(labels = function(x) format(x, big.mark = ",")) +
    labs(x = sprintf("Distance to the nearest mobileOG-db hit (kb); dashed line is the %s kb window",
                     format(OPT$coloc_window_bp / 1000)), y = NULL)
}

# ---- I3: prophage cargo -----------------------------------------------------

fig_prophage_cargo <- function(per, classes) {
  d <- per %>% dplyr::select(prophage_id, length, dplyr::all_of(classes)) %>%
    tidyr::pivot_longer(dplyr::all_of(classes), names_to = "feature_class", values_to = "n")
  ggplot(d, aes(n, stats::reorder(prophage_id, length), fill = feature_class)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = FEATURE_COLOURS, name = NULL) +
    scale_x_continuous(breaks = function(x) unique(floor(pretty(x)))) +
    labs(x = "Number of cargo genes", y = NULL)
}

fig_prophage_enrichment <- function(enr) {
  d <- tidyr::pivot_longer(enr, c(per_100kb_inside, per_100kb_elsewhere),
                           names_to = "where", values_to = "density")
  d$where <- ifelse(d$where == "per_100kb_inside", "Inside prophages", "Rest of the genome")
  ggplot(d, aes(density, feature_class, fill = where)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    scale_fill_manual(values = c("Inside prophages" = FEATURE_COLOURS[["Prophage"]],
                                 "Rest of the genome" = "grey70"), name = NULL) +
    labs(x = "Features per 100 kb", y = NULL)
}

# ---- I4: defence versus mobilome -------------------------------------------

fig_defence_mobilome <- function(d, systems = NULL) {
  long <- tibble(
    metric = c("CRISPR-Cas systems", "Cas genes", "CRISPR arrays", "CRISPR spacers",
               "Prophages", "mobileOG-db hits"),
    value = c(d$crispr_systems, d$cas_genes, d$crispr_arrays, d$crispr_spacers,
              d$prophages, d$mge_hits),
    group = c(rep("Defence (CRISPR-Cas only)", 4), rep("Mobilome", 2)),
    panel = "CRISPR-Cas components against the mobilome")
  if (!is.null(systems) && nrow(systems))
    long <- dplyr::bind_rows(tibble(metric = pretty_cas_model(systems$model),
      value = systems$n, group = "Defence (CRISPR-Cas only)",
      panel = "CRISPR-Cas systems by subtype"), long)
  long$panel <- factor(long$panel, levels = unique(long$panel))
  ggplot(long, aes(value, tidytext_reorder(metric, value, panel), fill = group)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = value), hjust = -0.25, size = FIG$base_font_pt / 3.2) +
    scale_fill_manual(values = c("Defence (CRISPR-Cas only)" = FEATURE_COLOURS[["CRISPR-Cas gene"]],
                                 "Mobilome" = FEATURE_COLOURS[["Mobile element"]]), name = NULL) +
    scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
    facet_wrap(~ panel, ncol = 1, scales = "free") +
    labs(x = "Count", y = NULL)
}

# Order bars within each facet (the reorder_within idiom without a dependency).
tidytext_reorder <- function(x, by, within) {
  stats::reorder(paste(x, within, sep = "___"), by)
}

# ---- CRISPR-Cas locus architecture ------------------------------------------

CAS_MODULE_COLOURS <- c("Adaptation" = "#D55E00", "crRNA processing" = "#E69F00",
                        "Interference" = "#0072B2", "Ancillary or unclassified" = "grey60",
                        "CRISPR array" = "#009E73")

# Gene arrows as polygons, so the interactive version keeps hover text.
gene_arrow_polys <- function(el, h = 0.32) {
  if (!nrow(el)) return(tibble())
  rows <- lapply(seq_len(nrow(el)), function(i) {
    s <- el$x0[i]; e <- el$x1[i]; y <- el$y[i]; len <- e - s
    head <- min(len * 0.35, 0.25)
    if (identical(el$strand[i], "-")) {
      x <- c(e, s + head, s + head, s, s + head, s + head, e)
    } else {
      x <- c(s, e - head, e - head, e, e - head, e - head, s)
    }
    yy <- y + c(-h / 2, -h / 2, -h, 0, h, h / 2, h / 2)
    tibble(id = paste(el$panel[i], el$row[i], i), x = x, y = yy, panel = el$panel[i],
           module = el$module[i], text = el$text[i])
  })
  dplyr::bind_rows(rows)
}

# `by = "locus"`: one lettered panel per locus (per-genome report).
# `by = "sample"`: one lettered panel per genome, one row per locus (cohort report).
fig_crispr_loci <- function(el, by = c("locus", "sample")) {
  by <- match.arg(by)
  if (!nrow(el)) return(NULL)
  rep_df <- attr(el, "repeats")
  if (by == "locus") {
    el$panel <- factor(el$locus_title, levels = unique(el$locus_title[order(el$idx)]))
    el$row <- 1
  } else {
    el$panel <- factor(el$sample, levels = unique(el$sample))
    el <- el %>% dplyr::group_by(panel) %>%
      dplyr::mutate(row = -2.4 * (as.integer(factor(idx, levels = sort(unique(idx)))) - 1)) %>%
      dplyr::ungroup()
  }
  el$y <- el$row
  el$text <- ifelse(el$element == "Cas gene",
    sprintf("%s (%s)\n%s:%s-%s, strand %s\n%s", el$name, el$module, el$contig,
            format(el$start, big.mark = ","), format(el$end, big.mark = ","), el$strand, el$detail),
    sprintf("CRISPR array, %d spacers\n%s:%s-%s\n%s", as.integer(el$n_spacers), el$contig,
            format(el$start, big.mark = ","), format(el$end, big.mark = ","), el$detail))
  genes <- dplyr::filter(el, element == "Cas gene")
  arr <- dplyr::filter(el, element == "CRISPR array")
  polys <- gene_arrow_polys(genes)
  # Alternate label heights so neighbouring short genes do not collide.
  genes <- genes %>% dplyr::group_by(panel, row) %>% dplyr::arrange(x0, .by_group = TRUE) %>%
    dplyr::mutate(ly = y + ifelse(dplyr::row_number() %% 2 == 1, 0.42, 0.62)) %>% dplyr::ungroup()
  g <- ggplot() +
    geom_segment(data = el %>% dplyr::group_by(panel, row, y) %>%
                   dplyr::summarise(x0 = 0, x1 = max(x1) + 0.5, .groups = "drop"),
                 aes(x = x0, xend = x1, y = y, yend = y), colour = "grey70", linewidth = 0.3)
  if (nrow(arr)) g <- g +
    geom_rect(data = arr, aes(xmin = x0, xmax = x1, ymin = y - 0.17, ymax = y + 0.17,
                              fill = module, text = text), colour = NA)
  if (!is.null(rep_df) && nrow(rep_df)) {
    rep_df <- dplyr::left_join(rep_df, dplyr::distinct(el, locus, sample, panel, y),
                               by = c("locus", "sample"))
    g <- g + geom_segment(data = rep_df, aes(x = x, xend = x, y = y - 0.17, yend = y + 0.17),
                          colour = "grey15", linewidth = 0.15)
  }
  if (nrow(polys)) g <- g +
    geom_polygon(data = polys, aes(x, y, group = id, fill = module, text = text),
                 colour = "grey20", linewidth = 0.15)
  if (nrow(genes)) g <- g +
    geom_text(data = genes, aes(x = (x0 + x1) / 2, y = ly, label = name),
              size = FIG$base_font_pt / 3.4, fontface = "italic")
  if (nrow(arr)) g <- g +
    geom_text(data = arr, aes(x = (x0 + x1) / 2, y = y - 0.42,
                              label = sprintf("%d spacers", as.integer(n_spacers))),
              size = FIG$base_font_pt / 3.4)
  if (by == "sample") {
    lab <- dplyr::distinct(el, panel, y, locus_title)
    lab$short <- sub("^(Locus [0-9]+): ([^;]+);.*$", "\\1: \\2", lab$locus_title)
    g <- g + geom_text(data = lab, aes(x = 0, y = y + 1.05, label = short), hjust = 0,
                       size = FIG$base_font_pt / 3.2, colour = "grey25", fontface = "bold")
  }
  g <- g + scale_fill_manual(values = CAS_MODULE_COLOURS, breaks = names(CAS_MODULE_COLOURS),
                             name = NULL, drop = TRUE)
  # Cohort: one band per genome, its height proportional to its number of loci.
  g <- if (by == "sample") g + facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
      theme(strip.text.y.right = element_text(angle = 0, hjust = 0))
    else g + facet_wrap(~ panel, ncol = 1, scales = "free")
  g +
    scale_y_continuous(expand = expansion(add = c(0.7, if (by == "sample") 1.35 else 0.8))) +
    labs(x = "Position within the locus (kb)", y = NULL) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          panel.grid.major.y = element_blank(), legend.position = "bottom")
}

# ---- I6: annotation quality -------------------------------------------------

fig_annotation_quality <- function(aq) {
  d <- tibble(metric = c("Coding density (%)", "Short CDS, under 300 bp (%)",
                         "Hypothetical CDS (%)"),
              value = c(aq$coding_density_percent, aq$short_cds_percent,
                        aq$hypothetical_percent))
  d <- dplyr::filter(d, !is.na(value))
  ggplot(d, aes(value, metric)) +
    annotate("rect", xmin = EXPECTED_CODING_DENSITY[["low"]],
             xmax = EXPECTED_CODING_DENSITY[["high"]], ymin = -Inf, ymax = Inf,
             fill = OKABE_ITO[3], alpha = 0.15) +
    geom_col(width = 0.6, fill = OKABE_ITO[5]) +
    geom_text(aes(label = sprintf("%.1f", value)), hjust = -0.2,
              size = FIG$base_font_pt / 3.2) +
    scale_x_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.1))) +
    labs(x = "Percent", y = NULL,
         subtitle = sprintf("Shaded band: coding density expected for a bacterial genome (%d-%d%%)",
                            EXPECTED_CODING_DENSITY[["low"]], EXPECTED_CODING_DENSITY[["high"]]))
}

# ---- I7: taxonomy triangulation --------------------------------------------

fig_relatedness <- function(tc) {
  d <- tibble(metric = c("ANI (FastANI)", "AAI (EzAAI)", "POCP"),
              value = c(tc$ani_percent, tc$aai_percent, tc$pocp_percent),
              threshold = c(ANI_SPECIES_LOW, NA_real_, POCP_GENUS))
  ggplot(d, aes(metric, value, fill = metric)) +
    geom_col(width = 0.6) +
    geom_errorbar(aes(ymin = threshold, ymax = threshold), linetype = "dashed",
                  colour = "grey20", linewidth = 0.4, width = 0.75, na.rm = TRUE) +
    geom_text(aes(label = ifelse(is.na(value), "not available", sprintf("%.2f%%", value))),
              vjust = -0.4, size = FIG$base_font_pt / 3.2) +
    scale_fill_manual(values = setNames(fig_pal(3), d$metric), guide = "none") +
    scale_y_continuous(limits = c(0, 105), expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "Identity or conserved proteins (%)")
}

# ---- per-tool figures -------------------------------------------------------

fig_bakta_features <- function(d) {
  ggplot(d, aes(stats::reorder(feature, count), count, fill = feature)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = format(count, big.mark = ",")), hjust = -0.15,
              size = FIG$base_font_pt / 3.2) +
    scale_fill_manual(values = setNames(fig_pal(nrow(d)), d$feature), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
    coord_flip() + labs(x = NULL, y = "Number of features")
}

fig_cog <- function(d) {
  ggplot(d, aes(category, percent, fill = supergroup)) +
    geom_col(width = 0.8) +
    scale_fill_manual(values = setNames(fig_pal(length(unique(d$supergroup))),
                                        unique(d$supergroup)), name = NULL) +
    labs(x = "COG functional category (one-letter code)",
         y = "Share of classified proteins (%)")
}

fig_cds_lengths <- function(d, subtitle) {
  ggplot(d, aes(length, fill = strand)) +
    geom_histogram(bins = 50, position = "identity", alpha = 0.6, colour = NA) +
    scale_fill_manual(values = c("+" = OKABE_ITO[5], "-" = OKABE_ITO[6]), name = "Strand") +
    scale_x_log10(labels = lab_bp) +
    labs(x = "Coding sequence length (bp, log10 scale)",
         y = "Number of coding sequences", subtitle = subtitle)
}

fig_amr_terms <- function(d) {
  d$term <- short_label(d$term)
  ggplot(d, aes(stats::reorder(term, n), n, fill = cut_off)) +
    geom_col(width = 0.75) +
    scale_fill_manual(values = CUTOFF_COLOURS, name = "RGI cut-off") +
    facet_wrap(~ facet, scales = "free_y", ncol = 1) +
    coord_flip() + labs(x = NULL, y = "Number of AMR determinants")
}

fig_rgi_scatter <- function(d) {
  ggplot(d, aes(ref_coverage, identity, colour = cut_off, text = best_hit_aro)) +
    geom_point(size = 1.6, alpha = 0.85) +
    scale_colour_manual(values = CUTOFF_COLOURS, name = "RGI cut-off") +
    coord_cartesian(xlim = c(0, 105), ylim = c(0, 105)) +
    labs(x = "Length of reference sequence covered (%)",
         y = "Identity to the CARD reference (%)")
}

# Drug class against resistance mechanism, the heatmap the prompt asks for.
fig_amr_class_mechanism <- function(rgi) {
  if (!nrow(rgi)) return(NULL)
  expand_two <- function(d) {
    dc <- strsplit(ifelse(is.na(d$drug_class), "unclassified", d$drug_class), ";\\s*")
    rm <- strsplit(ifelse(is.na(d$resistance_mechanism), "unclassified",
                          d$resistance_mechanism), ";\\s*")
    out <- list()
    for (i in seq_len(nrow(d)))
      out[[i]] <- tidyr::expand_grid(drug_class = dc[[i]], mechanism = rm[[i]])
    dplyr::bind_rows(out)
  }
  d <- dplyr::count(expand_two(rgi), drug_class, mechanism, name = "n")
  d$drug_class <- short_label(d$drug_class, 38); d$mechanism <- short_label(d$mechanism, 32)
  ggplot(d, aes(mechanism, drug_class, fill = n)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_text(aes(label = n), size = FIG$base_font_pt / 3.2) +
    scale_fill_gradient(low = "#F7F7F7", high = OKABE_ITO[6], name = "Determinants") +
    labs(x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

fig_virulence <- function(d) {
  d$mechanism <- short_label(d$mechanism)
  ggplot(d, aes(stats::reorder(mechanism, count), count, fill = category)) +
    geom_col(width = 0.75) +
    scale_fill_manual(values = setNames(fig_pal(length(unique(d$category))),
                                        unique(d$category)), name = NULL) +
    coord_flip() + labs(x = NULL, y = "Number of virulence factor genes")
}

fig_mobileog <- function(d) {
  ggplot(d, aes(stats::reorder(category, count), count, fill = category)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = count), hjust = -0.2, size = FIG$base_font_pt / 3.2) +
    scale_fill_manual(values = setNames(fig_pal(nrow(d)), d$category), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
    coord_flip() + labs(x = NULL, y = "Number of predicted mobile genetic elements")
}

fig_systems_bar <- function(d, ylab = "Number of systems") {
  ggplot(d, aes(stats::reorder(model, n), n, fill = model)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = n), hjust = -0.25, size = FIG$base_font_pt / 3.2) +
    scale_fill_manual(values = setNames(fig_pal(nrow(d)), d$model), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.2)),
                       breaks = function(x) unique(floor(pretty(x)))) +
    coord_flip() + labs(x = NULL, y = ylab)
}

fig_bgc <- function(d) {
  d$region <- short_label(d$region, 30)
  ggplot(d, aes(length / 1000, stats::reorder(region, length), fill = type,
                text = most_similar_cluster)) +
    geom_col(width = 0.75) +
    geom_text(aes(label = ifelse(is.na(similarity_percent), "",
                                 sprintf("%.0f%%", similarity_percent))),
              hjust = -0.2, size = FIG$base_font_pt / 3.2) +
    scale_fill_manual(values = setNames(fig_pal(length(unique(d$type))),
                                        unique(d$type)), name = "Cluster type") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(x = "Region length (kb)", y = NULL)
}

# ---- integrated genome track ------------------------------------------------

# Every placed feature on one coordinate system, one track per contig.
fig_genome_track <- function(tracks, contig_lengths) {
  ggplot(tracks, aes(y = contig, text = label)) +
    geom_segment(data = contig_lengths, aes(x = 0, xend = length, y = contig, yend = contig),
                 colour = "grey85", linewidth = 2.4, inherit.aes = FALSE) +
    geom_segment(aes(x = start, xend = end, yend = contig, colour = feature_class),
                 linewidth = 3.4, lineend = "butt") +
    scale_colour_manual(values = FEATURE_COLOURS, name = NULL) +
    scale_x_continuous(labels = lab_bp) +
    labs(x = "Position on contig (bp)", y = NULL)
}

# GC content and cumulative GC skew for one contig; the skew minimum and maximum
# approximate the origin and terminus on a closed replicon.
fig_gc_skew <- function(d, contig) {
  long <- tidyr::pivot_longer(d, c(gc_percent, cumulative_skew),
                              names_to = "panel", values_to = "value")
  long$panel <- ifelse(long$panel == "gc_percent", "GC content (%)",
                       "Cumulative GC skew (arbitrary units)")
  ggplot(long, aes(position, value)) +
    geom_line(linewidth = 0.4, colour = OKABE_ITO[5]) +
    facet_wrap(~ panel, scales = "free_y", ncol = 1) +
    scale_x_continuous(labels = lab_bp) +
    labs(x = sprintf("Position on %s (bp)", contig), y = NULL)
}

# ---- cohort figures ---------------------------------------------------------

fig_cohort_heatmap <- function(d, fill_lab, binary = FALSE) {
  d$gene <- short_label(d$gene)
  g <- ggplot(d, aes(sample, gene, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.2)
  g <- if (binary)
    g + scale_fill_gradient(low = OKABE_ITO[5], high = OKABE_ITO[5], na.value = "white",
                            guide = "none")
  else g + scale_fill_gradient(low = "#F0F0F0", high = OKABE_ITO[5], na.value = "white",
                               name = fill_lab)
  g + labs(x = NULL, y = NULL) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# Clustered heatmap ("clustermap"): dendrograms of genomes (top) and genes (left)
# from hierarchical clustering, cells coloured by identity or presence. Composed with
# patchwork, so it is exported as a static figure.
fig_clustermap <- function(cm, fill_lab = "Identity (%)", height_mm = 150) {
  if (is.null(cm)) return(NULL)
  mat <- cm$mat
  so <- if (!is.null(cm$hc_samples)) cm$hc_samples$order else seq_len(ncol(mat))
  go <- if (!is.null(cm$hc_genes)) cm$hc_genes$order else seq_len(nrow(mat))
  samples <- colnames(mat)[so]; genes <- rownames(mat)[go]
  ns <- length(samples); ng <- length(genes)
  long <- tibble(gene = rep(rownames(mat), times = ncol(mat)),
                 sample = rep(colnames(mat), each = nrow(mat)), value = as.vector(mat))
  long$x <- match(long$sample, samples); long$y <- match(long$gene, genes)
  long$value[long$value == 0] <- NA
  # Gene label size follows the row height so labels never overlap.
  row_mm <- (height_mm * 0.82) / max(ng, 1)
  lab_pt <- max(3.5, min(FIG$base_font_pt - 1, row_mm / 0.3528 * 0.78))
  long$text <- sprintf("%s\n%s\n%s", long$gene, long$sample,
                       ifelse(is.na(long$value), "not detected", if (cm$binary) "present" else sprintf("%.1f%%", long$value)))
  heat <- ggplot(long, aes(x, y, fill = value, text = text)) +
    geom_tile(colour = "white", linewidth = 0.25) +
    scale_x_continuous(breaks = seq_len(ns), labels = samples, expand = c(0, 0),
                       limits = c(0.5, ns + 0.5)) +
    scale_y_continuous(breaks = seq_len(ng), labels = short_label(genes, 40),
                       expand = c(0, 0), limits = c(0.5, ng + 0.5), position = "right") +
    labs(x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                     size = FIG$base_font_pt - 1),
          axis.text.y.right = element_text(size = lab_pt, margin = margin(l = 2)),
          axis.ticks.length = grid::unit(1, "pt"), panel.grid = element_blank(),
          panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.3),
          legend.position = "bottom", legend.key.height = grid::unit(0.5, "lines"),
          legend.key.width = grid::unit(2.2, "lines"))
  heat <- if (cm$binary)
    heat + scale_fill_gradient(low = OKABE_ITO[5], high = OKABE_ITO[5], na.value = "grey96",
                               guide = "none")
  else heat + scale_fill_gradientn(colours = c("#FFF3C4", "#F6B04C", "#D55E00", "#5C1A00"),
      limits = c(cm$min_value %||% 0, 100), na.value = "grey96", name = fill_lab)
  dend_seg <- function(hc) {
    dd <- ggdendro::dendro_data(stats::as.dendrogram(hc), type = "rectangle")
    dd$segments
  }
  top <- if (!is.null(cm$hc_samples)) ggplot(dend_seg(cm$hc_samples)) +
    geom_segment(aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.3, colour = "grey25") +
    scale_x_continuous(expand = c(0, 0), limits = c(0.5, ns + 0.5)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) + theme_void() else patchwork::plot_spacer()
  left <- if (!is.null(cm$hc_genes)) ggplot(dend_seg(cm$hc_genes)) +
    geom_segment(aes(x = y, y = x, xend = yend, yend = xend), linewidth = 0.25, colour = "grey25") +
    scale_x_reverse(expand = expansion(mult = c(0.05, 0))) +
    scale_y_continuous(expand = c(0, 0), limits = c(0.5, ng + 0.5)) + theme_void() else patchwork::plot_spacer()
  design <- "#A\nBC"
  patchwork::wrap_plots(A = top, B = left, C = heat, design = design,
                        widths = c(1, 5), heights = c(1, 7))
}

fig_cohort_stats <- function(d) {
  ggplot(d, aes(value, tidytext_reorder(sample, value, metric), fill = sample)) +
    geom_col(width = 0.75) +
    scale_fill_manual(values = setNames(fig_pal(length(unique(d$sample))),
                                        unique(d$sample)), guide = "none") +
    scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
    scale_x_continuous(labels = scales::label_number(big.mark = ","),
                       expand = expansion(mult = c(0, 0.08))) +
    facet_wrap(~ metric, scales = "free", ncol = 2) +
    labs(x = "Value (unit given in the panel title)", y = NULL) +
    theme(axis.text.y = element_text(size = FIG$base_font_pt - 1.5),
          panel.spacing = grid::unit(4, "mm"))
}

# I5: resistance against virulence, with mobility as the point size.
fig_convergence <- function(d) {
  ggplot(d, aes(amr_genes, virulence_factors, size = pmax(amr_in_mobile_context, 0.5),
                colour = plasmid_like_contigs > 0, text = sequence_type)) +
    geom_point(alpha = 0.85) +
    ggrepel::geom_text_repel(aes(label = sample), size = FIG$base_font_pt / 3,
                             max.overlaps = 20, show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = OKABE_ITO[6], `FALSE` = OKABE_ITO[2]),
                        labels = c(`TRUE` = "has a plasmid-like contig",
                                   `FALSE` = "no plasmid-like contig"), name = NULL) +
    scale_size_continuous(range = c(1.5, 6), name = "AMR genes in a mobile context") +
    labs(x = "AMR determinants (Perfect and Strict)", y = "Virulence factor genes")
}
