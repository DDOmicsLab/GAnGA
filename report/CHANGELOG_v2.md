# GAnGA report module, version 2.1 - review fixes (9 December 2026)

These changes answer the review of the version 2 reports. Every item was checked by
re-rendering the short-read, long-read and hybrid *E. coli* reports and the short-read
cohort report.

1. **Quality verdict.** MIMAG (Bowers et al., 2017) is no longer used; it was written for
   metagenome-assembled genomes. The genome is now described with MIGS (Field et al.,
   2008) and checked against the NCBI requirements for prokaryotic genome submission and
   the RefSeq exclusion criteria: every contig at least 200 bp, no terminal Ns, contig N50
   at least 5,000 bp, at most 2,000 contigs and L50 at most 500, CheckM completeness at
   least 90%, contamination at most 5% (Parks et al., 2015), ANI to the reference at least
   96% over at least 80% of the genome (95 to 96% is inconclusive), genome size 0.3 to
   15 Mb and gene density 0.5 to 1.5 genes per kb. The overview shows each criterion with
   its requirement, observed value, status and NCBI basis, followed by a MIGS descriptor
   table. Terminal Ns and gap runs are counted from the polished FASTA
   (`data/contig_sequence_qc.tsv`). Figure 8 shades the RefSeq-ready region instead of the
   MIMAG regions. Code: `refseq_verdict()`, `fasta_qc()` and `migs_descriptors()` in
   `R/03_integrate.R`.
2. **Multi-panel figures.** Every faceted figure now has lettered panels, (a), (b), ...,
   and its legend lists each panel with its own description, so a panel can be cited as
   Figure 6a. This is done once in `fig_block()` (`R/05_legends.R`), so it applies to every
   current and future multi-panel figure; pages can pass `panel_desc` to describe panels.
   Figure 6 panels are now in a fixed, readable order with plain titles.
3. **Assembly interpretation by mode.** The interpretation notes on the assembly page are
   now written for the mode of the run: short reads (fragmentation at repeats, RagTag
   reference bias, Pilon), long reads (Flye and Racon, no reference scaffolding, residual
   homopolymer indels) and hybrid (Flye, then Pilon with the short reads).
4. **CRISPR-Cas loci.** New Figure 22 draws every CRISPR-Cas locus to scale: Cas genes as
   arrows coloured by functional module (adaptation, crRNA processing, interference;
   Makarova et al., 2020), CRISPR arrays with one tick per repeat and their spacer count,
   and orphan arrays with no Cas gene within the co-localisation window. Figure 21 now
   combines (a) systems by subtype and (b) CRISPR-Cas components against the mobilome. The
   cohort report gains Figure 38, the same view for every genome of the run, and a
   `cohort_crispr_loci` table. Code: `crispr_loci()` in `R/03_integrate.R`,
   `fig_crispr_loci()` in `R/04_plots.R`.
5. **Cohort virulence clustermap.** Figure 37 is now a clustered heatmap: only virulence
   factor hits with at least 60% identity are kept, and genomes and genes are ordered by
   hierarchical clustering of the identity matrix (Euclidean distance, average linkage),
   with dendrograms. When more genes pass than can be labelled, rows are taken in turn from
   each genome so that no genome disappears from the drawing; genomes are clustered on all
   genes either way.
6. **Cohort resistance heatmap.** Figure 36 uses the same layout (Jaccard distance on
   presence and absence), with gene labels sized to the row height, genome names set
   vertically and every genome shown, including genomes with no determinant. Figure 34 is
   now a two-column panel grid with lettered panels and its own panel descriptions.
7. **PDF tables.** Tables in the PDF are native Typst tables: ruled cells, a shaded header
   repeated on every page, numbers right-aligned with thousands separators, columns sized
   to their content, no hyphenation, and long identifiers allowed to wrap. The genome
   identity card, which was HTML-only, is now a table in the PDF, and file paths in the
   PDF are given from the run directory.
8. **Warnings in the PDF.** The FreeType message from systemfonts and textshaping is
   suppressed: the graphics packages are loaded once, silently, in `R/00_setup.R`, figure
   export is wrapped in `suppressWarnings()`, and the PDF profile sets `warning: false`
   and `message: false` explicitly.

Also fixed: cohort figure legends no longer name a single sample.

# GAnGA report module, version 2 - what changed, what was assumed, what is open

## What this version adds

Version 1 unified the three `quarto_scripts/` folders into one parameterised module.
Version 2 keeps that and adds the part you asked for: the tools' outputs are joined
onto one coordinate system, so the report can say where a resistance gene sits
relative to the mobile elements around it, and the reader can change the figures in
the browser without re-rendering.

### The integration layer

Everything rests on one join. Every tool's hits can be placed on the coordinate system
of the polished assembly: RGI, Phigaro, mobileOG-db, antiSMASH and Barrnap report
contig coordinates directly, and PanViTa and MacSyFinder report Bakta locus tags that
the Bakta feature table resolves to coordinates. For the short-read *E. coli* example
all 608 PanViTa virulence hits and all 127 MacSyFinder component genes resolved to
exact positions, which is what makes the rest possible.

Seven integrations, each chosen from the microbial-genomics literature of the last five
years rather than from what was easy to compute:

| # | Integration | Inputs joined | Why |
| --- | --- | --- | --- |
| I1 | Contig atlas and replicon triage | assembly, QUAST, mobileOG-db, every feature class | Plasmid-borne content behaves differently from chromosomal content; current plasmid-detection work (Microb Genom 2026, 10.1099/mgen.0.001843; NAR 2022, 10.1093/nar/gkab1115) shows a draft assembly cannot settle this, so the report triages and labels contigs plasmid-like. |
| I2 | Resistance in its mobile context | RGI, mobileOG-db, Phigaro, Bakta products, the atlas | Insertion-sequence-flanked resistance loci are the unit that moves between lineages (Nat Commun 2022, 10.1038/s41467-022-28819-2; Genome Med 2025, 10.1186/s13073-025-01474-0; Ann N Y Acad Sci 2021, 10.1111/nyas.14703). A gene list without its context does not show this. |
| I3 | Prophage cargo and density | Phigaro, Bakta, RGI, PanViTa, mobileOG-db | Prophages carry virulence and resistance cargo and are a recognised transfer route (mSphere 2024, 10.1128/msphere.00031-24; FEMS Microbiol Rev, 10.1093/femsre/fuaa041). |
| I4 | Defence repertoire against the mobilome | MacSyFinder CasFinder, Bakta CRISPR arrays, Phigaro, mobileOG-db | Defence systems cluster in islands beside mobile elements (Cell Host Microbe 2022, 10.1016/j.chom.2022.09.017; Phil Trans R Soc B 2025, 10.1098/rstb.2024.0082). |
| I5 | Cohort resistance-virulence convergence | RGI, PanViTa, mobileOG-db, the atlas, across every genome of the run | Convergence of resistance and hypervirulence is the pattern that matters in current *K. pneumoniae* surveillance (Genome Med 2025, 10.1186/s13073-025-01474-0). |
| I6 | Assembly-quality-aware annotation flag | CheckM2 coding density, Bakta CDS lengths, the polishing path | A long-read assembly polished only with long reads retains indels that frameshift genes; the benchmark is explicit about this (BMC Genomics 2024, 10.1186/s12864-024-10582-x). Your own data shows it: coding density 88.0 per cent short-read, 75.6 hybrid, 58.4 long-read-only, with 65.2 per cent of long-read CDS under 300 bp. |
| I7 | Taxonomy triangulation | FastANI, EzAAI, POCP, mlst, Barrnap | One number is not an identification; the report states agreement or disagreement across the four. |

One proposal was rejected. Composition-based genomic-island calling (GC skew plus
k-mer deviation) was considered and left out: without a reference-based or
phylogenetic method it produces calls that cannot be defended. GC content and
cumulative skew are shown descriptively, with the caveat that the curve is broken by
contig boundaries on a draft assembly.

### Figures the reader can change

- The integrated genome view has browser-side controls: which contigs are drawn, which
  feature classes, a minimum identity, and the co-localisation window in kilobases.
  Changing the window recomputes the mobility classification and the counts live.
- Every plotly figure can be zoomed, filtered by legend entry, hovered for the
  underlying record and saved as SVG.
- Every figure is one R function returning a ggplot, so a figure can be changed in R
  and re-exported with one call; the `figures:` block of `report_config.yaml` changes
  the size, resolution, font and palette of all of them at once.
- The numbers printed in the text and the exported files always correspond to the
  defaults recorded in the legends, never to the reader's current slider position. The
  figure text says so.

### The comprehensive PDF

`quarto render --profile pdf` produces one PDF of the whole report through Typst,
which ships inside Quarto, so no LaTeX is needed. Interactive tables become printed
tables (first 25 rows, first 10 columns, with a pointer to the full TSV) and
interactive figures become the exported 300 dpi images. The example reports run to 74
to 86 pages.

## Deviations from the brief, and why

1. **Prodigal.** The brief lists a gene-prediction step. The rule exists in some
   versions of the workflow but produced no output in any of the 61 example genomes, so
   the coding sequences come from Bakta, which calls genes with Prodigal internally.
   The figure legend says this. If the rule starts producing output the registry key
   `prodigal_tsv` already points at it.
2. **Defence systems.** The brief speaks of defence systems. GAnGA runs the CasFinder
   models only, so the report says CRISPR-Cas and states in the legend that
   restriction-modification, abortive infection, retrons and the rest are not assessed.
   Calling it a defence survey would overstate what was run.
3. **TIFF export is off by default.** 600 dpi LZW TIFFs were about three times the size
   of everything else in the report put together (29 MB of a 43 MB figure folder).
   `figures.formats` turns them back on; PDF, SVG and PNG at 300 dpi are produced
   always.
4. **RGI Loose hits are excluded by default.** They fall below the CARD curated
   bitscore cut-off. The count is still reported, and `options.rgi_include_loose`
   includes them.
5. **No statistical testing.** Prophage cargo enrichment is reported as a density ratio,
   not as a test. With a handful of prophages per genome a p-value would be misleading.

## Bugs found in the example data, and what they mean for you

1. **mobileOG-db names ORFs, not contigs.** The `Contig/ORF Name` column holds
   `contig_1_1`, the contig plus a gene index. Joining on it directly silently drops
   every mobile element from every contig-level comparison. After stripping the index,
   37 of the 52 short-read *E. coli* resistance determinants have a mobility signal
   within 10 kb, against 10 before the fix. Any analysis of yours that joins this file
   on that column has the same problem.
2. **Per-contig read depth does not survive polishing in short-read mode.** Unicycler
   writes depth into its FASTA headers, Pilon does not keep it, so the polished
   assembly carries no depth. The replicon triage therefore has one fewer piece of
   evidence in short-read mode than in long-read and hybrid mode, where Flye's
   `assembly_info.txt` is read. The contig plot shows GC content instead and says so.
   Writing the Unicycler depths into a side table before polishing would restore it.
3. **A figure can ask for a canvas the graphics devices refuse.** Panels sized by
   their row count (the per-contig cargo chart, for example) were given a height of
   10 mm plus 5 mm per contig. On the long-read *B. subtilis* assembly, with 309
   contigs, that is a canvas 1.5 m tall: every export silently failed, the page still
   emitted an image element pointing at nothing, and the Typst compile of the PDF
   stopped. Figure heights are now clamped to 300 mm, the cargo chart draws at most
   the 40 most loaded contigs and says so in its legend, and a figure whose export
   fails degrades to its legend instead of breaking the render.
4. **QUAST reports more misassemblies after polishing than before** for short-read
   *E. coli* (12 against 1) together with more indels and mismatches per 100 kb, while
   the assembly is far less fragmented (6 contigs against 81, N50 4.55 Mb against
   110 kb). That is the RagTag scaffolding step being measured, not Pilon damaging the
   assembly, but the report shows both columns so the pattern is visible rather than
   hidden.

## Open issues for the maintainers

1. **`absolute_paths.txt` is gone.** Any downstream script that reads it needs pointing
   at `report_config.yaml` and `report/ganga_registry.yaml`.
2. **Versions are not recorded by most tools.** RGI, Phigaro, mobileOG-db, PanViTa,
   GenoVi, mlst, FastANI, EzAAI, Barrnap, Trimmomatic, FastQC, Chopper, RagTag and
   Racon write no version into their output. The new `software_versions` rule records
   what the conda environment files pin; until a run uses it, the methods paragraph
   names those tools without a version rather than guessing one.
3. **Hybrid mode has two chopper rules.** `rules/hybrid_data.smk` contains both
   `00_chopper` and `01_chopper` as output directories; the example outputs have
   `01_chopper`. The registry matches on the suffix so both work, but the duplication
   is worth removing.
4. **The cohort report reads every genome of the run.** For the 11-genome short-read
   example it takes 3 minutes for the HTML and 6 for the PDF. For a run of several
   hundred genomes the cohort page should be given a sample cap or a pre-computed
   summary table.
5. **`scripts/install_packages.R` is no longer used by the report.** Packages come from
   `envs/report.yaml`. Keep the script only if another rule needs it.
6. **CheckM1 and CRISPRcasIdentifier branches are retained** as fallbacks for output
   folders produced by older versions of the workflow. They can be deleted once no such
   folder needs reading.

## Rendering the whole example set

All 61 genomes of the three example runs were rendered, HTML and PDF each, plus one
cohort report per run:

| Run | Genomes | Per-genome reports | Cohort report |
| --- | --- | --- | --- |
| short-read | 11 | 11 HTML + 11 PDF | yes |
| long-read | 25 | 25 HTML + 25 PDF | yes |
| hybrid | 25 | 25 HTML + 25 PDF | yes |

64 reports in total, 0 broken links in any file manifest, 25 to 36 figures per genome
depending on which modules produced output. A per-genome report takes about 10 minutes
for both formats on one core; four at a time, the 58 outstanding genomes took about
two and a half hours. The cohort report takes 3 minutes for the HTML and 6 for the PDF
over 11 genomes, and scales with the number of genomes in the run, which is why the
open issue about capping it for large runs matters.

A single-file variant of the report is also possible and was produced for short-read
*E. coli*: concatenating the pages into one `.qmd` and rendering with
`embed-resources: true` gives one 15.9 MB HTML file that opens offline with the
interactive figures, tables and controls intact. It is not wired into the workflow; if
you want it per genome, it is one more rule and about three minutes a genome.
