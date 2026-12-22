conda_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(conda_lib)) {
  .libPaths(conda_lib)
} else {
  user <- Sys.getenv("USER")
  .libPaths(paste0("/home/", user, "/miniconda3/envs/ganga/lib/R/library"))
}
cat("Using library path:", .libPaths(), "\n")

# Set CRAN repo
options(repos = c(CRAN = "https://cloud.r-project.org"))

# ------------------ Bioconductor Packages ------------------ #
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Required Bioconductor packages
bioc_packages <- c(
  "Biostrings", "BiocGenerics", "ComplexHeatmap", "circlize", "GenomeInfoDb", "GenomeInfoDbData",
  "IRanges", "S4Vectors", "XVector", "zlibbioc"
)

# Check which packages are missing
missing_bioc <- bioc_packages[!bioc_packages %in% rownames(installed.packages())]

# Install all missing packages at once in the Conda env library
if (length(missing_bioc) > 0) {
  BiocManager::install(
    missing_bioc,
    ask = FALSE,
    update = FALSE,
    lib = .libPaths()[1]  # ensures installation in the correct library
  )
}

# ---------------------- CRAN Packages ---------------------- #
# Set CRAN repo
options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_packages <- c(
  "xfun", "dplyr", "tibble", "ggplot2", "readr", "fastqcr", "knitr",
  "rmarkdown", "kableExtra", "stringr", "systemfonts", "scales",
  "xml2", "vctrs", "withr", "yaml", "data.table", "rvest", "jsonlite",
  "grid", "gridExtra", "textshaping", "devtools", "png", "tidyr",
  "purrr", "httpuv", "httr", "httr2", "curl", "gert", "labeling",
  "magrittr", "openssl", "prettyunits", "sessioninfo", "fansi",
  "RColorBrewer", "fansi", "svglite", "ragg", "later", "lattice",
  "ini", "selectr", "usethis", "pkgdown", "pkgbuild", "pkgload",
  "remotes", "desc", "commonmark", "clipr", "whisker", "downlit",
  "pkgconfig", "rlang", "rstudioapi", "utf8", "bit", "bit64", "brio",
  "rcmdcheck", "testthat", "crayon", "zip", "vroom", "isoband",
  "gh", "gitcreds", "askpass", "sys", "xopen", "profvis", "shiny",
  "miniUI", "brew", "colorspace", "cpp11", "credentials",
  "diffobj", "generics", "ggsci",	"gtable", "hms", "htmlwidgets", "mgcv",	"munsell", "nlme",
  "pheatmap", "pillar",	"praise", "progress", "promises", "Rcpp", "roxygen2", "rprojroot",
  "rversions", "sourcetools", "stringi", "tidyselect", "tzdb", "urlchecker", "viridisLite",	
  "waldo", "xtable"

)


# Install CRAN packages only if missing
for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

# ------------------ TinyTeX: not needed ------------------ #
# GAnGA reports use Typst, which ships with Quarto, so no LaTeX is installed.
message("Skipping TinyTeX: GAnGA reports use Typst (bundled with Quarto).")

# ------------------ Done ------------------ #
message("✅ All R and Bioconductor packages installed successfully.")
