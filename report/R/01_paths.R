
# 01_paths.R -- mode detection and registry-driven path resolution.
# No path is ever read by line position. Every lookup goes through gp() / has().

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

MODE_SIGNATURES <- list(
  short  = c("_unicycler"),
  hybrid = c("_flye", "_pilon"),
  long   = c("_flye", "_racon")
)

# Infer the mode from the folder contents; an explicit value always wins.
detect_mode <- function(sample_dir, declared = NULL) {
  if (!is.null(declared) && nzchar(declared) && !is.na(declared)) return(declared)
  present <- basename(list.dirs(sample_dir, recursive = FALSE))
  for (m in c("short", "hybrid", "long")) {
    if (all(vapply(MODE_SIGNATURES[[m]], function(s)
          any(grepl(paste0(s, "$"), present)), logical(1)))) return(m)
  }
  NA_character_
}

read_registry <- function(file = file.path(REPORT_R, "..", "ganga_registry.yaml")) {
  yaml::read_yaml(file)$keys
}

# Folders one and two levels under the sample directory, for the `dir` match.
.candidate_dirs <- function(sample_dir) {
  lvl1 <- list.dirs(sample_dir, recursive = FALSE)
  lvl2 <- unlist(lapply(lvl1, list.dirs, recursive = FALSE), use.names = FALSE)
  paths <- c(sample_dir, lvl1, lvl2)
  names(paths) <- c(".", basename(lvl1),
                    file.path(basename(dirname(lvl2)), basename(lvl2)))
  paths
}

# Resolve one registry key to an absolute path. Returns NA when it cannot be found.
gp <- function(key, sample = NULL, cfg = gc_cfg) {
  sample <- sample %||% cfg$sample
  spec <- cfg$registry[[key]]
  if (is.null(spec)) return(NA_character_)
  if (!is.null(spec$modes) && !(cfg$mode %in% unlist(spec$modes))) return(NA_character_)
  sample_dir <- file.path(cfg$outdir, sample)
  if (!dir.exists(sample_dir)) return(NA_character_)
  cands <- .candidate_dirs(sample_dir)
  hit <- cands[grepl(spec$dir, names(cands))]
  if (!length(hit)) return(NA_character_)
  base <- sort(hit)[1]
  if (!nzchar(spec$file %||% "")) return(unname(base))
  for (pattern in strsplit(spec$file, "|", fixed = TRUE)[[1]]) {
    f <- Sys.glob(file.path(base, pattern))
    if (length(f)) return(sort(f)[1])
  }
  NA_character_
}

# All matches for a key that legitimately has several files, such as FastQC zips.
gp_all <- function(key, sample = NULL, cfg = gc_cfg) {
  sample <- sample %||% cfg$sample
  spec <- cfg$registry[[key]]
  if (is.null(spec)) return(character())
  if (!is.null(spec$modes) && !(cfg$mode %in% unlist(spec$modes))) return(character())
  cands <- .candidate_dirs(file.path(cfg$outdir, sample))
  hit <- cands[grepl(spec$dir, names(cands))]
  if (!length(hit)) return(character())
  sort(Sys.glob(file.path(sort(hit)[1], spec$file)))
}

# TRUE when the key resolves to a non-empty file or a non-empty directory.
has <- function(key, sample = NULL, cfg = gc_cfg) {
  v <- gp(key, sample, cfg)
  if (is.na(v)) return(FALSE)
  if (dir.exists(v)) return(length(list.files(v)) > 0)
  file.exists(v) && file.info(v)$size > 0
}

# Why a key is unusable. Distinguishes a disabled module from a missing file,
# which the previous report could not do.
why_missing <- function(key, sample = NULL, cfg = gc_cfg) {
  spec <- cfg$registry[[key]]
  if (is.null(spec)) return("not registered in ganga_registry.yaml")
  if (!is.null(spec$modes) && !(cfg$mode %in% unlist(spec$modes)))
    return(sprintf("not produced in %s-read mode", cfg$mode))
  if (length(cfg$modules_enabled) &&
      !is.null(spec$module) && !(spec$module %in% cfg$modules_enabled))
    return(sprintf("the '%s' module was not enabled for this run", spec$module))
  v <- gp(key, sample, cfg)
  if (is.na(v)) return("the file was not found in the sample folder")
  if (dir.exists(v)) return(if (length(list.files(v))) "present" else "the directory is empty")
  if (!file.exists(v)) return("the file is missing")
  if (file.info(v)$size == 0) return("the file is empty")
  "present"
}

# Path relative to the report folder, so the sample folder stays movable.
rel_to <- function(target, base) {
  t <- strsplit(sub("/+$", "", target), "/", fixed = TRUE)[[1]]
  b <- strsplit(sub("/+$", "", base), "/", fixed = TRUE)[[1]]
  n <- 0L
  while (n < min(length(t), length(b)) && t[n + 1L] == b[n + 1L]) n <- n + 1L
  paste(c(rep("..", length(b) - n), t[seq_len(length(t) - n) + n]), collapse = "/")
}

rel_link <- function(key_or_path, sample = NULL, cfg = gc_cfg) {
  v <- if (!is.na(gp(key_or_path, sample, cfg))) gp(key_or_path, sample, cfg) else key_or_path
  if (is.na(v)) return(NA_character_)
  rel_to(normalizePath(v, mustWork = FALSE),
         normalizePath(cfg$report_dir, mustWork = FALSE))
}

# One markdown bullet: description, relative link, absolute path as text.
file_line <- function(key, label, sample = NULL, cfg = gc_cfg) {
  st <- why_missing(key, sample, cfg)
  # Outputs that this mode never produces are left out of the file lists.
  if (grepl("^not produced in", st)) return(NULL)
  if (st != "present") return(sprintf("- %s: *%s*", label, st))
  if (IS_PDF) {
    # In print the path is given from the run directory, which keeps lines short.
    full <- gp(key, sample, cfg)
    od <- paste0(normalizePath(cfg$outdir, mustWork = FALSE), "/")
    rel <- if (startsWith(full, od)) substring(full, nchar(od) + 1) else full
    return(sprintf("- %s: `%s`", label, rel))
  }
  sprintf("- [%s](%s) <br><small>`%s`</small>", label, rel_link(key, sample, cfg),
          gp(key, sample, cfg))
}
