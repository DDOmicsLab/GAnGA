# quarto_scripts/setup.R

# ── 1. Read absolute_paths.txt ──────────────────────────────────────────────
raw   <- readLines("absolute_paths.txt")
raw   <- raw[nzchar(trimws(raw))]
pairs <- strsplit(raw, "=", fixed = TRUE)
paths <- setNames(
  sapply(pairs, function(x) paste(x[-1], collapse = "=")),
  sapply(pairs, `[[`, 1)
)

# ── 2. Helpers ───────────────────────────────────────────────────────────────
get_path <- function(key) {
  val <- paths[[key]]
  if (is.null(val) || trimws(val) == "NA") NA_character_ else trimws(val)
}

module_enabled <- function(mod) {
  mods <- trimws(strsplit(paths[["enabled_modules"]], ",")[[1]])
  mod %in% mods
}

get_cmd_from_log <- function(log_key, tool_keyword = NULL) {
  log_path <- get_path(log_key)
  if (is.na(log_path) || !file.exists(log_path)) return("Log not available")
  lines     <- readLines(log_path, warn = FALSE)
  cmd_lines <- grep("^\\+", lines, value = TRUE)
  if (!is.null(tool_keyword)) {
    hit <- grep(tool_keyword, cmd_lines, value = TRUE)
    if (length(hit) > 0) cmd_lines <- hit
  }
  if (length(cmd_lines) == 0) return("Command not found in log")
  sub("^\\+\\s*", "", cmd_lines[1])
}

# ── 3. Convenience variables ─────────────────────────────────────────────────
sample_name <- get_path("sample_name")
outdir      <- get_path("outdir")