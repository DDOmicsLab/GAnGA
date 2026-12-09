
# Single entry point sourced by every page.
REPORT_R <- if (dir.exists("R")) "R" else file.path("..", "R")
source(file.path(REPORT_R, "00_setup.R"))
SOFTWARE <- {
  v <- parse_software_versions()
  if (nrow(v)) v else harvest_versions()
}
