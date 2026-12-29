# =============================================================================
# 00_run.R — launch the Zebrafish MSI Shiny harness
#
# Everything (sample selection, step execution, background removal, SSC,
# region picking, Phase B runs, session history) lives in the Shiny app under
# ./app. Just source this file from an R session started in the project root.
# =============================================================================

if (!requireNamespace("shiny", quietly = TRUE)) {
  stop("Please install.packages('shiny') first.")
}

shiny::runApp("app", launch.browser = TRUE)
