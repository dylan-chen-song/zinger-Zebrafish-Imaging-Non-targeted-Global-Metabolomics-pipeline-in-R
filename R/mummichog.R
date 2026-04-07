# =============================================================================
# R/mummichog.R — MetaboAnalystR / mummichog pathway analysis
# =============================================================================

#' Enumerate all mummichog jobs: comparisons x modes x directions x regions.
#'
#' @return a list of job descriptors with file / mode / tag / region.
enumerate_jobs <- function(cfg) {
  jobs <- list()
  directions <- c("ALL", "UP", "DOWN")
  for (comp in cfg$comparisons) {
    comp_tag <- paste0(comp$treat, "_vs_", comp$ctrl)
    for (mode in c("POS", "NEG")) {
      ion_mode <- if (mode == "POS") "positive" else "negative"
      for (region in names(cfg$regions)) {
        for (dir in directions) {
          suffix <- if (dir == "ALL") "" else paste0("_", dir)
          fname <- sprintf("%s_%s_%s_STRICT_filtered_abslogFC_%g%s.csv",
                           comp_tag, mode, region,
                           cfg$logfc$fc_threshold, suffix)
          rel <- file.path(paste0("logFC_", mode), fname)
          jobs[[length(jobs) + 1]] <- list(
            file     = rel,
            mode     = mode,
            ion_mode = ion_mode,
            tag      = sprintf("%s_%s_%s_%s", comp_tag, mode, region, dir),
            region   = region
          )
        }
      }
    }
  }
  jobs
}

#' Run a single mummichog job. Silently skips if the file is missing or too
#' small. Relocates MetaboAnalyst's auto-generated mummichog_*.csv files into
#' the per-job output directory.
run_mummichog <- function(input_file, ion_mode, tag, results_dir,
                           organism = "dre_kegg", p_value = 0.05,
                           min_peaks = 20, version = "v2",
                           ppm = 10, mass_tol = 0.02) {
  if (!requireNamespace("MetaboAnalystR", quietly = TRUE)) {
    stop("MetaboAnalystR is not installed.")
  }
  if (!file.exists(input_file)) {
    message(sprintf("[mummichog] skip (missing): %s", tag))
    return(invisible(NULL))
  }
  n <- nrow(utils::read.csv(input_file))
  if (n < min_peaks) {
    message(sprintf("[mummichog] skip (%d peaks < %d): %s", n, min_peaks, tag))
    return(invisible(NULL))
  }

  message(sprintf("\n========== %s (%d peaks) ==========", tag, n))

  mSet <- MetaboAnalystR::InitDataObjects("mass_all", "mummichog", FALSE, 150)
  mSet <- MetaboAnalystR::SetPeakFormat(mSet, "mpt")
  mSet <- MetaboAnalystR::UpdateInstrumentParameters(mSet, ppm, ion_mode, "yes", mass_tol)
  mSet <- MetaboAnalystR::Read.PeakListData(mSet, input_file)
  mSet <- MetaboAnalystR::SanityCheckMummichogData(mSet)
  mSet <- MetaboAnalystR::SetPeakEnrichMethod(mSet, "mum", version)
  mSet <- MetaboAnalystR::SetMummichogPval(mSet, p_value)
  mSet <- MetaboAnalystR::PerformPSEA(mSet, organism, "current", 3, 100)

  out_dir <- file.path(results_dir, "mummichog_results", tag)
  ensure_dir(out_dir)

  tryCatch({
    mSet <- MetaboAnalystR::PlotPeaks2Paths(
      mSet, file.path(out_dir, "peaks_to_paths_"), "png", 150, width = NA
    )
  }, error = function(e) message("[mummichog] plot failed: ", e$message))

  # Relocate auto-generated files from working dir to out_dir.
  auto <- list.files(".", pattern = "^mummichog.*\\.csv$", full.names = TRUE)
  for (af in auto) {
    file.copy(af, file.path(out_dir, basename(af)), overwrite = TRUE)
    file.remove(af)
  }

  message(sprintf("[mummichog] done: %s", tag))
  invisible(out_dir)
}
