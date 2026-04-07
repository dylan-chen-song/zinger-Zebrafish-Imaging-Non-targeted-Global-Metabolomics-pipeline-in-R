# =============================================================================
# scripts/07_logfc.R   (Phase B — run once all Phase A is done)
# Input:  mean_spectrum CSVs under {results_dir}/{MODE}/
# Output: logFC CSV per comparison x mode x region under
#         {results_dir}/logFC_{MODE}/
# =============================================================================

for (comp in cfg$comparisons) {
  comp_tag <- paste0(comp$treat, "_vs_", comp$ctrl)
  for (mode in c("POS", "NEG")) {
    out_dir <- file.path(cfg$results_dir, paste0("logFC_", mode))
    for (region in names(cfg$regions)) {
      tryCatch({
        ctrl  <- read_mean_spectrum(comp$ctrl,  mode, region, cfg$results_dir)
        treat <- read_mean_spectrum(comp$treat, mode, region, cfg$results_dir)
      }, error = function(e) {
        message(sprintf("[07] skip %s %s %s: %s",
                        comp_tag, mode, region, e$message))
        return(invisible(NULL))
      })
      if (!exists("ctrl") || !exists("treat")) next

      df <- compute_logfc(
        ctrl, treat,
        treat_name   = comp$treat,
        pseudo       = cfg$logfc$pseudo_count,
        ppm_tol      = cfg$logfc$ppm_tolerance,
        target_tic   = cfg$logfc$target_tic,
        fc_threshold = cfg$logfc$fc_threshold
      )
      tag <- sprintf("%s_%s_%s", comp_tag, mode, region)
      write_logfc(df, tag, out_dir)

      rm(ctrl, treat)
    }
  }
}

message("\n[07] logFC done.")
