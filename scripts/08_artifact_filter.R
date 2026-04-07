# =============================================================================
# scripts/08_artifact_filter.R   (Phase B)
# Input:  {results_dir}/logFC_{MODE}/*_logFC.csv
# Output: ANNOTATED / STRICT / RELAXED CSVs + MetaboAnalyst input files.
# =============================================================================

for (mode in c("POS", "NEG")) {
  logfc_dir <- file.path(cfg$results_dir, paste0("logFC_", mode))
  if (!dir.exists(logfc_dir)) next
  files <- list.files(logfc_dir, pattern = "_logFC\\.csv$", full.names = TRUE)
  if (length(files) == 0) next

  for (f in files) {
    process_logfc_file(
      f, out_dir = logfc_dir,
      raw_threshold   = cfg$artifact$raw_threshold,
      gap_candidates  = cfg$artifact$gap_candidates,
      gap_tolerance   = cfg$artifact$gap_tolerance,
      min_consecutive = cfg$artifact$min_consecutive,
      fc_threshold    = cfg$logfc$fc_threshold
    )
  }
}

message("\n[08] artifact filter done.")
