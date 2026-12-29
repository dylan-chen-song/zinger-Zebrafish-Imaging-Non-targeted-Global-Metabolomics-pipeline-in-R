# =============================================================================
# scripts/04_clean.R
# Input:  parts (memory or via checkpoint), subset_idx, cfg, run_params
# Output: mse_final, index_chain
# Checkpoint: {key}_04_clean.rds  (mse_final IS serialisable — new object)
#
# The background strategy dispatch lives inside clean_and_rebuild();
# user toggles it from 00_run.R via BG_METHOD.
# =============================================================================

if (!exists("parts") || is.null(parts)) {
  parts <- load_checkpoint(cfg$checkpoint_dir, run_params$key, "03_filtered")
  if (is.null(parts)) stop("03_filtered checkpoint missing; rerun Step 1-3.")
}
if (!exists("subset_idx")) {
  stop("subset_idx not in memory. Step 2 must be run in the same session.")
}

cleaned <- clean_and_rebuild(
  parts, run_params$bg,
  checkpoint_dir = cfg$checkpoint_dir,
  key            = run_params$key
)

mse_final   <- cleaned$mse_final
index_chain <- list(subset_idx     = subset_idx,
                    keep_pixel_idx = cleaned$keep_pixel_idx)

save_checkpoint(cfg$checkpoint_dir, run_params$key, "04_clean",
                list(mse_final   = mse_final,
                     index_chain = index_chain,
                     bg_info     = cleaned$bg_info))
