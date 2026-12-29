# =============================================================================
# scripts/05_cluster.R
# Input:  mse_final (memory or via checkpoint), cfg, run_params
# Output: ssc_result + PNG + topFeatures CSV
# Checkpoint: {key}_05_ssc.rds
# =============================================================================

if (!exists("mse_final") || is.null(mse_final)) {
  ck <- load_checkpoint(cfg$checkpoint_dir, run_params$key, "04_clean")
  if (is.null(ck)) stop("04_clean checkpoint missing; rerun Step 1-4.")
  mse_final   <- ck$mse_final
  index_chain <- ck$index_chain
}

ssc_result <- run_ssc(
  mse_final,
  k       = run_params$ssc$k,
  r       = run_params$ssc$r,
  s       = run_params$ssc$s,
  weights = run_params$ssc$weights
)

bg_tag <- switch(run_params$bg$method,
                 "tic"    = paste0("bgTIC", round(run_params$bg$prob * 100)),
                 "kmeans" = paste0("bgKmeansK", run_params$bg$k),
                 "bg")

out_dir <- file.path(cfg$output_dir, "ssc", run_params$key)
export_ssc_results(
  ssc_result,
  key     = run_params$key,
  k       = run_params$ssc$k,
  out_dir = out_dir,
  bg_tag  = bg_tag,
  top_n   = cfg$clustering$top_features_export
)

save_checkpoint(cfg$checkpoint_dir, run_params$key, "05_ssc", ssc_result)

message("\n[05] Inspect the SSC segmentation PNG and write cluster ids into\n",
        "     config.yaml -> regions -> ", run_params$key, " before running 06.")
