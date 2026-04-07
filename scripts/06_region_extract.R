# =============================================================================
# scripts/06_region_extract.R
# Input:  mse (memory), ssc_result (mem or checkpoint), index_chain, cfg
# Output: mean_spectrum CSV + coords RDS + validation PNG per region.
#         For each region: {results_dir}/{MODE}/{key}_{region}_mean_spectrum.csv
# =============================================================================

if (!exists("ssc_result") || is.null(ssc_result)) {
  ssc_result <- load_checkpoint(cfg$checkpoint_dir, run_params$key, "05_ssc")
  if (is.null(ssc_result)) stop("05_ssc checkpoint missing.")
}
if (!exists("index_chain") || is.null(index_chain)) {
  ck <- load_checkpoint(cfg$checkpoint_dir, run_params$key, "04_clean")
  if (is.null(ck)) stop("04_clean checkpoint missing.")
  index_chain <- ck$index_chain
}
if (!exists("mse")) {
  stop("Full mse not in memory. Step 06 needs mse + index_chain -- ",
       "rerun from Step 1 in the same session (Steps 2-5 will skip via checkpoint).")
}

region_names <- names(cfg$regions)
mode_dir <- file.path(cfg$results_dir, run_params$mode)
ensure_dir(mode_dir)

for (region_name in region_names) {
  region_cfg <- cfg$regions[[region_name]][[run_params$key]]
  if (is.null(region_cfg)) {
    message(sprintf("[06] %s has no config for %s, skipping",
                    region_name, run_params$key))
    next
  }

  message(sprintf("\n[06] === %s / %s ===", run_params$key, region_name))

  if (isTRUE(region_cfg$from_pos)) {
    pos_key <- paste0(run_params$sample, "_POS")
    pos_ck  <- load_checkpoint(
      cfg$checkpoint_dir, pos_key, paste0("06_region_", region_name)
    )
    if (is.null(pos_ck)) {
      stop(sprintf("NEG from_pos requested but POS checkpoint missing for %s / %s. ",
                   pos_key, region_name),
           "Run POS Phase A for this sample first.")
    }
    out <- extract_region_from_pos(mse, pos_ck$coords)
  } else {
    out <- extract_region_from_ssc(
      mse, ssc_result, index_chain, region_cfg,
      grid_step = cfg$grid_step
    )
  }

  out_csv <- file.path(mode_dir,
                       sprintf("%s_%s_mean_spectrum.csv",
                               run_params$key, region_name))
  write_mean_spectrum(out$mean_spec, out_csv)

  out_png <- file.path(cfg$output_dir, "regions",
                       sprintf("%s_%s_validation.png",
                               run_params$key, region_name))
  plot_validation(mse, out$final_idx, region_name, out_png)

  save_checkpoint(cfg$checkpoint_dir, run_params$key,
                  paste0("06_region_", region_name), out)
}
