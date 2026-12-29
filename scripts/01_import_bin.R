# =============================================================================
# scripts/01_import_bin.R
# Input:  cfg, run_params (from 00_run.R env)
# Output: mse (live in memory), meta checkpoint
# =============================================================================

imzml_file <- cfg$samples[[run_params$sample]][[run_params$mode]]
imzml_path <- file.path(cfg$data_dir, imzml_file)

mse <- import_mse(imzml_path,
                  bin_ppm  = cfg$bin_ppm,
                  chunk_mb = cfg$chunk_size_mb)

save_meta_checkpoint(cfg$checkpoint_dir, run_params$key, "01_binned",
                     list(n_features = nrow(mse),
                          n_pixels   = ncol(mse),
                          imzml_file = imzml_file))
