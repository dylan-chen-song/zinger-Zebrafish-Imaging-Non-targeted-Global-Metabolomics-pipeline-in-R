# =============================================================================
# scripts/02_downsample_peak.R
# Input:  mse (memory), cfg, run_params
# Output: mse_peaks (memory), subset_idx
# Note:   we do NOT serialise mse_peaks (matter back-end pointer problem).
#         The checkpoint here only records meta; Step 3 will save the plain
#         parts once we have deconstructed.
# =============================================================================

subset_idx <- downsample_2d(mse, step = cfg$grid_step)

mse_peaks <- peak_process(
  mse[, subset_idx],
  snr         = cfg$peak_snr,
  sample_size = cfg$peak_sample_size,
  chunk_mb    = cfg$chunk_size_peak_mb
)

save_meta_checkpoint(cfg$checkpoint_dir, run_params$key, "02_peaks",
                     list(n_pixels_subset = length(subset_idx),
                          n_features      = nrow(mse_peaks)))
