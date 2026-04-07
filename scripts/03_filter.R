# =============================================================================
# scripts/03_filter.R
# Input:  mse_peaks (memory), cfg, run_params
# Output: parts = list(spectra_mat, features_df, pixels_df, metadata)
# Checkpoint: {key}_03_filtered.rds — fully independent, safe to reload.
# =============================================================================

parts <- deconstruct(mse_peaks)
parts <- filter_top_features(parts, n = cfg$top_features)

save_checkpoint(cfg$checkpoint_dir, run_params$key, "03_filtered", parts)
