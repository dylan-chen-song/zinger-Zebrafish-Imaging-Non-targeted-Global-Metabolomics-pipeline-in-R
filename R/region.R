# =============================================================================
# R/region.R — region extraction from SSC back to the full MSE
#
# Two entry points:
#   extract_region_from_ssc() — POS path (cluster + range + backtrack + expand)
#   extract_region_from_pos() — NEG path (reuse saved POS coords, match only)
# Both return the same shape:
#   list(final_idx, coords, mean_spec)
# =============================================================================

#' Select pixel indices inside ssc_result by cluster + optional x/y range.
select_from_ssc <- function(ssc_result, clusters, x_range = NULL, y_range = NULL) {
  coords_ssc <- Cardinal::coord(ssc_result)
  cluster_labels <- ssc_result$class
  cluster_num <- as.integer(as.character(cluster_labels))

  mask <- cluster_num %in% clusters
  if (!is.null(x_range)) mask <- mask & coords_ssc$x >= x_range[1] & coords_ssc$x <= x_range[2]
  if (!is.null(y_range)) mask <- mask & coords_ssc$y >= y_range[1] & coords_ssc$y <= y_range[2]

  idx <- which(mask)
  message(sprintf("[region] select_from_ssc: clusters=%s -> %d pixels",
                  paste(clusters, collapse = ","), length(idx)))
  if (length(idx) == 0) stop("No pixels selected from SSC.")
  idx
}

#' Dual-key backtrack: ssc_idx -> small_idx -> mse_idx, then physical coords.
#'
#' @param ssc_idx         integer vector (indices into ssc_result)
#' @param index_chain     list(subset_idx, keep_pixel_idx) from scripts/04
#' @param mse             the full MSE (needed for coord lookup)
#' @return data.frame with $x and $y (anchor physical coordinates in mse)
backtrack <- function(ssc_idx, index_chain, mse) {
  idx_in_small <- index_chain$keep_pixel_idx[ssc_idx]
  idx_in_mse   <- index_chain$subset_idx[idx_in_small]
  as.data.frame(Cardinal::coord(mse)[idx_in_mse, , drop = FALSE])
}

#' Expand anchor coords into a step x step grid and match back to mse.
#'
#' @param anchor_coords  data.frame with x, y
#' @param mse            full MSE
#' @param step_x,step_y  expansion sizes (default both = step)
#' @return integer vector of final mse column indices
expand_and_match <- function(anchor_coords, mse, step_x = 10, step_y = step_x) {
  expand_list <- vector("list", nrow(anchor_coords))
  for (i in seq_len(nrow(anchor_coords))) {
    cx <- anchor_coords$x[i]; cy <- anchor_coords$y[i]
    expand_list[[i]] <- expand.grid(
      x = seq(cx, cx + step_x - 1L),
      y = seq(cy, cy + step_y - 1L)
    )
  }
  target_map <- unique(do.call(rbind, expand_list))
  message(sprintf("[region] expand_and_match: %d anchors -> %d target coords",
                  nrow(anchor_coords), nrow(target_map)))

  all_coords <- Cardinal::coord(mse)
  keys_mse    <- paste(all_coords$x, all_coords$y, sep = "_")
  keys_target <- paste(target_map$x, target_map$y, sep = "_")
  final_idx   <- which(keys_mse %in% keys_target)
  message(sprintf("[region] matched %d mse pixels", length(final_idx)))
  final_idx
}

#' Match a previously saved coordinate set to column indices of another mse.
#'
#' Used by NEG to reuse POS coordinates on the same physical slice.
match_coords_to_mse <- function(pos_coords, mse) {
  all_coords <- Cardinal::coord(mse)
  keys_mse <- paste(all_coords$x, all_coords$y, sep = "_")
  keys_pos <- paste(pos_coords$x, pos_coords$y, sep = "_")
  final_idx <- which(keys_mse %in% keys_pos)
  message(sprintf("[region] match_coords_to_mse: %d pos coords -> %d mse pixels",
                  nrow(pos_coords), length(final_idx)))
  if (length(final_idx) == 0) stop("No overlap between POS coords and mse. Check alignment.")
  final_idx
}

#' Compute mean spectrum for a subset of mse columns.
compute_mean_spectrum <- function(mse, final_idx) {
  mse_region <- mse[, final_idx]
  avg <- Cardinal::featureApply(mse_region, mean)
  data.frame(
    mz        = Cardinal::mz(mse),
    intensity = as.numeric(avg)
  )
}

#' Write mean spectrum CSV, filtered to intensity > 0 and sorted.
write_mean_spectrum <- function(mean_spec_df, out_file) {
  df <- mean_spec_df[mean_spec_df$intensity > 0, ]
  df <- df[order(-df$intensity), ]
  ensure_dir(dirname(out_file))
  utils::write.csv(df, out_file, row.names = FALSE)
  message(sprintf("[region] wrote %s (%d peaks)", out_file, nrow(df)))
  invisible(out_file)
}

#' Scatter plot: selected pixels in red, background grey.
plot_validation <- function(mse, final_idx, region_name, out_file,
                             sample_bg = 20000) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    message("[region] ggplot2 missing — skipping validation plot"); return(invisible(NULL))
  }
  all_coords <- Cardinal::coord(mse)
  is_sel <- seq_len(ncol(mse)) %in% final_idx
  df <- data.frame(x = all_coords$x, y = all_coords$y,
                   region = ifelse(is_sel, region_name, "Other"))
  set.seed(42)
  idx <- c(which(is_sel),
           sample(which(!is_sel), min(sample_bg, sum(!is_sel))))
  p <- ggplot2::ggplot(df[idx, ], ggplot2::aes(x = x, y = y, color = region)) +
    ggplot2::geom_point(size = 0.3, alpha = 0.5) +
    ggplot2::scale_color_manual(values = setNames(c("red", "gray80"),
                                                  c(region_name, "Other"))) +
    ggplot2::coord_fixed() + ggplot2::theme_minimal() +
    ggplot2::labs(title = sprintf("%s extraction", region_name),
                  subtitle = sprintf("%d pixels selected", sum(is_sel)))
  ensure_dir(dirname(out_file))
  ggplot2::ggsave(out_file, p, width = 12, height = 6, dpi = 150)
  message(sprintf("[region] wrote %s", out_file))
}

#' High level region extraction (POS path).
#'
#' Returns list(final_idx, coords, mean_spec).
extract_region_from_ssc <- function(mse, ssc_result, index_chain, region_cfg,
                                    grid_step = 10) {
  sel <- select_from_ssc(
    ssc_result,
    clusters = region_cfg$clusters,
    x_range  = region_cfg$x_range,
    y_range  = region_cfg$y_range
  )
  anchors <- backtrack(sel, index_chain, mse)
  final_idx <- expand_and_match(anchors, mse, step_x = grid_step, step_y = grid_step)

  list(
    final_idx = final_idx,
    coords    = as.data.frame(Cardinal::coord(mse)[final_idx, , drop = FALSE]),
    mean_spec = compute_mean_spectrum(mse, final_idx)
  )
}

#' High level region extraction (NEG path, reuse POS coords).
extract_region_from_pos <- function(mse, pos_coords) {
  final_idx <- match_coords_to_mse(pos_coords, mse)
  list(
    final_idx = final_idx,
    coords    = as.data.frame(Cardinal::coord(mse)[final_idx, , drop = FALSE]),
    mean_spec = compute_mean_spectrum(mse, final_idx)
  )
}
