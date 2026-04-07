# =============================================================================
# R/shiny_plots.R — plot helpers used inside the Shiny UI
#
# These work on plain data (pixels_df, tic vector, cluster labels, ...),
# not on live Cardinal objects, so they are cheap to put inside reactives.
# =============================================================================

#' TIC histogram with the current threshold drawn as a red vertical line.
plot_tic_histogram <- function(tic_values, prob, direction = "below") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(NULL)
  thr <- stats::quantile(tic_values, probs = prob, na.rm = TRUE)
  df <- data.frame(log_tic = log2(tic_values + 1))
  ggplot2::ggplot(df, ggplot2::aes(x = log_tic)) +
    ggplot2::geom_histogram(bins = 100, fill = "steelblue",
                            color = "black", alpha = 0.8) +
    ggplot2::geom_vline(xintercept = log2(thr + 1),
                        color = "red", linewidth = 1) +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title    = sprintf("TIC distribution (prob=%.3f, direction=%s)",
                         prob, direction),
      subtitle = sprintf("threshold = %.2f, log2-threshold = %.2f",
                         thr, log2(thr + 1)),
      x = "log2(TIC+1)", y = "pixels")
}

#' Spatial scatter showing which pixels are kept under the current TIC
#' threshold. keep pixels are coloured, drop pixels are grey.
plot_tic_spatial <- function(pixels_df, tic_values, prob, direction = "below") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(NULL)
  thr  <- stats::quantile(tic_values, probs = prob, na.rm = TRUE)
  keep <- if (direction == "below") tic_values < thr else tic_values > thr
  df <- data.frame(
    x = pixels_df$x, y = pixels_df$y,
    group = ifelse(keep, "keep", "drop"),
    tic   = log2(tic_values + 1)
  )
  ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = group)) +
    ggplot2::geom_point(size = 0.4, alpha = 0.7) +
    ggplot2::scale_color_manual(
      values = c(keep = "steelblue", drop = "gray80")) +
    ggplot2::coord_fixed() +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = sprintf("%d kept / %d total (%.1f%%)",
                      sum(keep), length(keep), 100 * mean(keep)))
}

#' Spatial scatter coloured by K-means cluster. If highlight is non-null,
#' overrides colouring to red/grey (selected clusters = red).
plot_kmeans_spatial <- function(pixels_df, cluster_labels, highlight = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(NULL)
  df <- data.frame(
    x = pixels_df$x, y = pixels_df$y,
    cluster = as.factor(cluster_labels)
  )
  if (is.null(highlight) || length(highlight) == 0) {
    ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = cluster)) +
      ggplot2::geom_point(size = 0.4) +
      ggplot2::coord_fixed() +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = sprintf("K-means clusters (k=%d)",
                                    length(unique(cluster_labels))))
  } else {
    df$sel <- cluster_labels %in% highlight
    ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = sel)) +
      ggplot2::geom_point(size = 0.4) +
      ggplot2::scale_color_manual(
        values = c(`TRUE` = "red", `FALSE` = "gray80"),
        labels = c(`TRUE` = "tissue", `FALSE` = "background")) +
      ggplot2::coord_fixed() +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = sprintf("%d pixels in selected clusters",
                                    sum(df$sel)))
  }
}

#' Full SSC segmentation scatter (one colour per cluster class).
plot_ssc_segmentation <- function(ssc_result) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(NULL)
  coords <- as.data.frame(Cardinal::coord(ssc_result))
  df <- data.frame(
    x = coords$x, y = coords$y,
    cluster = as.factor(ssc_result$class)
  )
  ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = cluster)) +
    ggplot2::geom_point(size = 0.4) +
    ggplot2::coord_fixed() +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = "SSC segmentation",
                  subtitle = sprintf("%d pixels, %d clusters",
                                     nrow(df), length(unique(df$cluster))))
}

#' Red/grey preview for region selection. Pixels passing the cluster /
#' x-range / y-range filter are red.
plot_region_preview <- function(ssc_result, clusters, x_range = NULL, y_range = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(NULL)
  coords <- as.data.frame(Cardinal::coord(ssc_result))
  cluster_num <- as.integer(as.character(ssc_result$class))
  mask <- cluster_num %in% clusters
  if (!is.null(x_range)) mask <- mask & coords$x >= x_range[1] & coords$x <= x_range[2]
  if (!is.null(y_range)) mask <- mask & coords$y >= y_range[1] & coords$y <= y_range[2]
  df <- data.frame(x = coords$x, y = coords$y, sel = mask)
  ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = sel)) +
    ggplot2::geom_point(size = 0.4) +
    ggplot2::scale_color_manual(
      values = c(`TRUE` = "red", `FALSE` = "gray80"),
      labels = c(`TRUE` = "selected", `FALSE` = "other")) +
    ggplot2::coord_fixed() +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = sprintf("%d pixels in region", sum(mask)))
}
