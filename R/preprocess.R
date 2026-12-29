# =============================================================================
# R/preprocess.R — downsampling, peak picking, filtering, background removal,
#                  and final MSE reconstruction.
# Pure functions. No global state.
# =============================================================================

#' 2D uniform grid downsampling by physical pixel coordinates.
#'
#' Works the same for POS and NEG (HANDOFF §2 rule 5).
#'
#' @param mse   an MSImagingExperiment
#' @param step  grid step in pixels
#' @return integer vector of column indices into mse
downsample_2d <- function(mse, step = 10) {
  all_coords <- Cardinal::coord(mse)
  sub_x <- seq(min(all_coords$x), max(all_coords$x), by = step)
  sub_y <- seq(min(all_coords$y), max(all_coords$y), by = step)
  idx <- which(all_coords$x %in% sub_x & all_coords$y %in% sub_y)
  message(sprintf("[preprocess] downsample 2D step=%d: %d -> %d pixels",
                  step, ncol(mse), length(idx)))
  idx
}

#' TIC normalise, then peakProcess.
peak_process <- function(mse_small, snr = 3, sample_size = 0.2, chunk_mb = 20) {
  options(Cardinal.chunksize = chunk_mb * 1024^2)
  message("[preprocess] TIC normalising ...")
  mse_norm <- Cardinal::normalize(mse_small, method = "tic")
  message(sprintf("[preprocess] peak picking (SNR=%g, sampleSize=%g) ...",
                  snr, sample_size))
  Cardinal::peakProcess(mse_norm, SNR = snr, sampleSize = sample_size)
}

#' Pull apart an MSImagingExperiment into three plain-R pieces.
#'
#' @return list(spectra_mat, features_df, pixels_df, metadata)
deconstruct <- function(mse_peaks) {
  message("[preprocess] deconstructing mse_peaks into plain pieces ...")
  features_df <- as.data.frame(Cardinal::featureData(mse_peaks))
  pixels_df   <- as.data.frame(Cardinal::pixelData(mse_peaks))
  spectra_mat <- as.matrix(Cardinal::spectra(mse_peaks))  # features x pixels
  list(
    spectra_mat = spectra_mat,
    features_df = features_df,
    pixels_df   = pixels_df,
    metadata    = Cardinal::metadata(mse_peaks)
  )
}

#' Keep the top-N features by frequency.
filter_top_features <- function(parts, n = 5000) {
  fd <- parts$features_df
  target <- min(n, nrow(fd))
  if ("freq" %in% colnames(fd)) {
    keep <- order(fd$freq, decreasing = TRUE)[seq_len(target)]
  } else {
    message("[preprocess] no 'freq' column; taking first ", target, " rows")
    keep <- seq_len(target)
  }
  parts$features_df <- fd[keep, , drop = FALSE]
  parts$spectra_mat <- parts$spectra_mat[keep, , drop = FALSE]
  message(sprintf("[preprocess] kept top %d features", target))
  parts
}

#' Background removal by TIC quantile.
#'
#' @param direction "below" keeps pixels with TIC < quantile (POS: background
#'                   is high TIC); "above" keeps TIC > quantile (NEG).
#' @return integer vector of pixel indices to keep.
remove_bg_tic <- function(spectra_mat, prob = 0.32, direction = c("below", "above")) {
  direction <- match.arg(direction)
  tic <- colSums(spectra_mat, na.rm = TRUE)
  thr <- stats::quantile(tic, probs = prob, na.rm = TRUE)
  keep <- if (direction == "below") which(tic < thr) else which(tic > thr)
  message(sprintf("[preprocess] remove_bg_tic: prob=%.3f direction=%s threshold=%.2f keep=%d/%d",
                  prob, direction, thr, length(keep), ncol(spectra_mat)))
  keep
}

#' Run K-means clustering on pixel spectra for background detection.
#'
#' @return list(cluster, k, seed, centers)
run_bg_kmeans <- function(spectra_mat, k = 8, seed = 42, iter_max = 50, nstart = 1) {
  message(sprintf("[preprocess] run_bg_kmeans k=%d seed=%d ...", k, seed))
  mat <- t(spectra_mat)  # pixels x features
  set.seed(seed)
  km <- stats::kmeans(mat, centers = k, iter.max = iter_max, nstart = nstart)
  list(cluster = km$cluster, k = k, seed = seed, centers = km$centers)
}

#' Faceted K-means plot (one panel per candidate K). Useful for picking K.
#'
#' @param spectra_mat  the cleaned matrix (features x pixels)
#' @param pixels_df    data.frame with x, y (pre-compression is OK)
#' @param k_values     integer vector of Ks to try
#' @param out_file     output PNG path
plot_kmeans_facets <- function(spectra_mat, pixels_df,
                               k_values = c(6, 8, 10),
                               out_file = NULL,
                               seed = 42) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 required")
  if (!requireNamespace("viridis", quietly = TRUE)) stop("viridis required")

  mat <- t(spectra_mat)
  df_list <- vector("list", length(k_values))
  set.seed(seed)
  for (i in seq_along(k_values)) {
    k <- k_values[i]
    message(sprintf("[preprocess] facet k=%d ...", k))
    km <- stats::kmeans(mat, centers = k, iter.max = 50, nstart = 1)
    df_list[[i]] <- data.frame(
      x = pixels_df$x, y = pixels_df$y,
      Cluster = as.factor(km$cluster),
      K_value = paste0("K = ", k)
    )
  }
  df <- do.call(rbind, df_list)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, fill = Cluster)) +
    ggplot2::geom_raster() +
    ggplot2::facet_wrap(~ K_value, ncol = length(k_values)) +
    viridis::scale_fill_viridis_d(option = "turbo", name = "Cluster") +
    ggplot2::coord_fixed() +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "gray10"),
      text            = ggplot2::element_text(color = "white"),
      strip.text      = ggplot2::element_text(color = "white", size = 14, face = "bold"),
      legend.position = "bottom"
    ) +
    ggplot2::labs(title = "K-means facet comparison")

  if (!is.null(out_file)) {
    ggplot2::ggsave(out_file, p,
                    width = 6 * length(k_values), height = 6, dpi = 150)
    message(sprintf("[preprocess] wrote %s", out_file))
  }
  invisible(p)
}

#' Background removal by K-means cluster label.
remove_bg_kmeans <- function(cluster_labels, tissue_clusters) {
  if (length(tissue_clusters) == 0) {
    stop("tissue_clusters is empty; view the K-means facet plot first and fill BG_TISSUE_CLUSTERS.")
  }
  keep <- which(cluster_labels %in% tissue_clusters)
  message(sprintf("[preprocess] remove_bg_kmeans: keep clusters %s -> %d pixels",
                  paste(tissue_clusters, collapse = ","), length(keep)))
  keep
}

#' Reconstruct an MSImagingExperiment from plain parts after cleaning.
#'
#' @param spectra_mat  features x pixels (already subset / log-transformed)
#' @param features_df  matching row count, must contain an mz column
#' @param pixels_df    matching column count, with x/y
#' @param metadata     metadata slot to carry over (optional)
reconstruct_mse <- function(spectra_mat, features_df, pixels_df, metadata = list()) {
  col_names <- colnames(features_df)
  mz_col <- grep("mz", col_names, ignore.case = TRUE, value = TRUE)[1]
  raw_mz <- if (is.na(mz_col)) features_df[, 1] else features_df[[mz_col]]

  ord <- order(raw_mz)
  sorted_mz       <- raw_mz[ord]
  sorted_spectra  <- spectra_mat[ord, , drop = FALSE]
  sorted_features <- features_df[ord, , drop = FALSE]

  fd <- Cardinal::MassDataFrame(mz = sorted_mz)
  if ("freq" %in% col_names) fd$freq <- sorted_features$freq

  mse_final <- Cardinal::MSImagingExperiment(
    S4Vectors::SimpleList(intensity = sorted_spectra),
    featureData = fd,
    pixelData   = pixels_df,
    metadata    = metadata
  )
  colnames(mse_final) <- paste0("p", seq_len(ncol(mse_final)))
  mse_final
}

#' Full "clean" step: compress coords -> background removal -> log2 -> rebuild.
#'
#' Dispatches between TIC and K-means strategies with a common output contract:
#' returns list(mse_final, keep_pixel_idx, bg_info)
clean_and_rebuild <- function(parts, bg, checkpoint_dir = NULL, key = NULL) {
  parts$pixels_df <- compress_coords(parts$pixels_df)

  bg_info <- list(method = bg$method)

  if (bg$method == "tic") {
    keep <- remove_bg_tic(parts$spectra_mat,
                          prob = bg$prob, direction = bg$direction)
    bg_info$prob <- bg$prob
    bg_info$direction <- bg$direction

  } else if (bg$method == "kmeans") {
    km <- run_bg_kmeans(parts$spectra_mat, k = bg$k, seed = bg$seed)
    bg_info$k <- bg$k
    bg_info$seed <- bg$seed

    if (!is.null(checkpoint_dir) && !is.null(key)) {
      out_png <- file.path(checkpoint_dir,
                           sprintf("%s_kmeans_k%d.png", key, bg$k))
      tryCatch({
        if (requireNamespace("ggplot2", quietly = TRUE) &&
            requireNamespace("viridis", quietly = TRUE)) {
          df <- data.frame(
            x = parts$pixels_df$x, y = parts$pixels_df$y,
            Cluster = as.factor(km$cluster)
          )
          p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, fill = Cluster)) +
            ggplot2::geom_raster() +
            viridis::scale_fill_viridis_d(option = "turbo") +
            ggplot2::coord_fixed() + ggplot2::theme_void() +
            ggplot2::labs(title = sprintf("%s K-means k=%d", key, bg$k))
          ggplot2::ggsave(out_png, p, width = 10, height = 6, dpi = 150)
          message(sprintf("[preprocess] K-means preview: %s", out_png))
        }
      }, error = function(e) message("[preprocess] plot failed: ", e$message))
    }

    if (length(bg$tissue_clusters) == 0) {
      stop("K-means figure generated. Please inspect ",
           key, "_kmeans_k", bg$k, ".png and fill BG_TISSUE_CLUSTERS in 00_run.R, then rerun.")
    }
    keep <- remove_bg_kmeans(km$cluster, bg$tissue_clusters)
    bg_info$tissue_clusters <- bg$tissue_clusters
  } else {
    stop("Unknown bg method: ", bg$method)
  }

  spectra_clean <- parts$spectra_mat[, keep, drop = FALSE]
  pixels_clean  <- parts$pixels_df[keep, , drop = FALSE]

  spectra_clean[is.na(spectra_clean)] <- 0
  spectra_log <- log2(spectra_clean + 1)

  mse_final <- reconstruct_mse(spectra_log, parts$features_df, pixels_clean,
                               metadata = parts$metadata)

  list(mse_final      = mse_final,
       keep_pixel_idx = keep,
       bg_info        = bg_info)
}
