# =============================================================================
# R/clustering.R — Spatial Shrunken Centroids clustering on mse_final
# =============================================================================

#' Run spatialShrunkenCentroids on a prepared MSE.
run_ssc <- function(mse_final, k = 20, r = 2, s = 1, weights = "gaussian") {
  message(sprintf("[ssc] k=%d r=%d s=%g weights=%s", k, r, s, weights))
  Cardinal::spatialShrunkenCentroids(
    mse_final, r = r, k = k, s = s, weights = weights
  )
}

#' Save the SSC object, a PNG segmentation image, and a topFeatures CSV.
#'
#' @param ssc_result   output of run_ssc
#' @param key          e.g. "EXAMPLE_A_POS"
#' @param k            the same k that was used (needed to pick the model)
#' @param out_dir      directory to write into
#' @param bg_tag       short string describing the bg method (for file naming)
#' @param top_n        number of top features to dump
export_ssc_results <- function(ssc_result, key, k, out_dir,
                               bg_tag = "", top_n = 1000) {
  ensure_dir(out_dir)
  date_tag <- format(Sys.Date(), "%Y%m%d")
  base <- sprintf("SSC_%s_k%d_%s_%s", key, k, bg_tag, date_tag)

  rds_file <- safe_path(file.path(out_dir, paste0(base, ".rds")))
  png_file <- safe_path(file.path(out_dir, paste0(base, ".png")))
  csv_file <- safe_path(file.path(out_dir, paste0(base, "_TopFeatures.csv")))

  saveRDS(ssc_result, rds_file)
  message(sprintf("[ssc] saved %s", basename(rds_file)))

  tryCatch({
    grDevices::png(filename = png_file, width = 3000, height = 2000, res = 300)
    print(Cardinal::image(ssc_result,
                          model = list(k = k),
                          main  = sprintf("Spatial Segmentation (%s, k=%d)", key, k)))
    grDevices::dev.off()
    message(sprintf("[ssc] wrote %s", basename(png_file)))
  }, error = function(e) {
    message("[ssc] image() failed: ", e$message)
    try(grDevices::dev.off(), silent = TRUE)
  })

  tryCatch({
    top <- Cardinal::topFeatures(ssc_result, model = list(k = k), n = top_n)
    utils::write.csv(as.data.frame(top), csv_file, row.names = FALSE)
    message(sprintf("[ssc] wrote %s", basename(csv_file)))
  }, error = function(e) {
    message("[ssc] topFeatures failed: ", e$message)
  })

  list(rds = rds_file, png = png_file, csv = csv_file)
}
