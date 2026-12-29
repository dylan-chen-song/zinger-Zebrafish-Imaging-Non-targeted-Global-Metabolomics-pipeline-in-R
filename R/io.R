# =============================================================================
# R/io.R — imzML import
# =============================================================================

#' Read an imzML file and bin along the m/z axis.
#'
#' @param imzml_path Full path to the .imzml file.
#' @param bin_ppm    ppm bin width.
#' @param chunk_mb   Cardinal chunk size in MB (controls streaming memory).
#' @return A cast MSImagingExperiment (ready for subsetting and pixelwise ops).
import_mse <- function(imzml_path, bin_ppm = 10, chunk_mb = 50) {
  if (!file.exists(imzml_path)) {
    stop(sprintf("imzML file not found: %s", imzml_path))
  }
  options(Cardinal.chunksize = chunk_mb * 1024^2)
  Cardinal::setCardinalVerbose(TRUE)

  message(sprintf("[io] reading %s ...", basename(imzml_path)))
  mse_raw <- Cardinal::readImzML(imzml_path, memory = FALSE)
  message(sprintf("[io] raw pixels: %d", length(mse_raw)))

  message(sprintf("[io] binning at %d ppm ...", bin_ppm))
  mse <- mse_raw |>
    Cardinal::bin(res = bin_ppm, units = "ppm") |>
    methods::as("MSImagingExperiment")

  rm(mse_raw); gc()
  message(sprintf("[io] done: %d features x %d pixels", nrow(mse), ncol(mse)))
  mse
}
