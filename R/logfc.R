# =============================================================================
# R/logfc.R — cross-sample log2 fold-change from mean-spectrum CSVs
# =============================================================================

#' Locate the mean-spectrum CSV for a given sample / mode / region.
#'
#' Expected layout (written by scripts/06):
#'   {results_dir}/{mode}/{sample}_{mode}_{region}_mean_spectrum.csv
read_mean_spectrum <- function(sample, mode, region, results_dir) {
  f <- file.path(results_dir, mode,
                 sprintf("%s_%s_%s_mean_spectrum.csv", sample, mode, region))
  if (!file.exists(f)) stop("Mean spectrum not found: ", f)
  df <- utils::read.csv(f)
  colnames(df)[1:2] <- c("mz", "intensity")
  df
}

#' ppm-tolerant nearest-neighbour matching.
#'
#' For each value in mz1, return the index of the closest mz2 value if within
#' ppm_tol, else NA.
match_mz_ppm <- function(mz1, mz2, ppm_tol = 10) {
  sapply(mz1, function(m) {
    ppm_diff <- abs(mz2 - m) / m * 1e6
    best <- which.min(ppm_diff)
    if (length(best) == 0) return(NA_integer_)
    if (ppm_diff[best] <= ppm_tol) best else NA_integer_
  })
}

#' Compute logFC between two mean-spectrum data.frames.
#'
#' @return data.frame with mz, ctrl_raw, treat_raw, ctrl_norm, treat_norm,
#'         matched, logFC, regulation
compute_logfc <- function(ctrl, treat, treat_name = "TREAT",
                          pseudo = 1, ppm_tol = 10, target_tic = 1e8,
                          fc_threshold = 1) {
  ctrl$intensity_norm  <- ctrl$intensity  / sum(ctrl$intensity)  * target_tic
  treat$intensity_norm <- treat$intensity / sum(treat$intensity) * target_tic

  match_idx <- match_mz_ppm(ctrl$mz, treat$mz, ppm_tol = ppm_tol)

  df <- data.frame(
    mz         = ctrl$mz,
    ctrl_raw   = ctrl$intensity,
    treat_raw  = ifelse(is.na(match_idx), 0, treat$intensity[match_idx]),
    ctrl_norm  = ctrl$intensity_norm,
    treat_norm = ifelse(is.na(match_idx), 0, treat$intensity_norm[match_idx]),
    matched    = !is.na(match_idx)
  )

  matched_treat_idx <- unique(match_idx[!is.na(match_idx)])
  treat_unmatched <- treat[-matched_treat_idx, , drop = FALSE]
  if (nrow(treat_unmatched) > 0) {
    df <- rbind(df, data.frame(
      mz         = treat_unmatched$mz,
      ctrl_raw   = 0,
      treat_raw  = treat_unmatched$intensity,
      ctrl_norm  = 0,
      treat_norm = treat_unmatched$intensity_norm,
      matched    = FALSE
    ))
  }

  df$logFC <- log2((df$treat_norm + pseudo) / (df$ctrl_norm + pseudo))
  df$regulation <- ifelse(df$logFC >  fc_threshold, paste0(treat_name, "_up"),
                   ifelse(df$logFC < -fc_threshold, paste0(treat_name, "_down"), "NS"))
  df[order(-abs(df$logFC)), ]
}

#' Write a logFC data.frame to CSV.
write_logfc <- function(df, tag, out_dir) {
  ensure_dir(out_dir)
  f <- file.path(out_dir, paste0(tag, "_logFC.csv"))
  utils::write.csv(df, f, row.names = FALSE)
  message(sprintf("[logfc] wrote %s (%d rows)", f, nrow(df)))
  invisible(f)
}
