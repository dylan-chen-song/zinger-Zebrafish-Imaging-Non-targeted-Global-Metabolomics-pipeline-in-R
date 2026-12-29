# =============================================================================
# R/status.R — Phase A completion scanning for the Phase B overview panel
# =============================================================================

#' Scan the results directory to determine which sample x mode x region
#' Phase A runs have produced a mean_spectrum CSV.
#'
#' @return data.frame with columns: sample, mode, region, key, done, file
scan_phase_a_status <- function(cfg, samples = NULL, regions = NULL) {
  if (is.null(samples)) samples <- names(cfg$samples)
  modes   <- c("POS", "NEG")
  if (is.null(regions))
    regions <- if (is.null(cfg$regions)) "Brain" else names(cfg$regions)

  rows <- list()
  for (s in samples) {
    for (m in modes) {
      key <- paste0(s, "_", m)
      for (r in regions) {
        f <- file.path(cfg$results_dir, m,
                       sprintf("%s_%s_mean_spectrum.csv", key, r))
        rows[[length(rows) + 1]] <- data.frame(
          sample = s, mode = m, region = r, key = key,
          done = file.exists(f), file = f,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  do.call(rbind, rows)
}

#' Pivot the status data.frame into a wide sample x mode matrix for display.
status_wide <- function(status_df, region = NULL) {
  if (!is.null(region)) status_df <- status_df[status_df$region == region, ]
  samples <- unique(status_df$sample)
  modes   <- c("POS", "NEG")
  mat <- matrix("", nrow = length(samples), ncol = length(modes),
                dimnames = list(samples, modes))
  for (i in seq_len(nrow(status_df))) {
    row <- status_df[i, ]
    mat[row$sample, row$mode] <- if (row$done) "OK" else "missing"
  }
  as.data.frame(mat)
}

#' Check whether a single comparison can run for a given mode / region.
check_comparison_ready <- function(cfg, comp, mode, region) {
  f_ctrl <- file.path(cfg$results_dir, mode,
                      sprintf("%s_%s_%s_mean_spectrum.csv", comp$ctrl,  mode, region))
  f_treat <- file.path(cfg$results_dir, mode,
                       sprintf("%s_%s_%s_mean_spectrum.csv", comp$treat, mode, region))
  list(
    ctrl_file  = f_ctrl,
    treat_file = f_treat,
    ready      = file.exists(f_ctrl) && file.exists(f_treat),
    missing    = c(if (!file.exists(f_ctrl))  comp$ctrl,
                   if (!file.exists(f_treat)) comp$treat)
  )
}

#' Enumerate all comparisons × modes × regions and flag readiness.
enumerate_comparisons_status <- function(cfg) {
  regions <- if (is.null(cfg$regions)) "Brain" else names(cfg$regions)
  rows <- list()
  for (comp in cfg$comparisons) {
    for (mode in c("POS", "NEG")) {
      for (region in regions) {
        chk <- check_comparison_ready(cfg, comp, mode, region)
        rows[[length(rows) + 1]] <- data.frame(
          comparison = paste0(comp$treat, "_vs_", comp$ctrl),
          mode   = mode,
          region = region,
          ready  = chk$ready,
          missing_samples = paste(chk$missing, collapse = ","),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  do.call(rbind, rows)
}
