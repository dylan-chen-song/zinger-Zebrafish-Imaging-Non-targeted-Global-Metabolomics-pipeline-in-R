# =============================================================================
# R/artifact.R — 4-layer artifact annotation on logFC tables
#
# Layers:
#   1. detection_type    : both / ctrl_only / treat_only
#   2. signal_quality    : reliable / suspect  (suspect = single-side & low raw)
#   3. is_comb_artifact  : evenly-spaced comb sequence among suspects
#   4. final_decision    : keep / keep_low / remove
# =============================================================================

#' Layer 1 — classify detection type from raw intensities.
classify_detection <- function(df) {
  ifelse(df$matched == TRUE, "both",
  ifelse(df$ctrl_raw > 0 & df$treat_raw == 0, "ctrl_only",
  ifelse(df$ctrl_raw == 0 & df$treat_raw > 0, "treat_only", "none")))
}

#' Layer 3 — mark comb-artifact runs on a sorted m/z vector.
#'
#' For each candidate gap in gap_candidates, find runs of consecutive diffs
#' matching within gap_tolerance and at least min_consecutive in length.
detect_comb_sequence <- function(mz_sorted,
                                 gap_candidates = c(0.006, 0.012, 0.024),
                                 gap_tolerance  = 0.002,
                                 min_consecutive = 5) {
  n <- length(mz_sorted)
  if (n < min_consecutive) return(rep(FALSE, n))
  gaps <- diff(mz_sorted)
  is_artifact <- rep(FALSE, n)

  for (exp_gap in gap_candidates) {
    is_match <- abs(gaps - exp_gap) < gap_tolerance
    i <- 1L
    while (i <= length(is_match)) {
      if (is_match[i]) {
        run_length <- 1L
        while (i + run_length <= length(is_match) && is_match[i + run_length]) {
          run_length <- run_length + 1L
        }
        if (run_length >= min_consecutive - 1L) {
          is_artifact[i:(i + run_length)] <- TRUE
        }
        i <- i + run_length + 1L
      } else {
        i <- i + 1L
      }
    }
  }
  is_artifact
}

#' Apply the full 4-layer annotation to a logFC data.frame.
#'
#' @return the same df with new columns: detection_type, signal_quality,
#'         is_comb_artifact, final_decision.
annotate_artifacts <- function(df,
                               raw_threshold   = 20,
                               gap_candidates  = c(0.006, 0.012, 0.024),
                               gap_tolerance   = 0.002,
                               min_consecutive = 5) {
  df$detection_type <- classify_detection(df)

  df$signal_quality <- ifelse(
    df$detection_type == "both", "reliable",
    ifelse(df$detection_type == "ctrl_only"  & df$ctrl_raw  > raw_threshold, "reliable",
    ifelse(df$detection_type == "treat_only" & df$treat_raw > raw_threshold, "reliable",
           "suspect")))

  df_suspect <- df[df$signal_quality == "suspect", ]
  df_suspect <- df_suspect[order(df_suspect$mz), ]

  if (nrow(df_suspect) > 0) {
    is_comb <- detect_comb_sequence(
      df_suspect$mz,
      gap_candidates  = gap_candidates,
      gap_tolerance   = gap_tolerance,
      min_consecutive = min_consecutive
    )
    artifact_mz <- df_suspect$mz[is_comb]
  } else {
    artifact_mz <- numeric(0)
  }

  df$is_comb_artifact <- df$mz %in% artifact_mz
  df$final_decision <- ifelse(df$signal_quality == "reliable", "keep",
                       ifelse(df$signal_quality == "suspect" & !df$is_comb_artifact, "keep_low",
                       ifelse(df$signal_quality == "suspect" &  df$is_comb_artifact, "remove", "keep")))
  df
}

#' Return the three tier subsets expected downstream.
split_tiers <- function(df_annotated) {
  list(
    annotated = df_annotated,
    strict    = df_annotated[df_annotated$final_decision == "keep", ],
    relaxed   = df_annotated[df_annotated$final_decision != "remove", ]
  )
}

#' Format a tier for MetaboAnalyst mummichog input.
#'
#' @param tier_df      one of strict / relaxed / annotated
#' @param threshold    abs(logFC) threshold
#' @param direction    "ALL" | "UP" | "DOWN"
#' @return data.frame with columns m.z, t.score (already sorted)
format_metaboanalyst <- function(tier_df, threshold = 1,
                                 direction = c("ALL", "UP", "DOWN")) {
  direction <- match.arg(direction)
  if (direction == "ALL") {
    sub <- tier_df[abs(tier_df$logFC) > threshold, c("mz", "logFC")]
    sub <- sub[order(-abs(sub$logFC)), ]
  } else if (direction == "UP") {
    sub <- tier_df[tier_df$logFC > threshold, c("mz", "logFC")]
    sub$logFC <- abs(sub$logFC)
    sub <- sub[order(-sub$logFC), ]
  } else {
    sub <- tier_df[tier_df$logFC < -threshold, c("mz", "logFC")]
    sub$logFC <- abs(sub$logFC)
    sub <- sub[order(-sub$logFC), ]
  }
  colnames(sub) <- c("m.z", "t.score")
  sub
}

#' Annotate + write all five CSVs for one logFC file.
#'
#' Output files next to the input:
#'   {base}_ANNOTATED.csv
#'   {base}_STRICT.csv
#'   {base}_RELAXED.csv
#'   {base}_STRICT_filtered_abslogFC_{threshold}.csv             (ALL)
#'   {base}_STRICT_filtered_abslogFC_{threshold}_UP.csv
#'   {base}_STRICT_filtered_abslogFC_{threshold}_DOWN.csv
process_logfc_file <- function(logfc_file, out_dir,
                               raw_threshold   = 20,
                               gap_candidates  = c(0.006, 0.012, 0.024),
                               gap_tolerance   = 0.002,
                               min_consecutive = 5,
                               fc_threshold    = 1) {
  df <- utils::read.csv(logfc_file)
  if (!"logFC" %in% colnames(df)) {
    message("[artifact] skipping (no logFC column): ", basename(logfc_file))
    return(invisible(NULL))
  }

  base <- sub("_logFC\\.csv$", "", basename(logfc_file))
  ensure_dir(out_dir)

  df_ann <- annotate_artifacts(df,
                               raw_threshold   = raw_threshold,
                               gap_candidates  = gap_candidates,
                               gap_tolerance   = gap_tolerance,
                               min_consecutive = min_consecutive)
  tiers <- split_tiers(df_ann)

  utils::write.csv(tiers$annotated, file.path(out_dir, paste0(base, "_ANNOTATED.csv")), row.names = FALSE)
  utils::write.csv(tiers$strict,    file.path(out_dir, paste0(base, "_STRICT.csv")),    row.names = FALSE)
  utils::write.csv(tiers$relaxed,   file.path(out_dir, paste0(base, "_RELAXED.csv")),   row.names = FALSE)

  for (dir in c("ALL", "UP", "DOWN")) {
    ma <- format_metaboanalyst(tiers$strict, threshold = fc_threshold, direction = dir)
    suffix <- if (dir == "ALL") "" else paste0("_", dir)
    f <- file.path(out_dir,
                   sprintf("%s_STRICT_filtered_abslogFC_%g%s.csv",
                           base, fc_threshold, suffix))
    utils::write.csv(ma, f, row.names = FALSE)
  }

  message(sprintf("[artifact] %s: raw=%d strict=%d relaxed=%d",
                  base, nrow(df_ann), nrow(tiers$strict), nrow(tiers$relaxed)))
  invisible(tiers)
}
