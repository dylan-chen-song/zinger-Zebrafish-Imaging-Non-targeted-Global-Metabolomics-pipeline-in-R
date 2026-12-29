# =============================================================================
# R/utils.R — basic infrastructure
#   safe_path, checkpoint I/O, compress_coords, ensure_dir
# Pure functions. No side effects on globals.
# =============================================================================

#' Return a non-colliding path by appending (1), (2), ... before the extension.
safe_path <- function(path) {
  new_path <- path
  i <- 0L
  while (file.exists(new_path)) {
    i <- i + 1L
    new_path <- sub("(\\.[^.]+)$", paste0("(", i, ")\\1"), path)
  }
  new_path
}

#' mkdir -p; returns the path invisibly.
ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

#' Build a checkpoint filename: {dir}/{key}_{stage}.rds
checkpoint_file <- function(dir, key, stage) {
  ensure_dir(dir)
  file.path(dir, sprintf("%s_%s.rds", key, stage))
}

#' Save a checkpoint. obj is an arbitrary R object.
save_checkpoint <- function(dir, key, stage, obj) {
  f <- checkpoint_file(dir, key, stage)
  saveRDS(obj, f)
  message(sprintf("[checkpoint] saved: %s", basename(f)))
  invisible(f)
}

#' Load a checkpoint, or NULL if missing.
load_checkpoint <- function(dir, key, stage) {
  f <- checkpoint_file(dir, key, stage)
  if (!file.exists(f)) return(NULL)
  message(sprintf("[checkpoint] loading: %s", basename(f)))
  readRDS(f)
}

#' Record a lightweight meta checkpoint (no heavy mse object).
save_meta_checkpoint <- function(dir, key, stage, info = list()) {
  info$timestamp <- Sys.time()
  save_checkpoint(dir, key, stage, info)
}

#' Compress physical coordinates to integer grid indices.
#' Uses the minimum positive step in x as the unit for both axes.
#' Input:  data.frame-like with $x and $y (numeric)
#' Output: same data.frame with $x and $y replaced by integers starting at 1.
compress_coords <- function(pixels_df) {
  x_vals  <- pixels_df$x
  x_diffs <- diff(sort(unique(x_vals)))
  x_step  <- if (length(x_diffs) > 0) min(x_diffs[x_diffs > 0]) else 1
  if (length(x_step) == 0 || is.na(x_step) || x_step < 1) x_step <- 1
  pixels_df$x <- as.integer((pixels_df$x - min(pixels_df$x)) / x_step + 1)
  pixels_df$y <- as.integer((pixels_df$y - min(pixels_df$y)) / x_step + 1)
  pixels_df
}
