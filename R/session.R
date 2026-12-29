# =============================================================================
# R/session.R — save / load / list user session parameters (timestamped yaml)
#
# One sample can be run many times; each Save writes a new file so history is
# preserved. load_latest_session() returns the most recent one.
# =============================================================================

#' Directory where session logs live for a given file_key.
session_dir <- function(output_dir, file_key) {
  d <- file.path(output_dir, file_key)
  ensure_dir(d)
  d
}

#' Build the filename for a new session log (timestamped).
session_log_filename <- function(output_dir, file_key,
                                  ts = format(Sys.time(), "%Y%m%d_%H%M%S")) {
  file.path(session_dir(output_dir, file_key),
            paste0("session_log_", ts, ".yaml"))
}

#' Write a session log yaml. Always creates a new file with a timestamp suffix.
#'
#' @param state_list plain-R list with whatever parameters you want archived
save_session_log <- function(output_dir, file_key, state_list) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    message("[session] yaml pkg missing; skipping save")
    return(invisible(NULL))
  }
  state_list$file_key <- file_key
  state_list$saved_at <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  f <- session_log_filename(output_dir, file_key)
  yaml::write_yaml(state_list, f)
  message(sprintf("[session] saved: %s", f))
  invisible(f)
}

#' List all session log files for a file_key, newest first.
list_session_logs <- function(output_dir, file_key) {
  d <- session_dir(output_dir, file_key)
  files <- list.files(d, pattern = "^session_log_.*\\.yaml$", full.names = TRUE)
  if (length(files) == 0) return(character(0))
  files[order(file.info(files)$mtime, decreasing = TRUE)]
}

#' Load the most recent session log, or NULL if none exists.
load_latest_session <- function(output_dir, file_key) {
  if (!requireNamespace("yaml", quietly = TRUE)) return(NULL)
  files <- list_session_logs(output_dir, file_key)
  if (length(files) == 0) return(NULL)
  message(sprintf("[session] loading: %s", basename(files[1])))
  yaml::read_yaml(files[1])
}

#' Load a specific session log by path.
load_session_log <- function(path) {
  if (!file.exists(path)) return(NULL)
  yaml::read_yaml(path)
}
