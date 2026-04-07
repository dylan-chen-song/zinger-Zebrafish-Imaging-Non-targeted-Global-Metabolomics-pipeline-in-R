# =============================================================================
# app/global.R — loaded automatically by shiny::runApp() before ui/server.R
# Sets working directory to project root, loads config and all R/ libraries.
# =============================================================================

# Detect project root (the folder that holds config.yaml).
.project_root <- {
  here <- getwd()
  # If the app is launched with runApp("app"), cwd may or may not already be
  # the project root. Walk up until we find config.yaml.
  root <- here
  while (!file.exists(file.path(root, "config.yaml")) &&
         dirname(root) != root) {
    root <- dirname(root)
  }
  if (!file.exists(file.path(root, "config.yaml"))) {
    stop("Could not locate config.yaml. Run shiny::runApp('app') from the ",
         "project root, or set the working directory first.")
  }
  root
}
setwd(.project_root)
message(sprintf("[app] project root: %s", .project_root))

# Required packages for the harness. Cardinal / MetaboAnalystR are loaded
# lazily inside the functions that need them.
suppressPackageStartupMessages({
  library(shiny)
  library(yaml)
  if (requireNamespace("shinyjs", quietly = TRUE))    library(shinyjs)
  if (requireNamespace("DT", quietly = TRUE))         library(DT)
  if (requireNamespace("shinyFiles", quietly = TRUE)) library(shinyFiles)
  library(ggplot2)
})

if (!requireNamespace("shinyFiles", quietly = TRUE)) {
  warning("Package 'shinyFiles' is not installed. The server-side file ",
          "picker will be unavailable; install with ",
          "install.packages('shinyFiles').")
}

# Raise the Shiny upload size cap — imzML + ibd pairs are routinely multi-GB.
options(shiny.maxRequestSize = 20 * 1024^3)  # 20 GB per request

# Load config.
cfg <- yaml::read_yaml("config.yaml")

# Source the pure function library.
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)

# Ensure checkpoint / output directories exist.
ensure_dir(cfg$checkpoint_dir)
ensure_dir(cfg$output_dir)
ensure_dir(cfg$results_dir)

# Convenience: sample keys available to the UI dropdowns.
SAMPLE_NAMES <- names(cfg$samples)
MODE_NAMES   <- c("POS", "NEG")
REGION_NAMES <- if (is.null(cfg$regions)) "Brain" else names(cfg$regions)

message(sprintf("[app] samples: %s", paste(SAMPLE_NAMES, collapse = ",")))
message(sprintf("[app] regions: %s", paste(REGION_NAMES, collapse = ",")))

# Roots exposed to the shinyFiles server-side file picker.
# Uses cfg$data_dir by default, plus the user's home and (on Windows) drives.
.build_roots <- function() {
  r <- c()
  if (!is.null(cfg$data_dir) && dir.exists(cfg$data_dir)) {
    r <- c(r, data = cfg$data_dir)
  }
  r <- c(r, home = path.expand("~"))
  if (.Platform$OS.type == "windows") {
    drives <- paste0(LETTERS[1:26], ":/")
    drives <- drives[file.exists(drives)]
    if (length(drives)) {
      names(drives) <- sub(":/$", "", drives)
      r <- c(r, drives)
    }
  } else {
    r <- c(r, root = "/")
  }
  r
}
FILE_ROOTS <- .build_roots()
