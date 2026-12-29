# =============================================================================
# download_test_data.R
# Fetch test MSI data for the ZINGER pipeline.
#
# Usage (from the repo root, in R):
#   source("scripts/download_test_data.R")
#
#   # Rung 0 — tiny bundled example (no network after package install)
#   p <- zinger_rung0_cardinalio()
#   print(p)
#
#   # Rung 1/2 — download all imzML+ibd from a MetaboLights study
#   zinger_rung1_metabolights("MTBLSxxxx")
#
# Notes:
#   - Destination defaults to cfg$data_dir from config.yaml. Override with
#     dest = "some/path".
#   - You must pick the MetaboLights study ID yourself from
#     https://www.ebi.ac.uk/metabolights/  (search: imaging Danio).
#   - Files are large (100s MB to multi-GB). Run this on a good connection.
# =============================================================================

.zinger_default_dest <- function() {
  cfg_path <- "config.yaml"
  if (!file.exists(cfg_path)) {
    stop("config.yaml not found; run this from the repo root, or pass dest=.")
  }
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("Package 'yaml' is required. install.packages('yaml').")
  }
  cfg <- yaml::read_yaml(cfg_path)
  dest <- cfg$data_dir
  if (is.null(dest) || !nzchar(dest)) {
    stop("cfg$data_dir is empty in config.yaml; pass dest= explicitly.")
  }
  dest
}

# -------- Rung 0: CardinalIO / CardinalWorkflows bundled example ------------
zinger_rung0_cardinalio <- function() {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  for (pkg in c("CardinalIO", "CardinalWorkflows")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      message("Installing ", pkg, " from Bioconductor...")
      BiocManager::install(pkg, update = FALSE, ask = FALSE)
    }
  }
  # CardinalIO ships example imzML files inside its extdata directory.
  ex_dir <- system.file("extdata", package = "CardinalIO")
  files  <- list.files(ex_dir, pattern = "\\.imzML$", full.names = TRUE,
                       ignore.case = TRUE)
  if (length(files) == 0) {
    warning("No bundled .imzML files found in CardinalIO extdata. ",
            "Check CardinalWorkflows instead.")
    return(invisible(character(0)))
  }
  message("CardinalIO example imzML files:")
  for (f in files) message("  ", f)
  invisible(files)
}

# -------- Rung 1/2: MetaboLights study downloader ---------------------------
# MetaboLights exposes every public study at a stable FTP location:
#   ftp://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/<STUDY_ID>/
# We list that directory and pull every file ending in .imzML / .ibd.
zinger_rung1_metabolights <- function(study_id,
                                      dest = NULL,
                                      overwrite = FALSE) {
  if (!is.character(study_id) || length(study_id) != 1 || !nzchar(study_id)) {
    stop("study_id must be a single non-empty string, e.g. 'MTBLS415'.")
  }
  if (is.null(dest)) dest <- .zinger_default_dest()
  out_dir <- file.path(dest, study_id)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  base <- sprintf(
    "https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/%s/",
    study_id
  )
  message("Listing ", base)

  # Read the HTTPS directory index (EBI serves Apache autoindex HTML).
  tmp <- tempfile(fileext = ".html")
  tryCatch(
    utils::download.file(base, tmp, quiet = TRUE, mode = "wb"),
    error = function(e) stop("Could not reach ", base, ": ", conditionMessage(e))
  )
  html <- readLines(tmp, warn = FALSE)
  unlink(tmp)

  # Parse filenames from href="..." entries; keep only imzML + ibd.
  hrefs <- regmatches(html, gregexpr('href="[^"]+"', html))
  hrefs <- unlist(hrefs, use.names = FALSE)
  hrefs <- sub('^href="', "", sub('"$', "", hrefs))
  keep  <- grepl("\\.(imzML|ibd)$", hrefs, ignore.case = TRUE)
  files <- unique(hrefs[keep])
  if (length(files) == 0) {
    stop("No .imzML / .ibd files found in ", base,
         ". This study may not contain MSI data; pick another.")
  }

  message("Found ", length(files), " MSI file(s). Downloading to ", out_dir)
  for (f in files) {
    url     <- paste0(base, f)
    target  <- file.path(out_dir, basename(f))
    if (file.exists(target) && !overwrite) {
      message("  [skip] ", basename(f), " (exists)")
      next
    }
    message("  [get ] ", basename(f))
    utils::download.file(url, target, mode = "wb", quiet = FALSE)
  }
  message("Done. Point config.yaml data_dir (or the Shiny file picker) at:")
  message("  ", normalizePath(out_dir, mustWork = FALSE))
  invisible(out_dir)
}
