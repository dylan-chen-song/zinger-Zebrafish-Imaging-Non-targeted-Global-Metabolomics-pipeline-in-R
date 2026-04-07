# =============================================================================
# R/guidance.R — guidance text blocks shown inside the Shiny UI
# One central place so we do not scatter strings through server code.
# =============================================================================

GUIDANCE <- list(

  intro = "Zebrafish MSI Pipeline.
Pick a sample and a mode in the sidebar, then run the Phase A steps one by one.
Each step has a Run button and a short description of what it does.
Long steps show a progress bar; do not close the window while a step is running.
If you want to work on files that are not listed in config.yaml, go to the
Upload tab first, drop the .imzML + .ibd pairs, assign samples / groups and
click Register.",

  upload = "Files & Groups  (zero-copy)
Pick imzML files from the machine that runs Shiny. Only the absolute path
is sent back — nothing is uploaded, nothing is copied. Cardinal reads the
file in place, so multi-GB MSI datasets are fine.

Requirements:
  - The .imzML file and its paired .ibd file must share the same base name
    and sit in the same directory (Cardinal pairs them by extension).
  - The files must be visible to the R session running Shiny (i.e. on the
    same machine, or a mounted share).

Two ways to add files:
  1. Browse files — server-side file picker (shinyFiles). Navigate to your
     data folder and tick one or more .imzML files.
  2. Paste an absolute path into the text box and click Add. Useful if the
     file is outside the default roots.

After adding, each .imzML becomes one row with:
  - detected mode (POS / NEG, guessed from the filename)
  - editable sample name
  - editable group label
Click Register samples to activate the registry; the sidebar sample dropdown
switches to your picked samples. Step 1 will then read from the registered
path instead of config.yaml.

Click Generate comparisons from groups to auto-build pairwise comparisons
(first registered group is treated as the control).

Clear list resets everything back to config.yaml.",

  s1 = "Step 1 - Import & bin
Reads the imzML file and bins along the m/z axis at the configured ppm.
This step only depends on the selected sample/mode. Run once per sample.
If you close this session the mse object in memory is lost; you will have
to rerun Steps 1-2 (they cannot be loaded from disk because of the matter
back-end).",

  s2 = "Step 2 - Downsample + peak pick
2D uniform grid downsample + TIC normalise + peakProcess.
grid_step controls how aggressively you subsample spatially. A larger value
uses less memory but gives coarser cluster maps later.
The output mse_peaks lives in memory only.",

  s3 = "Step 3 - Top feature filter
Breaks mse_peaks into plain R pieces (features / pixels / spectra matrix)
and keeps only the top N features by detection frequency. From here on,
checkpoints are fully independent of the matter back-end.",

  s4 = "Step 4 - Background removal  (interactive)
Two strategies:
- TIC threshold: drag the slider; left panel is the histogram with your
  threshold, right panel is the spatial heat-map of kept (blue) vs dropped
  (grey) pixels. Use direction=below for POS (background has high TIC) and
  direction=above for NEG (background has low TIC).
- K-means: pick a K, click Run preview. The spatial plot colours each
  pixel by cluster. Tick the cluster numbers that correspond to actual
  tissue; the preview highlights them in red.
Click Apply & Save only when the preview looks right.",

  s5 = "Step 5 - SSC clustering  (rerun-capable)
Runs spatialShrunkenCentroids on the cleaned mse_final. If the segmentation
is not useful, change k/s and click Rerun SSC; Steps 1-4 stay intact.
Rerunning invalidates any saved regions for this file_key.",

  s6 = "Step 6 - Region extraction  (interactive)
Click cluster numbers on the segmentation image to pick the ones belonging
to your region of interest. Optionally constrain x or y range with the
sliders. The red overlay updates live. Give the region a name (e.g. Brain)
and click Save Region to:
  - extract the pixels back to the full mse
  - write the mean spectrum CSV
  - store the region definition in the session log
For NEG mode, if the matching POS region has been saved before, you can
reuse its coordinates directly instead of redoing the clustering.",

  phaseB = "Phase B - Cross-sample comparison
Runs once all Phase A results exist. The status grid at the top shows which
sample x mode x region combinations are ready. Each comparison
(M2 vs CTR / T1 vs M2 / S4 vs M2) is run independently, followed by
artifact filtering and mummichog pathway enrichment.
You can skip missing comparisons and only run the ready ones.",

  session = "Session history
Every time you click Apply / Save inside a step, a timestamped yaml is
written under output/{FILE_KEY}/session_log_YYYYMMDD_HHMMSS.yaml.
You can load any historical session to restore the UI state, or let the
app auto-load the most recent one when you pick a sample/mode."
)

#' Return a guidance block by key, or an empty string if not found.
guidance_text <- function(key) {
  if (is.null(GUIDANCE[[key]])) return("")
  GUIDANCE[[key]]
}
