# Zebrafish MSI — Non-targeted Global Metabolomics Pipeline (R)

Interactive R pipeline for processing zebrafish Mass Spectrometry Imaging
(MSI) `.imzML` data. Covers the full path from raw file to pathway
enrichment, with an interactive Shiny harness for the steps that need a
human in the loop (background removal, clustering, region extraction).

---

## What it does

**Phase A — per-sample processing (Steps 1–6)**

1. **Import & bin** — read `.imzML` with Cardinal, bin along m/z at configurable ppm.
2. **Downsample & peak pick** — 2D uniform grid downsample (memory-friendly) + TIC normalise + `peakProcess`.
3. **Top feature filter** — keep the top-N most frequent peaks and convert to plain R matrices (independent of the `matter` back-end).
4. **Background removal (interactive)** — either TIC-quantile with a live histogram + spatial preview, or K-means with a cluster picker and red/grey tissue overlay.
5. **SSC clustering (rerun-capable)** — `spatialShrunkenCentroids` on the cleaned MSE; tune `k / s / r` and rerun without touching Steps 1–4.
6. **Region extraction (interactive)** — tick cluster numbers, optionally constrain x/y range, preview the selection live, then save the mean-spectrum CSV. For NEG mode you can reuse the matching POS coordinates.

**Phase B — cross-sample (Steps 7–9)**

7. **logFC** — cross-sample log2 fold-change from mean-spectrum CSVs with ppm-tolerant m/z matching.
8. **Artifact filter** — 4-layer annotation (detection_type / signal_quality / comb-artifact / final_decision) and MetaboAnalyst-ready output.
9. **Mummichog** — pathway enrichment via MetaboAnalystR (e.g. `dre_kegg`).

A status panel shows which `sample × mode × region` combinations are ready so you can run whichever comparisons already have their inputs.

---

## Repository layout

```
.
├── 00_run.R               # 3-line launcher: shiny::runApp("app")
├── config.yaml            # paths, sample registry, hyperparameters
├── app/
│   ├── global.R           # loads cfg + R/ + libs
│   ├── ui.R               # sidebar + tabs for steps 1–6, Phase B, Sessions
│   └── server.R           # reactive state, step observers, session I/O
├── R/                     # pure function library (no global state)
│   ├── utils.R            # safe_path, checkpoints, compress_coords
│   ├── io.R               # import_mse (readImzML + bin)
│   ├── preprocess.R       # downsample / peaks / filter / bg removal / rebuild
│   ├── clustering.R       # run_ssc, export_ssc_results
│   ├── region.R           # select → backtrack → expand → match → mean spectrum
│   ├── logfc.R            # read_mean_spectrum, match_mz_ppm, compute_logfc
│   ├── artifact.R         # 4-layer artifact annotation
│   ├── mummichog.R        # enumerate_jobs, run_mummichog
│   ├── session.R          # timestamped yaml session logs
│   ├── status.R           # Phase A/B readiness scanning
│   ├── guidance.R         # in-app guidance text
│   └── shiny_plots.R      # TIC / K-means / SSC / region preview plots
├── scripts/               # thin dispatchers (01–09)
└── original code source/  # historical reference scripts
```

---

## Requirements

- **R** ≥ 4.3
- **Bioconductor**: `Cardinal`
- **CRAN**: `shiny`, `yaml`, `ggplot2`, `viridis`, `shinyjs`, `shinyFiles`
- **Phase B only**: `MetaboAnalystR`

Install:

```r
install.packages(c("shiny", "yaml", "ggplot2", "viridis", "shinyjs", "shinyFiles"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("Cardinal")
# MetaboAnalystR (for Step 9):
# BiocManager::install(c("impute","pcaMethods","globaltest","GlobalAncova",
#                        "Rgraphviz","preprocessCore","genefilter","sva",
#                        "limma","KEGGgraph","siggenes","BiocParallel",
#                        "MSnbase","multtest","RBGL","edgeR","fgsea",
#                        "devtools","crmn","httr","qs"))
# devtools::install_github("xia-lab/MetaboAnalystR", build = TRUE)
```

---

## Configuration (`config.yaml`)

Only static things live in YAML — paths, sample registry, algorithm
hyperparameters. All runtime decisions are made inside the Shiny UI.

```yaml
data_dir:       "G:/FISH_IMZML"
output_dir:     "G:/MSI_Analysis_Results"
checkpoint_dir: "G:/MSI_Analysis_Results/checkpoints"
results_dir:    "G:/MSI_Analysis_Results/FINAL_RESULTS"

samples:
  CTR: { POS: "20251018_CTR_1_POS_..._CLMC_1.imzml",
         NEG: "20251018_CTR_1_NEG_..._CLMC_1.imzml" }
  M2:  { POS: "...", NEG: "..." }
  # ...

bin_ppm: 10
grid_step: 10
peak_snr: 3
peak_sample_size: 0.2
top_features: 5000

comparisons:
  - { ctrl: "CTR", treat: "M2" }
  - { ctrl: "M2",  treat: "T1" }
  - { ctrl: "M2",  treat: "S4" }
```

Edit `data_dir`, the `samples:` block, and `comparisons:` to match your
own dataset.

---

## Running the app

From the project root, in R:

```r
source("00_run.R")
# or equivalently:
shiny::runApp("app", launch.browser = TRUE)
```

1. Pick a sample + mode in the sidebar.
2. Click **Run Step 1 — Import & bin**. Wait for the status panel to turn green.
3. Proceed through Steps 2 → 6 in order. Each step shows a guidance block on the right explaining what the knobs do.
4. For Step 4 (background removal), drag the TIC slider or run a K-means preview and tick tissue clusters. Only click **Apply & Save** when the preview looks right.
5. For Step 5, rerun SSC with different `k/s` if the segmentation is poor — Steps 1–4 stay intact.
6. For Step 6, tick the clusters belonging to your region, (optionally) constrain the x/y range, give the region a name, click **Save region**. The mean-spectrum CSV + validation PNG are written to `results_dir`.
7. When all samples are done, open the **Phase B** tab. The status tables show which comparisons are ready. Click the step 7 / 8 / 9 buttons, or **Run all of Phase B**.

### Session history

Every **Apply/Save** writes a new timestamped YAML file to
`output_dir/{FILE_KEY}/session_log_YYYYMMDD_HHMMSS.yaml`. The sidebar
**Load prior run** dropdown lists them newest-first; hitting **Load**
restores UI parameters (the heavy MSE objects must be rebuilt by
rerunning the relevant steps because Cardinal's `matter` back-end is not
serialisable across sessions).

---

## Memory notes

- Steps 1–2 hold the full `matter`-backed MSE in memory; this is the
  peak-memory portion of the pipeline.
- Step 3 onwards works on plain R matrices and is function-scoped, so
  intermediates are garbage-collected between steps.
- Decrease memory pressure by increasing `grid_step` (Step 2) and/or
  decreasing `top_features` (Step 3).

---

## Project status

First-version release of the Shiny harness. Phase A end-to-end works
interactively; Phase B reuses the original dispatcher scripts
(`scripts/07_logfc.R`, `08_artifact_filter.R`, `09_mummichog.R`) and is
driven from the Phase B tab.

Feedback welcome.
