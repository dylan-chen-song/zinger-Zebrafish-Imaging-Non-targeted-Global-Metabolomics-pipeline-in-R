# =============================================================================
# app/server.R — reactive logic for the Zebrafish MSI Shiny harness
#
# State layout (reactiveValues rv):
#   mse, subset_idx, mse_peaks, parts, mse_filt,
#   km_result, bg_info,
#   mse_final, index_chain,
#   ssc_result, ssc_k,
#   saved_regions (named list, one per region)
#   step_status (named chr vector; "pending" / "done")
# =============================================================================

`%||%` <- function(a, b) if (!is.null(a)) a else b

server <- function(input, output, session) {

  # --------------------------------------------------------------------
  # Reactive state
  # --------------------------------------------------------------------
  rv <- reactiveValues(
    mse = NULL, subset_idx = NULL,
    mse_peaks = NULL, parts = NULL, mse_filt = NULL,
    km_result = NULL, bg_info = NULL,
    mse_final = NULL, index_chain = NULL,
    ssc_result = NULL, ssc_k = NULL,
    saved_regions = list(),
    step_status = setNames(rep("pending", 6),
                           c("s1","s2","s3","s4","s5","s6")),
    logs = setNames(rep("", 6),
                    c("s1","s2","s3","s4","s5","s6")),

    # Upload & registry state
    uploads          = NULL,  # data.frame(imzml, basename, mode, sample_guess)
    sample_registry  = NULL,  # named list: sample -> list(POS=path, NEG=path)
    sample_groups    = NULL,  # named char: sample -> group
    active_comparisons = NULL,# list of list(ctrl=, treat=)
    upload_status_msg  = ""
  )

  # No upload_dir — shinyFiles returns absolute paths we read in place.

  file_key <- reactive({
    req(input$sample, input$mode)
    paste0(input$sample, "_", input$mode)
  })
  output$file_key_display <- renderText(file_key())

  # Short helper to log + update status.
  set_status <- function(step, msg, status = "done") {
    rv$logs[[step]] <- paste(rv$logs[[step]], msg, sep = "\n")
    rv$step_status[[step]] <- status
  }
  reset_from <- function(step_idx) {
    # When re-running step N, wipe steps N..6.
    keys <- c("s1","s2","s3","s4","s5","s6")[step_idx:6]
    for (k in keys) {
      rv$step_status[[k]] <- "pending"
      rv$logs[[k]] <- ""
    }
    if (step_idx <= 1) { rv$mse <- NULL; rv$subset_idx <- NULL }
    if (step_idx <= 2) { rv$mse_peaks <- NULL; rv$parts <- NULL }
    if (step_idx <= 3) { rv$mse_filt <- NULL }
    if (step_idx <= 4) { rv$mse_final <- NULL; rv$index_chain <- NULL
                         rv$km_result <- NULL; rv$bg_info <- NULL }
    if (step_idx <= 5) { rv$ssc_result <- NULL; rv$ssc_k <- NULL }
    if (step_idx <= 6) { rv$saved_regions <- list() }
  }

  # --------------------------------------------------------------------
  # Step 1 — Import & bin
  # --------------------------------------------------------------------
  observeEvent(input$run_s1, {
    reset_from(1)
    fkey <- file_key()
    rv$logs[["s1"]] <- ""
    withProgress(message = "Step 1 — Import & bin", value = 0.1, {
      tryCatch({
        imzml <- if (!is.null(rv$sample_registry) &&
                     !is.null(rv$sample_registry[[input$sample]]) &&
                     !is.null(rv$sample_registry[[input$sample]][[input$mode]])) {
          rv$sample_registry[[input$sample]][[input$mode]]
        } else {
          file.path(cfg$data_dir,
                    cfg$samples[[input$sample]][[input$mode]])
        }
        set_status("s1", sprintf("reading %s", basename(imzml)), "pending")
        rv$mse <- import_mse(imzml,
                             bin_ppm = cfg$bin_ppm,
                             chunk_mb = cfg$chunk_size_mb)
        set_status("s1", sprintf("done: %d features x %d pixels",
                                 nrow(rv$mse), ncol(rv$mse)))
      }, error = function(e) {
        set_status("s1", paste("ERROR:", e$message), "pending")
      })
    })
  })

  # --------------------------------------------------------------------
  # Step 2 — Downsample + peak pick
  # --------------------------------------------------------------------
  observeEvent(input$run_s2, {
    req(rv$mse)
    reset_from(2)
    withProgress(message = "Step 2 — Downsample + peaks", value = 0.1, {
      tryCatch({
        rv$subset_idx <- downsample_2d(rv$mse, step = input$grid_step)
        mse_small <- rv$mse[, rv$subset_idx]
        rv$mse_peaks <- peak_process(mse_small,
                                     snr = input$peak_snr,
                                     sample_size = input$peak_sample_size,
                                     chunk_mb = cfg$chunk_size_peak_mb)
        rv$parts <- deconstruct(rv$mse_peaks)
        set_status("s2", sprintf("done: %d pixels, %d features",
                                 ncol(rv$parts$spectra_mat),
                                 nrow(rv$parts$spectra_mat)))
      }, error = function(e) {
        set_status("s2", paste("ERROR:", e$message), "pending")
      })
    })
  })

  # --------------------------------------------------------------------
  # Step 3 — Top feature filter
  # --------------------------------------------------------------------
  observeEvent(input$run_s3, {
    req(rv$parts)
    reset_from(3)
    tryCatch({
      rv$mse_filt <- filter_top_features(rv$parts, n = input$top_features)
      set_status("s3", sprintf("kept %d features",
                               nrow(rv$mse_filt$spectra_mat)))
    }, error = function(e) {
      set_status("s3", paste("ERROR:", e$message), "pending")
    })
  })

  # --------------------------------------------------------------------
  # Step 4 — Background removal (interactive)
  # --------------------------------------------------------------------

  # Cache compressed pixels + TIC once per step-3 output.
  bg_state <- reactive({
    req(rv$mse_filt)
    pix <- compress_coords(rv$mse_filt$pixels_df)
    list(pixels_df   = pix,
         spectra_mat = rv$mse_filt$spectra_mat,
         features_df = rv$mse_filt$features_df,
         metadata    = rv$mse_filt$metadata,
         tic         = colSums(rv$mse_filt$spectra_mat, na.rm = TRUE))
  })

  output$tic_hist <- renderPlot({
    bs <- bg_state()
    plot_tic_histogram(bs$tic, prob = input$bg_prob,
                       direction = input$bg_direction)
  })

  output$tic_spatial <- renderPlot({
    bs <- bg_state()
    plot_tic_spatial(bs$pixels_df, bs$tic,
                     prob = input$bg_prob, direction = input$bg_direction)
  })

  # K-means preview on demand.
  observeEvent(input$run_kmeans_preview, {
    req(rv$mse_filt)
    withProgress(message = "K-means preview", value = 0.3, {
      tryCatch({
        bs <- bg_state()
        rv$km_result <- run_bg_kmeans(bs$spectra_mat,
                                      k = input$bg_k,
                                      seed = input$bg_seed)
        set_status("s4", sprintf("K-means preview ready (k=%d)",
                                 rv$km_result$k), "pending")
      }, error = function(e) {
        set_status("s4", paste("kmeans ERROR:", e$message), "pending")
      })
    })
  })

  output$tissue_cluster_ui <- renderUI({
    req(rv$km_result)
    checkboxGroupInput(
      "bg_tissue_clusters",
      "Tick clusters that belong to tissue:",
      choices = sort(unique(rv$km_result$cluster)),
      inline = TRUE
    )
  })

  output$kmeans_spatial <- renderPlot({
    req(rv$km_result)
    bs <- bg_state()
    plot_kmeans_spatial(bs$pixels_df, rv$km_result$cluster,
                        highlight = as.integer(input$bg_tissue_clusters))
  })

  # Apply & Save — commit the background removal.
  observeEvent(input$apply_s4, {
    req(rv$mse_filt)
    reset_from(4)
    withProgress(message = "Step 4 — Apply background removal", value = 0.2, {
      tryCatch({
        bs <- bg_state()
        if (input$bg_method == "tic") {
          keep <- remove_bg_tic(bs$spectra_mat,
                                prob = input$bg_prob,
                                direction = input$bg_direction)
          bg_info <- list(method = "tic",
                          prob = input$bg_prob,
                          direction = input$bg_direction)
        } else {
          req(rv$km_result)
          tc <- as.integer(input$bg_tissue_clusters)
          if (length(tc) == 0) stop("Please tick at least one tissue cluster.")
          keep <- remove_bg_kmeans(rv$km_result$cluster, tc)
          bg_info <- list(method = "kmeans",
                          k = rv$km_result$k,
                          seed = rv$km_result$seed,
                          tissue_clusters = tc)
        }

        spectra_clean <- bs$spectra_mat[, keep, drop = FALSE]
        pixels_clean  <- bs$pixels_df[keep, , drop = FALSE]
        spectra_clean[is.na(spectra_clean)] <- 0
        spectra_log   <- log2(spectra_clean + 1)

        rv$mse_final <- reconstruct_mse(
          spectra_log, bs$features_df, pixels_clean, metadata = bs$metadata
        )
        rv$index_chain <- list(subset_idx     = rv$subset_idx,
                               keep_pixel_idx = keep)
        rv$bg_info <- bg_info
        set_status("s4", sprintf("done: %d / %d pixels kept (%s)",
                                 length(keep), ncol(bs$spectra_mat),
                                 bg_info$method))
        save_current_session("s4")
      }, error = function(e) {
        set_status("s4", paste("ERROR:", e$message), "pending")
      })
    })
  })

  # --------------------------------------------------------------------
  # Step 5 — SSC
  # --------------------------------------------------------------------
  observeEvent(input$run_s5, {
    req(rv$mse_final)
    reset_from(5)
    withProgress(message = "Step 5 — SSC clustering", value = 0.2, {
      tryCatch({
        rv$ssc_result <- run_ssc(
          rv$mse_final,
          k = input$ssc_k,
          r = input$ssc_r,
          s = input$ssc_s,
          weights = cfg$clustering$weights
        )
        rv$ssc_k <- input$ssc_k
        set_status("s5", sprintf("SSC done (k=%d r=%d s=%g)",
                                 input$ssc_k, input$ssc_r, input$ssc_s))
        save_current_session("s5")
      }, error = function(e) {
        set_status("s5", paste("ERROR:", e$message), "pending")
      })
    })
  })

  output$ssc_plot <- renderPlot({
    req(rv$ssc_result)
    plot_ssc_segmentation(rv$ssc_result)
  })

  # --------------------------------------------------------------------
  # Step 6 — Region extraction
  # --------------------------------------------------------------------
  output$region_cluster_ui <- renderUI({
    req(rv$ssc_result)
    cls <- sort(unique(as.integer(as.character(rv$ssc_result$class))))
    checkboxGroupInput("region_clusters",
                       "Tick clusters belonging to the region:",
                       choices = cls, inline = TRUE)
  })

  output$region_preview <- renderPlot({
    req(rv$ssc_result, input$region_clusters)
    xr <- if (isTRUE(input$region_use_x)) input$region_x else NULL
    yr <- if (isTRUE(input$region_use_y)) input$region_y else NULL
    plot_region_preview(rv$ssc_result,
                        clusters = as.integer(input$region_clusters),
                        x_range = xr, y_range = yr)
  })

  observeEvent(input$save_region, {
    req(rv$mse, rv$ssc_result, rv$index_chain)
    withProgress(message = "Step 6 — Save region", value = 0.2, {
      tryCatch({
        region_name <- trimws(input$region_name)
        if (!nzchar(region_name)) stop("Please enter a region name.")

        out <- NULL
        if (input$mode == "NEG" && isTRUE(input$reuse_pos)) {
          pos_key <- paste0(input$sample, "_POS")
          pos_ck  <- load_checkpoint(cfg$checkpoint_dir, pos_key,
                                     paste0("06_region_", region_name))
          if (is.null(pos_ck)) {
            stop(sprintf("No POS region %s saved for %s yet.",
                         region_name, pos_key))
          }
          out <- extract_region_from_pos(rv$mse, pos_ck$coords)
        } else {
          clusters <- as.integer(input$region_clusters)
          if (length(clusters) == 0) stop("Please tick at least one cluster.")
          xr <- if (isTRUE(input$region_use_x)) input$region_x else NULL
          yr <- if (isTRUE(input$region_use_y)) input$region_y else NULL
          region_cfg <- list(clusters = clusters, x_range = xr, y_range = yr)
          out <- extract_region_from_ssc(
            rv$mse, rv$ssc_result, rv$index_chain, region_cfg,
            grid_step = input$grid_step %||% cfg$grid_step
          )
        }

        fkey <- file_key()
        mode_dir <- file.path(cfg$results_dir, input$mode)
        ensure_dir(mode_dir)
        out_csv <- file.path(mode_dir,
                             sprintf("%s_%s_mean_spectrum.csv",
                                     fkey, region_name))
        write_mean_spectrum(out$mean_spec, out_csv)

        out_png <- file.path(cfg$output_dir, "regions",
                             sprintf("%s_%s_validation.png",
                                     fkey, region_name))
        plot_validation(rv$mse, out$final_idx, region_name, out_png)

        save_checkpoint(cfg$checkpoint_dir, fkey,
                        paste0("06_region_", region_name), out)

        rv$saved_regions[[region_name]] <- list(
          csv = out_csv, n = length(out$final_idx)
        )
        set_status("s6", sprintf("saved region '%s' -> %d pixels",
                                 region_name, length(out$final_idx)))
        save_current_session("s6")
      }, error = function(e) {
        set_status("s6", paste("ERROR:", e$message), "pending")
      })
    })
  })

  # --------------------------------------------------------------------
  # Per-step status text outputs
  # --------------------------------------------------------------------
  for (step in c("s1","s2","s3","s4","s5","s6")) {
    local({
      s <- step
      output[[paste0("status_", s)]] <- renderText({
        sprintf("[%s] %s", rv$step_status[[s]], rv$logs[[s]])
      })
      output[[paste0("log_", s)]] <- renderText({
        rv$logs[[s]]
      })
    })
  }

  # --------------------------------------------------------------------
  # Progress indicator in the sidebar
  # --------------------------------------------------------------------
  output$progress_indicator <- renderUI({
    labels <- c(s1 = "1.Import", s2 = "2.Peaks", s3 = "3.Filter",
                s4 = "4.Clean",  s5 = "5.SSC",   s6 = "6.Region")
    rows <- lapply(names(labels), function(k) {
      mark <- if (rv$step_status[[k]] == "done") "OK" else "--"
      color <- if (rv$step_status[[k]] == "done") "#2ca02c" else "#888"
      tags$div(style = sprintf("color:%s; font-family:monospace;", color),
               sprintf("[%s] %s", mark, labels[[k]]))
    })
    do.call(tagList, rows)
  })

  # --------------------------------------------------------------------
  # Session persistence
  # --------------------------------------------------------------------
  save_current_session <- function(stage) {
    fkey <- file_key()
    state <- list(
      sample = input$sample, mode = input$mode,
      stage  = stage,
      grid_step = input$grid_step,
      peak_snr  = input$peak_snr,
      peak_sample_size = input$peak_sample_size,
      top_features = input$top_features,
      bg = rv$bg_info,
      ssc = list(k = input$ssc_k, s = input$ssc_s, r = input$ssc_r),
      regions = rv$saved_regions,
      step_status = as.list(rv$step_status)
    )
    try(save_session_log(cfg$output_dir, fkey, state), silent = TRUE)
    refresh_session_choices()
  }

  refresh_session_choices <- function() {
    files <- list_session_logs(cfg$output_dir, file_key())
    choices <- if (length(files)) setNames(files, basename(files)) else character(0)
    updateSelectInput(session, "session_log", choices = choices)
  }

  observeEvent(input$sample, { refresh_session_choices() })
  observeEvent(input$mode,   { refresh_session_choices() })
  observeEvent(input$reload_sessions, { refresh_session_choices() })

  observeEvent(input$load_session, {
    req(input$session_log)
    st <- load_session_log(input$session_log)
    if (is.null(st)) return()
    if (!is.null(st$grid_step))
      updateNumericInput(session, "grid_step", value = st$grid_step)
    if (!is.null(st$peak_snr))
      updateNumericInput(session, "peak_snr", value = st$peak_snr)
    if (!is.null(st$peak_sample_size))
      updateNumericInput(session, "peak_sample_size", value = st$peak_sample_size)
    if (!is.null(st$top_features))
      updateNumericInput(session, "top_features", value = st$top_features)
    if (!is.null(st$bg$method)) {
      updateRadioButtons(session, "bg_method", selected = st$bg$method)
      if (!is.null(st$bg$prob))
        updateSliderInput(session, "bg_prob", value = st$bg$prob)
      if (!is.null(st$bg$direction))
        updateSelectInput(session, "bg_direction", selected = st$bg$direction)
      if (!is.null(st$bg$k))
        updateNumericInput(session, "bg_k", value = st$bg$k)
      if (!is.null(st$bg$seed))
        updateNumericInput(session, "bg_seed", value = st$bg$seed)
    }
    if (!is.null(st$ssc$k))
      updateNumericInput(session, "ssc_k", value = st$ssc$k)
    if (!is.null(st$ssc$s))
      updateNumericInput(session, "ssc_s", value = st$ssc$s)
    if (!is.null(st$ssc$r))
      updateNumericInput(session, "ssc_r", value = st$ssc$r)
    showNotification(sprintf("Loaded %s", basename(input$session_log)),
                     type = "message")
  })

  # --------------------------------------------------------------------
  # Upload & group assignment
  # --------------------------------------------------------------------

  # Guess mode from the filename (case-insensitive).
  .detect_mode <- function(fn) {
    b <- basename(fn)
    if      (grepl("_POS", b, ignore.case = TRUE)) "POS"
    else if (grepl("_NEG", b, ignore.case = TRUE)) "NEG"
    else                                           "POS"
  }

  # Guess a sample name from the filename.
  # Strategy:
  #   1. split the basename (without extension) by "_"
  #   2. take everything before the first POS/NEG token (case-insensitive)
  #   3. drop a leading all-digit token (the YYYYMMDD date prefix)
  #   4. join the remainder with "_"
  # Examples:
  #   20251018_CTR_1_POS_A_...  -> CTR_1
  #   20251023_M2_POS_...       -> M2
  #   20251021_SAMPLE_4_POS_... -> SAMPLE_4
  #   M2_POS.imzML              -> M2
  .guess_sample <- function(fn) {
    b <- tools::file_path_sans_ext(basename(fn))
    toks <- strsplit(b, "_", fixed = TRUE)[[1]]
    mode_pos <- which(toupper(toks) %in% c("POS", "NEG"))
    if (length(mode_pos) == 0) return(b)
    prefix_toks <- toks[seq_len(mode_pos[1] - 1L)]
    if (length(prefix_toks) == 0) return(b)
    if (grepl("^[0-9]+$", prefix_toks[1]))
      prefix_toks <- prefix_toks[-1]
    if (length(prefix_toks) == 0) return(b)
    paste(prefix_toks, collapse = "_")
  }

  # Append absolute paths to rv$uploads. Filters out non-imzML and files
  # whose sibling .ibd is missing.
  .add_paths <- function(paths) {
    paths <- unique(paths)
    is_imzml <- grepl("\\.imz[mM][lL]$", paths)
    ignored  <- paths[!is_imzml]          # silently drop .ibd / others
    paths    <- paths[is_imzml]
    if (length(paths) == 0 && length(ignored) == 0) return()

    has_ibd <- vapply(paths, function(f) {
      file.exists(sub("\\.imz[mM][lL]$", ".ibd", f)) ||
      file.exists(sub("\\.imz[mM][lL]$", ".IBD", f))
    }, logical(1))
    missing_ibd <- paths[!has_ibd]
    paths       <- paths[has_ibd]

    # Keep existing rows and add new distinct paths.
    existing <- if (is.null(rv$uploads)) character(0) else rv$uploads$imzml
    new_paths <- setdiff(paths, existing)

    if (length(new_paths) == 0 && length(missing_ibd) == 0) {
      rv$upload_status_msg <- "[files] nothing new to add."
      return()
    }

    if (length(new_paths) > 0) {
      new_df <- data.frame(
        imzml        = new_paths,
        basename     = basename(new_paths),
        mode         = vapply(new_paths, .detect_mode,   character(1)),
        sample_guess = vapply(new_paths, .guess_sample,  character(1)),
        stringsAsFactors = FALSE
      )
      rv$uploads <- if (is.null(rv$uploads)) new_df else rbind(rv$uploads, new_df)
    }

    msg <- sprintf("[files] added %d path(s); total %d.",
                   length(new_paths),
                   if (is.null(rv$uploads)) 0L else nrow(rv$uploads))
    if (length(missing_ibd) > 0) {
      msg <- paste0(msg, "\n[files] skipped (no sibling .ibd): ",
                    paste(basename(missing_ibd), collapse = ", "))
    }
    rv$upload_status_msg <- msg
  }

  # ---- shinyFiles server-side picker ----
  if (requireNamespace("shinyFiles", quietly = TRUE)) {
    shinyFiles::shinyFileChoose(
      input, "pick_files",
      roots = FILE_ROOTS,
      filetypes = c("imzML", "imzml", "ibd")
    )
    observeEvent(input$pick_files, {
      sel <- shinyFiles::parseFilePaths(FILE_ROOTS, input$pick_files)
      if (nrow(sel) == 0) return()
      .add_paths(as.character(sel$datapath))
    })
  }

  # ---- manual path paste fallback ----
  observeEvent(input$add_manual_path, {
    p <- trimws(input$manual_path %||% "")
    if (!nzchar(p)) return()
    if (!file.exists(p)) {
      rv$upload_status_msg <- sprintf("[files] path not found: %s", p)
      return()
    }
    .add_paths(p)
    updateTextInput(session, "manual_path", value = "")
  })

  observeEvent(input$clear_uploads, {
    rv$uploads <- NULL
    rv$sample_registry <- NULL
    rv$sample_groups   <- NULL
    rv$upload_status_msg <- "[files] list cleared."
    updateSelectInput(session, "sample", choices = SAMPLE_NAMES)
  })

  output$upload_status <- renderText(rv$upload_status_msg)

  # Per-row editor UI (regenerated whenever rv$uploads changes).
  output$upload_registry_ui <- renderUI({
    df <- rv$uploads
    if (is.null(df) || nrow(df) == 0) {
      return(helpText("No files uploaded yet."))
    }
    header <- fluidRow(
      column(5, strong("file")),
      column(1, strong("mode")),
      column(3, strong("sample")),
      column(3, strong("group"))
    )
    rows <- lapply(seq_len(nrow(df)), function(i) {
      fluidRow(
        column(5, tags$code(df$basename[i])),
        column(1, tags$code(df$mode[i])),
        column(3, textInput(paste0("upl_sample_", i), NULL,
                            value = df$sample_guess[i])),
        column(3, textInput(paste0("upl_group_", i),  NULL,
                            value = df$sample_guess[i],
                            placeholder = "group label"))
      )
    })
    tagList(header, hr(), do.call(tagList, rows))
  })

  observeEvent(input$register_uploads, {
    df <- rv$uploads
    if (is.null(df) || nrow(df) == 0) {
      showNotification("Nothing to register — upload files first.",
                       type = "warning"); return()
    }
    reg    <- list()
    groups <- c()
    for (i in seq_len(nrow(df))) {
      s <- trimws(input[[paste0("upl_sample_", i)]] %||% "")
      g <- trimws(input[[paste0("upl_group_",  i)]] %||% "")
      if (!nzchar(s)) next
      if (is.null(reg[[s]])) reg[[s]] <- list()
      reg[[s]][[df$mode[i]]] <- df$imzml[i]
      if (nzchar(g)) groups[s] <- g
    }
    if (length(reg) == 0) {
      showNotification("All sample names are empty.", type = "error"); return()
    }
    rv$sample_registry <- reg
    rv$sample_groups   <- groups
    updateSelectInput(session, "sample", choices = names(reg))
    showNotification(sprintf("Registered %d sample(s).", length(reg)),
                     type = "message")
  })

  output$active_registry_table <- renderTable({
    reg <- rv$sample_registry
    if (is.null(reg)) {
      return(data.frame(source = "config.yaml",
                        samples = paste(names(cfg$samples), collapse = ", "),
                        stringsAsFactors = FALSE))
    }
    rows <- list()
    for (s in names(reg)) {
      for (m in names(reg[[s]])) {
        rows[[length(rows) + 1]] <- data.frame(
          sample = s, mode = m,
          group  = if (is.null(rv$sample_groups[[s]])) "" else rv$sample_groups[[s]],
          file   = basename(reg[[s]][[m]]),
          stringsAsFactors = FALSE
        )
      }
    }
    do.call(rbind, rows)
  })

  # Build pairwise comparisons from groups: first group = control, rest = treat.
  observeEvent(input$gen_comparisons, {
    grp <- rv$sample_groups
    if (is.null(grp) || length(grp) == 0) {
      showNotification("Register samples with group labels first.",
                       type = "warning"); return()
    }
    group_levels <- unique(grp)
    if (length(group_levels) < 2) {
      showNotification("Need at least two distinct groups.",
                       type = "warning"); return()
    }
    ctrl_group <- group_levels[1]
    ctrl_members  <- names(grp)[grp == ctrl_group]
    comps <- list()
    for (gl in group_levels[-1]) {
      treat_members <- names(grp)[grp == gl]
      for (c_s in ctrl_members) {
        for (t_s in treat_members) {
          comps[[length(comps) + 1]] <- list(ctrl = c_s, treat = t_s)
        }
      }
    }
    rv$active_comparisons <- comps
    showNotification(sprintf("Generated %d comparison(s); control group = %s.",
                             length(comps), ctrl_group),
                     type = "message")
  })

  output$active_comparisons_table <- renderTable({
    comps <- rv$active_comparisons %||% cfg$comparisons
    if (length(comps) == 0) return(data.frame())
    do.call(rbind, lapply(comps, function(c) {
      data.frame(ctrl = c$ctrl, treat = c$treat,
                 stringsAsFactors = FALSE)
    }))
  })

  # --------------------------------------------------------------------
  # Phase B — cross-sample status + runners
  # --------------------------------------------------------------------
  phase_a_df <- reactive({
    invalidateLater(5000, session)  # refresh periodically
    samples <- if (!is.null(rv$sample_registry)) names(rv$sample_registry) else NULL
    scan_phase_a_status(cfg, samples = samples)
  })

  output$phase_a_status_table <- renderTable({
    df <- phase_a_df()
    df[, c("sample", "mode", "region", "done")]
  })

  output$comparison_status_table <- renderTable({
    # If the user built comparisons from groups, honour them; otherwise fall
    # back to cfg$comparisons.
    eff_cfg <- cfg
    if (!is.null(rv$active_comparisons))
      eff_cfg$comparisons <- rv$active_comparisons
    enumerate_comparisons_status(eff_cfg)
  })

  phaseB_log <- reactiveVal("")
  append_log <- function(msg) {
    phaseB_log(paste(phaseB_log(), msg, sep = "\n"))
  }
  output$log_phaseB <- renderText(phaseB_log())

  run_script <- function(path, label) {
    append_log(sprintf("[%s] running %s ...", label, basename(path)))
    tryCatch({
      source(path, local = FALSE)
      append_log(sprintf("[%s] done", label))
    }, error = function(e) {
      append_log(sprintf("[%s] ERROR: %s", label, e$message))
    })
  }

  observeEvent(input$run_s7, {
    withProgress(message = "Phase B — logFC", value = 0.3,
                 run_script("scripts/07_logfc.R", "s7"))
  })
  observeEvent(input$run_s8, {
    withProgress(message = "Phase B — artifact filter", value = 0.3,
                 run_script("scripts/08_artifact_filter.R", "s8"))
  })
  observeEvent(input$run_s9, {
    withProgress(message = "Phase B — mummichog", value = 0.3,
                 run_script("scripts/09_mummichog.R", "s9"))
  })
  observeEvent(input$run_phaseB_all, {
    withProgress(message = "Phase B — all", value = 0.1, {
      run_script("scripts/07_logfc.R", "s7")
      run_script("scripts/08_artifact_filter.R", "s8")
      run_script("scripts/09_mummichog.R", "s9")
    })
  })

  # --------------------------------------------------------------------
  # Sessions overview tab
  # --------------------------------------------------------------------
  output$all_sessions_table <- renderTable({
    rows <- list()
    for (s in SAMPLE_NAMES) {
      for (m in MODE_NAMES) {
        fkey <- paste0(s, "_", m)
        files <- list_session_logs(cfg$output_dir, fkey)
        if (length(files)) {
          rows[[length(rows) + 1]] <- data.frame(
            file_key = fkey,
            n_logs   = length(files),
            latest   = basename(files[1]),
            stringsAsFactors = FALSE
          )
        }
      }
    }
    if (length(rows)) do.call(rbind, rows) else
      data.frame(file_key = character(0))
  })

  # --------------------------------------------------------------------
  # Auto-load latest session when sample/mode changes (best-effort).
  # --------------------------------------------------------------------
  observe({
    fkey <- file_key()
    st <- try(load_latest_session(cfg$output_dir, fkey), silent = TRUE)
    if (!inherits(st, "try-error") && !is.null(st)) {
      isolate({
        if (!is.null(st$grid_step))
          updateNumericInput(session, "grid_step", value = st$grid_step)
        if (!is.null(st$top_features))
          updateNumericInput(session, "top_features", value = st$top_features)
      })
    }
  })
}
