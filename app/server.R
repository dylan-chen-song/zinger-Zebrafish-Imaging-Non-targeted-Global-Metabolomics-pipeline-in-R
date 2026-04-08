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

    # File pool / registry / groups / comparisons
    file_pool         = character(0),  # absolute paths waiting to be assigned
    file_registry     = NULL,          # data.frame(sample_id, mode, path, basename)
    groups            = list(),        # name -> character vector of sample_ids
    comparisons       = list(),        # list(list(ctrl=group_name, treat=group_name))
    upload_status_msg = ""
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
        reg <- sample_registry_nested()
        imzml <- if (!is.null(reg) &&
                     !is.null(reg[[input$sample]]) &&
                     !is.null(reg[[input$sample]][[input$mode]])) {
          reg[[input$sample]][[input$mode]]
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
    else if (grepl("MIX",  b, ignore.case = TRUE)) "MIXED"
    else                                           "POS"
  }

  # Guess a sample name from the filename.
  # Strategy:
  #   1. split the basename (without extension) by "_"
  #   2. take everything before the first POS/NEG token (case-insensitive)
  #   3. drop a leading all-digit token (the YYYYMMDD date prefix)
  #   4. join the remainder with "_"
  # Examples:
  #   20251018_EXAMPLE_A_POS_A_...  -> EXAMPLE_A
  #   20251023_EXAMPLE_B_POS_...    -> EXAMPLE_B
  #   20251021_SAMPLE_4_POS_...     -> SAMPLE_4
  #   EXAMPLE_C_POS.imzML           -> EXAMPLE_C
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

  # ====================================================================
  # 1. File pool — collect absolute paths to .imzML files
  # ====================================================================

  # Add paths to the pool. Keeps .imzML only. Missing sibling .ibd is a
  # warning, NOT a hard reject — pool is pure indexing, import happens in
  # Step 1.
  .add_to_pool <- function(paths) {
    paths <- unique(paths)
    is_imzml <- grepl("\\.imz[mM][lL]$", paths)
    paths    <- paths[is_imzml]

    has_ibd <- vapply(paths, function(f) {
      file.exists(sub("\\.imz[mM][lL]$", ".ibd", f)) ||
      file.exists(sub("\\.imz[mM][lL]$", ".IBD", f))
    }, logical(1))
    missing_ibd <- paths[!has_ibd]

    new_paths <- setdiff(paths, rv$file_pool)
    if (length(new_paths) == 0) {
      rv$upload_status_msg <- "[pool] nothing new to add."
      return()
    }
    rv$file_pool <- c(rv$file_pool, new_paths)

    msg <- sprintf("[pool] +%d  (pool now %d files)",
                   length(new_paths), length(rv$file_pool))
    if (length(missing_ibd) > 0) {
      msg <- paste0(msg, "\n[pool] WARNING no sibling .ibd (Step 1 will fail): ",
                    paste(basename(missing_ibd), collapse = ", "))
    }
    rv$upload_status_msg <- msg
  }

  # shinyFiles server-side picker.
  if (requireNamespace("shinyFiles", quietly = TRUE)) {
    shinyFiles::shinyFileChoose(
      input, "pick_files",
      roots = FILE_ROOTS,
      filetypes = c("imzML", "imzml", "ibd")
    )
    observeEvent(input$pick_files, {
      sel <- shinyFiles::parseFilePaths(FILE_ROOTS, input$pick_files)
      if (nrow(sel) == 0) return()
      .add_to_pool(as.character(sel$datapath))
    })
  }

  # Manual path paste fallback.
  observeEvent(input$add_manual_path, {
    p <- trimws(input$manual_path %||% "")
    if (!nzchar(p)) return()
    if (!file.exists(p)) {
      rv$upload_status_msg <- sprintf("[pool] path not found: %s", p)
      return()
    }
    .add_to_pool(p)
    updateTextInput(session, "manual_path", value = "")
  })

  output$upload_status <- renderText(rv$upload_status_msg)

  # Refresh the pool dropdown and auto-fill Sample ID / Mode based on
  # the currently selected pool file.
  observe({
    pool <- rv$file_pool
    if (length(pool) == 0) {
      updateSelectInput(session, "pool_pick", choices = character(0))
      return()
    }
    labels <- sprintf("%s  [%s]", basename(pool), dirname(pool))
    choices <- setNames(pool, labels)
    updateSelectInput(session, "pool_pick", choices = choices,
                      selected = input$pool_pick %||% pool[1])
  })

  # Read-only property preview for the currently picked pool file.
  output$pool_pick_basename <- renderText({
    p <- input$pool_pick
    if (is.null(p) || !nzchar(p)) "(no file picked)" else basename(p)
  })
  output$pool_pick_path <- renderText({
    p <- input$pool_pick
    if (is.null(p) || !nzchar(p)) "-" else p
  })

  # When the user switches pool selection, auto-populate guess fields.
  observeEvent(input$pool_pick, {
    p <- input$pool_pick
    if (is.null(p) || !nzchar(p)) return()
    updateTextInput(session, "assign_sample_id",
                    value = .guess_sample(p))
    updateRadioButtons(session, "assign_mode",
                       selected = .detect_mode(p))
  }, ignoreInit = TRUE)

  # ====================================================================
  # 2. Register a pool file into the file registry
  # ====================================================================
  observeEvent(input$assign_register, {
    p <- input$pool_pick
    sid <- trimws(input$assign_sample_id %||% "")
    m <- input$assign_mode
    if (is.null(p) || !nzchar(p)) {
      showNotification("No file selected from the pool.", type = "warning"); return()
    }
    if (!nzchar(sid)) {
      showNotification("Please enter a sample ID.", type = "warning"); return()
    }
    if (is.null(m) || !(m %in% c("POS","NEG","MIXED"))) {
      showNotification("Please pick POS, NEG or MIXED.", type = "warning"); return()
    }

    df <- rv$file_registry
    if (!is.null(df) && any(df$sample_id == sid & df$mode == m)) {
      showNotification(sprintf("Registry already has %s / %s.", sid, m),
                       type = "error"); return()
    }

    new_row <- data.frame(
      sample_id = sid, mode = m, path = p, basename = basename(p),
      stringsAsFactors = FALSE
    )
    rv$file_registry <- if (is.null(df)) new_row else rbind(df, new_row)

    # Remove the committed file from the pool.
    rv$file_pool <- setdiff(rv$file_pool, p)
    rv$upload_status_msg <- sprintf("[registry] registered %s / %s -> %s",
                                    sid, m, basename(p))
  })

  # ====================================================================
  # 3. File registry display + delete
  # ====================================================================
  output$registry_table <- renderTable({
    df <- rv$file_registry
    if (is.null(df) || nrow(df) == 0)
      return(data.frame(row = integer(0), sample_id = character(0),
                        mode = character(0), basename = character(0)))
    data.frame(row = seq_len(nrow(df)),
               sample_id = df$sample_id,
               mode      = df$mode,
               basename  = df$basename,
               path      = df$path,
               stringsAsFactors = FALSE)
  })

  # Keep the "row to remove" dropdown in sync with the registry.
  observe({
    df <- rv$file_registry
    if (is.null(df) || nrow(df) == 0) {
      updateSelectInput(session, "registry_delete_idx", choices = character(0))
      return()
    }
    labels <- sprintf("%d: %s / %s  (%s)",
                      seq_len(nrow(df)), df$sample_id, df$mode, df$basename)
    updateSelectInput(session, "registry_delete_idx",
                      choices = setNames(as.character(seq_len(nrow(df))), labels))
  })

  observeEvent(input$registry_delete, {
    idx <- suppressWarnings(as.integer(input$registry_delete_idx))
    df  <- rv$file_registry
    if (is.null(df) || length(idx) == 0 || is.na(idx) ||
        idx < 1 || idx > nrow(df)) return()

    removed_sid <- df$sample_id[idx]
    df <- df[-idx, , drop = FALSE]
    rv$file_registry <- if (nrow(df) == 0) NULL else df

    # If the sample_id no longer has any rows, prune it from all groups.
    still_has <- !is.null(rv$file_registry) && any(rv$file_registry$sample_id == removed_sid)
    if (!still_has && length(rv$groups) > 0) {
      rv$groups <- lapply(rv$groups, function(g) setdiff(g, removed_sid))
    }
    rv$upload_status_msg <- sprintf("[registry] removed row %d (%s)", idx, removed_sid)
  })

  # The sidebar sample dropdown draws from the unique sample_ids.
  observe({
    df <- rv$file_registry
    if (is.null(df) || nrow(df) == 0) {
      updateSelectInput(session, "sample", choices = SAMPLE_NAMES)
    } else {
      updateSelectInput(session, "sample",
                        choices = unique(df$sample_id))
    }
  })

  # Nested sample_registry for downstream consumers (Step 1 lookup).
  sample_registry_nested <- reactive({
    df <- rv$file_registry
    if (is.null(df) || nrow(df) == 0) return(NULL)
    reg <- list()
    for (i in seq_len(nrow(df))) {
      s <- df$sample_id[i]; m <- df$mode[i]
      if (is.null(reg[[s]])) reg[[s]] <- list()
      reg[[s]][[m]] <- df$path[i]
    }
    reg
  })

  # ====================================================================
  # 4. Groups — indexed lists over sample_ids
  # ====================================================================

  # Render the member checkbox group using current registry sample_ids.
  output$group_members_ui <- renderUI({
    df <- rv$file_registry
    sids <- if (is.null(df) || nrow(df) == 0) character(0) else unique(df$sample_id)
    if (length(sids) == 0) {
      return(helpText("Register at least one file before creating groups."))
    }
    checkboxGroupInput("group_members",
                       "Tick sample IDs that belong to this group:",
                       choices = sids, inline = TRUE)
  })

  observeEvent(input$group_create, {
    nm <- trimws(input$group_name %||% "")
    mb <- input$group_members
    if (!nzchar(nm)) {
      showNotification("Give the group a name.", type = "warning"); return()
    }
    if (length(mb) == 0) {
      showNotification("Tick at least one member.", type = "warning"); return()
    }
    if (nm %in% names(rv$groups)) {
      showNotification(sprintf("Group '%s' already exists.", nm),
                       type = "error"); return()
    }
    rv$groups[[nm]] <- mb
    updateTextInput(session, "group_name", value = "")
    rv$upload_status_msg <- sprintf("[groups] created '%s' with %d member(s)",
                                    nm, length(mb))
  })

  output$groups_table <- renderTable({
    g <- rv$groups
    if (length(g) == 0)
      return(data.frame(group = character(0), members = character(0)))
    data.frame(
      group   = names(g),
      size    = vapply(g, length, integer(1)),
      members = vapply(g, paste, character(1), collapse = ", "),
      stringsAsFactors = FALSE
    )
  })

  # Keep the group-delete and comparison-picker dropdowns in sync.
  observe({
    names_g <- names(rv$groups) %||% character(0)
    updateSelectInput(session, "group_delete_name", choices = names_g)
    updateSelectInput(session, "comp_ctrl",  choices = names_g)
    updateSelectInput(session, "comp_treat", choices = names_g)
  })

  observeEvent(input$group_delete, {
    nm <- input$group_delete_name
    if (is.null(nm) || !nzchar(nm)) return()
    rv$groups[[nm]] <- NULL
    # Drop any comparison referencing the deleted group.
    rv$comparisons <- Filter(function(c) !(c$ctrl == nm || c$treat == nm),
                             rv$comparisons)
    rv$upload_status_msg <- sprintf("[groups] removed '%s'", nm)
  })

  # ====================================================================
  # 5. Comparisons — pairs of group names
  # ====================================================================
  observeEvent(input$comp_add, {
    c_nm <- input$comp_ctrl; t_nm <- input$comp_treat
    if (is.null(c_nm) || is.null(t_nm) || !nzchar(c_nm) || !nzchar(t_nm)) {
      showNotification("Pick both ctrl and treat groups.", type = "warning"); return()
    }
    if (c_nm == t_nm) {
      showNotification("Ctrl and treat must differ.", type = "warning"); return()
    }
    # Reject exact duplicate.
    for (cmp in rv$comparisons) {
      if (cmp$ctrl == c_nm && cmp$treat == t_nm) {
        showNotification("This comparison already exists.", type = "error"); return()
      }
    }
    rv$comparisons[[length(rv$comparisons) + 1L]] <-
      list(ctrl = c_nm, treat = t_nm)
  })

  output$comparisons_table <- renderTable({
    comps <- rv$comparisons
    if (length(comps) == 0)
      return(data.frame(row = integer(0), ctrl = character(0), treat = character(0)))
    data.frame(
      row   = seq_along(comps),
      ctrl  = vapply(comps, `[[`, character(1), "ctrl"),
      treat = vapply(comps, `[[`, character(1), "treat"),
      stringsAsFactors = FALSE
    )
  })

  observe({
    comps <- rv$comparisons
    if (length(comps) == 0) {
      updateSelectInput(session, "comp_delete_idx", choices = character(0))
      return()
    }
    labels <- vapply(seq_along(comps), function(i) {
      sprintf("%d: %s vs %s", i, comps[[i]]$treat, comps[[i]]$ctrl)
    }, character(1))
    updateSelectInput(session, "comp_delete_idx",
                      choices = setNames(as.character(seq_along(comps)), labels))
  })

  observeEvent(input$comp_delete, {
    idx <- suppressWarnings(as.integer(input$comp_delete_idx))
    if (is.na(idx) || idx < 1 || idx > length(rv$comparisons)) return()
    rv$comparisons[[idx]] <- NULL
  })

  # Expand group-level comparisons into pairwise sample comparisons,
  # the form that scripts/07_logfc.R consumes.
  effective_comparisons <- reactive({
    if (length(rv$comparisons) == 0) return(cfg$comparisons)
    out <- list()
    for (cmp in rv$comparisons) {
      ctrls  <- rv$groups[[cmp$ctrl]]  %||% character(0)
      treats <- rv$groups[[cmp$treat]] %||% character(0)
      for (cs in ctrls) for (ts in treats) {
        out[[length(out) + 1L]] <- list(ctrl = cs, treat = ts)
      }
    }
    out
  })

  # --------------------------------------------------------------------
  # Phase B — cross-sample status + runners
  # --------------------------------------------------------------------
  phase_a_df <- reactive({
    invalidateLater(5000, session)  # refresh periodically
    df <- rv$file_registry
    samples <- if (!is.null(df) && nrow(df) > 0) unique(df$sample_id) else NULL
    scan_phase_a_status(cfg, samples = samples)
  })

  output$phase_a_status_table <- renderTable({
    df <- phase_a_df()
    df[, c("sample", "mode", "region", "done")]
  })

  output$comparison_status_table <- renderTable({
    eff_cfg <- cfg
    eff_cfg$comparisons <- effective_comparisons()
    enumerate_comparisons_status(eff_cfg)
  })

  phaseB_log <- reactiveVal("")
  append_log <- function(msg) {
    phaseB_log(paste(phaseB_log(), msg, sep = "\n"))
  }
  output$log_phaseB <- renderText(phaseB_log())

  run_script <- function(path, label) {
    append_log(sprintf("[%s] running %s ...", label, basename(path)))

    # Temporarily patch the global `cfg` so scripts 07/08/09 pick up the
    # user's interactive sample registry and group-level comparisons.
    old_cfg <- get("cfg", envir = globalenv())
    patched <- old_cfg
    reg <- sample_registry_nested()
    if (!is.null(reg) && length(reg) > 0) patched$samples <- reg
    eff <- effective_comparisons()
    if (length(eff) > 0) patched$comparisons <- eff
    assign("cfg", patched, envir = globalenv())

    on.exit(assign("cfg", old_cfg, envir = globalenv()), add = TRUE)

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
