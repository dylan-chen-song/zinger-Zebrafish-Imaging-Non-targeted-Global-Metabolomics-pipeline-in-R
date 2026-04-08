# =============================================================================
# app/ui.R — Shiny UI for the Zebrafish MSI pipeline harness
# =============================================================================

# Small helper: render a guidance block as a greyed-out help panel.
guide_box <- function(key) {
  wellPanel(style = "background: #f5f5f5; font-family: monospace; white-space: pre-wrap;",
            guidance_text(key))
}

# Phase A step panel scaffold.
step_panel <- function(id, title, guide_key, ...) {
  tabPanel(
    title,
    fluidRow(
      column(7, tagList(...)),
      column(5, guide_box(guide_key),
             br(),
             h5("Status"),
             verbatimTextOutput(paste0("status_", id)))
    )
  )
}

ui <- fluidPage(
  if (requireNamespace("shinyjs", quietly = TRUE)) shinyjs::useShinyjs(),

  # ---- title bar: logo | ZINGER | by dylan song --------------------
  titlePanel(
    div(
      style = "display: flex; align-items: center; gap: 16px;",
      local({
        # Look for logo.svg first, then logo.png, in either app/www or www
        # depending on where runApp() set the cwd.
        candidates <- c("logo.svg", "logo.png")
        disk_paths <- c(file.path("app", "www"), "www")
        found <- NULL
        for (p in disk_paths) {
          for (c in candidates) {
            if (file.exists(file.path(p, c))) { found <- c; break }
          }
          if (!is.null(found)) break
        }
        if (is.null(found)) NULL
        else tags$img(src = found,
                      height = "64px",
                      alt = "ZINGER logo",
                      style = "border-radius: 6px;")
      }),
      div(
        tags$h1("ZINGER",
                style = "margin: 0; font-weight: 700; letter-spacing: 2px;"),
        tags$h5("By Dylan Song",
                style = "margin: 0; color: #888; font-style: italic;")
      )
    ),
    windowTitle = "ZINGER"
  ),

  sidebarLayout(

    # ---- sidebar ----
    sidebarPanel(
      width = 3,
      h4("Sample"),
      selectInput("sample", "Sample", choices = SAMPLE_NAMES),
      selectInput("mode",   "Mode",   choices = MODE_NAMES),
      verbatimTextOutput("file_key_display"),

      hr(),
      h5("Session history"),
      selectInput("session_log", "Load prior run", choices = character(0)),
      fluidRow(
        column(6, actionButton("reload_sessions", "Refresh", width = "100%")),
        column(6, actionButton("load_session",    "Load",    width = "100%"))
      ),
      helpText("Every Apply/Save writes a timestamped yaml."),

      hr(),
      h5("Step progress"),
      uiOutput("progress_indicator")
    ),

    # ---- main ----
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "main_tabs",
        type = "tabs",

        # =========================================================
        # Phase A steps
        # =========================================================
        tabPanel("Intro", guide_box("intro")),

        # ---- Files & groups ----
        tabPanel("Files & Groups",
          fluidRow(
            column(7,

              # -- 1. Pool ------------------------------------------
              h4("1. Add files to the pool"),
              helpText("Only file paths are recorded. Cardinal reads the ",
                       "imzML in place; .ibd must sit next to it."),
              if (requireNamespace("shinyFiles", quietly = TRUE))
                shinyFiles::shinyFilesButton(
                  "pick_files", "Browse files",
                  title    = "Select imzML files",
                  multiple = TRUE,
                  class    = "btn-primary")
              else
                helpText("(install.packages('shinyFiles') to enable the ",
                         "server-side picker)"),
              br(), br(),
              fluidRow(
                column(9, textInput("manual_path", NULL,
                                    placeholder = "Or paste an absolute path...")),
                column(3, actionButton("add_manual_path", "Add to pool",
                                       width = "100%"))
              ),
              verbatimTextOutput("upload_status"),

              # -- 2. Assign ---------------------------------------
              hr(),
              h4("2. Name a pool file and register it"),
              helpText("This step only indexes the file (name + mode + path). ",
                       "The imzML is NOT loaded here; import happens in Step 1."),
              selectInput("pool_pick",
                          "Pick a file from the pool",
                          choices = character(0), width = "100%"),
              # read-only property preview for the picked pool file
              wellPanel(style = "background:#fafafa; padding:8px 12px; margin-bottom:10px;",
                tags$div(tags$strong("basename: "),
                         tags$span(textOutput("pool_pick_basename", inline = TRUE),
                                   style = "font-family:monospace;")),
                tags$div(tags$strong("path: "),
                         tags$span(textOutput("pool_pick_path", inline = TRUE),
                                   style = "font-family:monospace; color:#555;"))
              ),
              fluidRow(
                column(5, textInput("assign_sample_id", "Sample ID",
                                    placeholder = "e.g. EXAMPLE_A")),
                column(4, radioButtons("assign_mode", "Mode",
                                        choices = c("POS", "NEG", "MIXED"),
                                        inline = TRUE)),
                column(3, br(),
                       actionButton("assign_register", "Register",
                                    class = "btn-success", width = "100%"))
              ),

              # -- 3. Registry -------------------------------------
              hr(),
              h4("3. File registry"),
              tableOutput("registry_table"),
              fluidRow(
                column(8, selectInput("registry_delete_idx",
                                       "Row to remove",
                                       choices = character(0),
                                       width = "100%")),
                column(4, br(),
                       actionButton("registry_delete", "Remove row",
                                    class = "btn-danger", width = "100%"))
              ),

              # -- 4. Groups ---------------------------------------
              hr(),
              h4("4. Groups (indices into the registry)"),
              helpText("A group is just a label attached to a set of sample IDs. ",
                       "A sample can live in multiple groups; groups can be deleted."),
              fluidRow(
                column(6, textInput("group_name", "New group name",
                                    placeholder = "e.g. GROUP_CTRL / GROUP_TREAT")),
                column(6, br(),
                       actionButton("group_create", "Create group",
                                    class = "btn-primary", width = "100%"))
              ),
              uiOutput("group_members_ui"),
              hr(),
              h5("Existing groups"),
              tableOutput("groups_table"),
              fluidRow(
                column(8, selectInput("group_delete_name",
                                       "Group to remove",
                                       choices = character(0),
                                       width = "100%")),
                column(4, br(),
                       actionButton("group_delete", "Delete group",
                                    class = "btn-danger", width = "100%"))
              ),

              # -- 5. Comparisons ----------------------------------
              hr(),
              h4("5. Comparisons (ctrl group vs treat group)"),
              fluidRow(
                column(4, selectInput("comp_ctrl",  "Control group",
                                       choices = character(0), width = "100%")),
                column(4, selectInput("comp_treat", "Treat group",
                                       choices = character(0), width = "100%")),
                column(4, br(),
                       actionButton("comp_add", "Add comparison",
                                    class = "btn-primary", width = "100%"))
              ),
              tableOutput("comparisons_table"),
              fluidRow(
                column(8, selectInput("comp_delete_idx",
                                       "Comparison to remove",
                                       choices = character(0),
                                       width = "100%")),
                column(4, br(),
                       actionButton("comp_delete", "Remove",
                                    class = "btn-danger", width = "100%"))
              )
            ),
            column(5, guide_box("upload"))
          )
        ),

        # ---- Step 1 ----
        step_panel("s1", "1. Import", "s1",
          fluidRow(
            column(12,
              actionButton("run_s1", "Run Step 1 - Import & bin",
                           class = "btn-primary", width = "100%"),
              br(), br(),
              verbatimTextOutput("log_s1")
            )
          )
        ),

        # ---- Step 2 ----
        step_panel("s2", "2. Peaks", "s2",
          fluidRow(
            column(6, numericInput("grid_step", "grid_step",
                                   value = cfg$grid_step, min = 1)),
            column(6, numericInput("peak_snr", "peak SNR",
                                   value = cfg$peak_snr, min = 0, step = 0.5))
          ),
          numericInput("peak_sample_size", "peak_sample_size (0-1)",
                       value = cfg$peak_sample_size, min = 0, max = 1, step = 0.05),
          actionButton("run_s2", "Run Step 2 - Downsample & peak pick",
                       class = "btn-primary", width = "100%"),
          br(), br(),
          verbatimTextOutput("log_s2")
        ),

        # ---- Step 3 ----
        step_panel("s3", "3. Filter", "s3",
          numericInput("top_features", "top N features",
                       value = cfg$top_features, min = 100, step = 100),
          actionButton("run_s3", "Run Step 3 - Top feature filter",
                       class = "btn-primary", width = "100%"),
          br(), br(),
          verbatimTextOutput("log_s3")
        ),

        # ---- Step 4 ----  (interactive)
        step_panel("s4", "4. Clean", "s4",
          radioButtons("bg_method", "Background removal method",
                       choices = c("TIC threshold" = "tic",
                                   "K-means"        = "kmeans"),
                       inline = TRUE),

          conditionalPanel(
            condition = "input.bg_method == 'tic'",
            fluidRow(
              column(8,
                sliderInput("bg_prob", "quantile threshold (prob)",
                            min = 0, max = 1, value = 0.32, step = 0.01)),
              column(4,
                selectInput("bg_direction", "direction",
                            choices = c("below (POS)" = "below",
                                        "above (NEG)" = "above")))
            ),
            plotOutput("tic_hist", height = "250px"),
            plotOutput("tic_spatial", height = "320px")
          ),

          conditionalPanel(
            condition = "input.bg_method == 'kmeans'",
            fluidRow(
              column(4, numericInput("bg_k", "K",
                                     value = 8, min = 2, max = 20)),
              column(4, numericInput("bg_seed", "seed", value = 42)),
              column(4, br(),
                     actionButton("run_kmeans_preview",
                                  "Run K-means preview", width = "100%"))
            ),
            uiOutput("tissue_cluster_ui"),
            plotOutput("kmeans_spatial", height = "420px")
          ),

          hr(),
          actionButton("apply_s4", "Apply & Save (commit background removal)",
                       class = "btn-success", width = "100%"),
          br(), br(),
          verbatimTextOutput("log_s4")
        ),

        # ---- Step 5 ----
        step_panel("s5", "5. SSC", "s5",
          fluidRow(
            column(4, numericInput("ssc_k", "k",
                                   value = cfg$clustering$r * 0 + 20,
                                   min = 2, max = 50)),
            column(4, numericInput("ssc_s", "s", value = 1, min = 0, step = 0.5)),
            column(4, numericInput("ssc_r", "r",
                                   value = cfg$clustering$r, min = 1, max = 5))
          ),
          actionButton("run_s5", "Run / Rerun SSC",
                       class = "btn-primary", width = "100%"),
          br(), br(),
          plotOutput("ssc_plot", height = "500px"),
          verbatimTextOutput("log_s5")
        ),

        # ---- Step 6 ----
        step_panel("s6", "6. Region", "s6",
          fluidRow(
            column(6, textInput("region_name", "Region name",
                                value = "Brain")),
            column(6, br(),
                   actionButton("save_region",
                                "Save region & extract mean spectrum",
                                class = "btn-success", width = "100%"))
          ),
          conditionalPanel(
            condition = "input.mode == 'NEG'",
            checkboxInput("reuse_pos", "Reuse POS region coordinates", value = TRUE)
          ),
          hr(),
          uiOutput("region_cluster_ui"),
          fluidRow(
            column(6, checkboxInput("region_use_x", "Restrict X range", value = FALSE),
                   conditionalPanel("input.region_use_x",
                     sliderInput("region_x", "x", min = 0, max = 1000,
                                 value = c(0, 1000)))),
            column(6, checkboxInput("region_use_y", "Restrict Y range", value = FALSE),
                   conditionalPanel("input.region_use_y",
                     sliderInput("region_y", "y", min = 0, max = 1000,
                                 value = c(0, 1000))))
          ),
          plotOutput("region_preview", height = "500px"),
          verbatimTextOutput("log_s6")
        ),

        # =========================================================
        # Phase B
        # =========================================================
        tabPanel("Phase B",
          guide_box("phaseB"),
          hr(),
          h4("Phase A completion status"),
          tableOutput("phase_a_status_table"),
          hr(),
          h4("Comparisons ready"),
          tableOutput("comparison_status_table"),
          hr(),
          fluidRow(
            column(4, actionButton("run_s7", "7. logFC",
                                   class = "btn-primary", width = "100%")),
            column(4, actionButton("run_s8", "8. Artifact filter",
                                   class = "btn-primary", width = "100%")),
            column(4, actionButton("run_s9", "9. Mummichog",
                                   class = "btn-primary", width = "100%"))
          ),
          br(),
          actionButton("run_phaseB_all", "Run all of Phase B",
                       class = "btn-success", width = "100%"),
          br(), br(),
          verbatimTextOutput("log_phaseB")
        ),

        tabPanel("Sessions", guide_box("session"),
                 hr(),
                 tableOutput("all_sessions_table"))
      )
    )
  )
)
