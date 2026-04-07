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
  titlePanel("Zebrafish MSI Pipeline"),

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

        # ---- Upload & groups ----
        tabPanel("Files & Groups",
          fluidRow(
            column(7,
              h4("Pick imzML files from the machine running Shiny"),
              helpText("Zero-copy: only the file PATH is sent back, the ",
                       "imzML + ibd stay where they are. Cardinal will read ",
                       "them in place. Both .imzML and .ibd must sit next to ",
                       "each other with the same base name."),
              if (requireNamespace("shinyFiles", quietly = TRUE))
                shinyFiles::shinyFilesButton(
                  "pick_files", "Browse files",
                  title   = "Select imzML files",
                  multiple = TRUE,
                  class   = "btn-primary")
              else
                helpText("(install.packages('shinyFiles') to enable the ",
                         "server-side file picker)"),
              br(), br(),
              h5("Or paste an absolute path"),
              fluidRow(
                column(9, textInput("manual_path", NULL,
                                    placeholder = "/abs/path/to/file.imzML")),
                column(3, actionButton("add_manual_path", "Add",
                                       width = "100%"))
              ),
              br(),
              actionButton("clear_uploads", "Clear list",
                           class = "btn-warning"),
              br(), br(),
              verbatimTextOutput("upload_status"),
              hr(),
              h4("Detected samples"),
              uiOutput("upload_registry_ui"),
              br(),
              fluidRow(
                column(6, actionButton("register_uploads",
                                       "Register samples",
                                       class = "btn-success",
                                       width = "100%")),
                column(6, actionButton("gen_comparisons",
                                       "Generate comparisons from groups",
                                       class = "btn-primary",
                                       width = "100%"))
              ),
              hr(),
              h4("Active sample registry"),
              tableOutput("active_registry_table"),
              hr(),
              h4("Active comparisons"),
              tableOutput("active_comparisons_table")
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
