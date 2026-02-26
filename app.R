# =============================================================================
# Sphingolipid Analysis Pipeline  –  R Shiny Application
# =============================================================================
# Run with:  shiny::runApp("sphingolipid_shiny")
# Or:        shiny::runApp("app.R")
#
# Dependencies:  see install_packages.R
# =============================================================================

# ---- Source modules --------------------------------------------------------
source("R/sphingolipid_species.R")
source("R/data_processing.R")
source("R/statistical_tests.R")
source("R/visualization.R")
source("R/report_generation.R")

# ---- Load required packages ------------------------------------------------
suppressPackageStartupMessages({
  library(shiny)
  library(DT)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

has_bslib    <- requireNamespace("bslib",    quietly = TRUE)
has_openxlsx <- requireNamespace("openxlsx", quietly = TRUE)
has_zip      <- requireNamespace("zip",      quietly = TRUE)

if (has_bslib) library(bslib)

# =============================================================================
# UI
# =============================================================================

ui <- if (has_bslib) {
  bslib::page_sidebar(
    title = "\U0001F9EC Sphingolipid Analysis Pipeline",
    theme = bslib::bs_theme(version = 5, bootswatch = "flatly",
                             base_font = bslib::font_google("Inter")),
    
    # ---- Sidebar ----
    sidebar = bslib::sidebar(
      width = 280,
      tags$h5("\u2699\ufe0f Settings", style = "font-weight:600;"),
      
      tags$h6("\U0001F4CA Detection Limits"),
      numericInput("lod_value", "Fallback LOD (ng/mL)",
                   value = 1.0, min = 0, max = 100, step = 0.5),
      selectInput("lod_handling", "Below LOD handling",
                  choices = c(
                    "LOD value"  = "lod",
                    "LOD/2"      = "half_lod",
                    "Zero"       = "zero",
                    "Min/2"      = "half_min",
                    "NaN (drop)" = "drop"
                  ), selected = "half_lod"),
      
      tags$h6("\U0001F4C8 Analysis"),
      sliderInput("alpha", "Significance (\u03b1)", 0.01, 0.10, 0.05, 0.01),
      selectInput("plot_type", "Plot type",
                  choices = c("Box" = "box", "Violin" = "violin", "Bar" = "bar"),
                  selected = "box"),
      checkboxInput("show_points", "Show data points", TRUE),
      
      tags$h6("\U0001F3A8 Appearance"),
      selectInput("color_palette", "Color palette",
                  choices = c(
                    "Set2 (Soft pastels)"       = "Set2",
                    "Set1 (Bold primary)"        = "Set1",
                    "Paired (Light/dark)"        = "Paired",
                    "Dark2 (Darker pastels)"     = "Dark2",
                    "Colorblind-friendly"        = "colorblind",
                    "Tab10 (Matplotlib default)" = "tab10",
                    "Pastel1 (Very soft)"        = "Pastel1",
                    "Accent (High contrast)"     = "Accent"
                  ), selected = "Set2"),
      selectInput("plot_style", "Plot background",
                  choices = c(
                    "White with grid"  = "whitegrid",
                    "Clean white"      = "white",
                    "Gray with grid"   = "darkgrid",
                    "White with ticks" = "ticks"
                  ), selected = "whitegrid")
    ),
    
    # ---- Main content ----
    tags$h4("\U0001F9EC Sphingolipid Analysis Pipeline"),
    fileInput("data_file", "Upload Excel / ODS file",
              accept = c(".xlsx", ".xls", ".ods"),
              placeholder = "No file selected",
              buttonLabel = "Browse"),

    # Sheet selector (dynamic, appears after file upload)
    uiOutput("sheet_selector_ui"),

    # Quality metrics row
    uiOutput("quality_metrics_ui"),
    
    # LOD info
    uiOutput("lod_info_ui"),
    
    # Tabs
    uiOutput("main_tabs_ui")
  )
} else {
  # Fallback: plain Shiny UI
  fluidPage(
    titlePanel("\U0001F9EC Sphingolipid Analysis Pipeline"),
    sidebarLayout(
      sidebarPanel(
        h5("\u2699\ufe0f Settings"),
        numericInput("lod_value", "Fallback LOD (ng/mL)", 1.0, 0, 100, 0.5),
        selectInput("lod_handling", "Below LOD handling",
                    choices = c("LOD value"="lod","LOD/2"="half_lod",
                                "Zero"="zero","Min/2"="half_min","NaN"="drop"),
                    selected = "half_lod"),
        sliderInput("alpha", "Significance (α)", 0.01, 0.10, 0.05, 0.01),
        selectInput("plot_type", "Plot type",
                    c("Box"="box","Violin"="violin","Bar"="bar")),
        checkboxInput("show_points", "Show data points", TRUE),
        selectInput("color_palette", "Color palette",
                    c("Set2","Set1","Paired","Dark2","colorblind","tab10"),
                    selected="Set2"),
        selectInput("plot_style", "Plot style",
                    c("White+grid"="whitegrid","Clean white"="white",
                      "Gray+grid"="darkgrid","Ticks"="ticks"),
                    selected="whitegrid")
      ),
      mainPanel(
        fileInput("data_file", "Upload Excel / ODS file",
                  accept = c(".xlsx",".xls",".ods")),
        uiOutput("sheet_selector_ui"),
        uiOutput("quality_metrics_ui"),
        uiOutput("lod_info_ui"),
        uiOutput("main_tabs_ui")
      )
    )
  )
}

# =============================================================================
# Server
# =============================================================================

server <- function(input, output, session) {
  
  # ------------------------------------------------------------------
  # Reactive: sheet names from uploaded file
  # ------------------------------------------------------------------
  sheet_info <- reactive({
    req(input$data_file)
    tryCatch(
      get_sample_sheets(input$data_file$datapath),
      error = function(e) NULL
    )
  })

  # ------------------------------------------------------------------
  # Dynamic UI: sheet selector (appears after file upload)
  # ------------------------------------------------------------------
  output$sheet_selector_ui <- renderUI({
    info <- sheet_info()
    req(info)

    sheets <- info$sample_sheets

    if (length(sheets) <= 1) {
      sheet_label <- if (length(sheets) == 1) sheets[1] else "N/A"
      return(tags$p(class = "text-muted small",
                    tags$strong("Sheet: "), sheet_label))
    }

    selectInput("selected_sheet", "Select data sheet",
                choices  = sheets,
                selected = info$best_sheet)
  })

  # ------------------------------------------------------------------
  # Reactive: processed data  (re-runs when file, sheet, or LOD settings change)
  # ------------------------------------------------------------------
  processed_data <- reactive({
    req(input$data_file)
    info <- sheet_info()
    req(info)

    # Use dropdown selection, or fall back to best_sheet / single sheet
    chosen_sheet <- if (!is.null(input$selected_sheet)) {
      input$selected_sheet
    } else if (length(info$sample_sheets) == 1) {
      info$sample_sheets[1]
    } else {
      info$best_sheet
    }

    withProgress(message = "Processing data...", value = 0.3, {
      tryCatch({
        result <- load_and_process(
          filepath     = input$data_file$datapath,
          lod_handling = input$lod_handling,
          lod_value    = input$lod_value,
          sheet_name   = chosen_sheet
        )
        incProgress(0.7)
        result
      }, error = function(e) {
        showNotification(paste("Error loading file:", conditionMessage(e)),
                         type = "error", duration = 10)
        NULL
      })
    })
  })
  
  # ------------------------------------------------------------------
  # Reactive: statistics  (re-runs when processed data OR alpha changes)
  # ------------------------------------------------------------------
  analysis_results <- reactive({
    req(processed_data())
    processed <- processed_data()
    group_col <- processed$structure$group_col
    req(group_col)
    
    withProgress(message = "Computing statistics...", value = 0, {
      n_factors   <- processed$structure$n_factors %||% 0L
      factors     <- processed$structure$factors %||% list()
      is_twoway   <- (n_factors >= 2 && length(factors) >= 2)
      
      results <- list(is_twoway = is_twoway,
                      individual_sl_results = list(),
                      totals_results        = list(),
                      ratios_results        = list(),
                      percentages_results   = list(),
                      twoway_individual_sl  = list(),
                      twoway_totals         = list(),
                      twoway_ratios         = list(),
                      twoway_percentages    = list(),
                      factor_a_name = "",
                      factor_b_name = "",
                      factor_a_col  = "",
                      factor_b_col  = "")
      
      alpha    <- input$alpha
      sl_cols  <- processed$structure$sphingolipid_cols
      tot_cols <- colnames(processed$totals)
      rat_cols <- colnames(processed$ratios)
      pct_cols <- colnames(processed$percentages)
      
      if (is_twoway) {
        factor_names <- names(factors)
        fa_col       <- factors[[factor_names[1]]]
        fb_col       <- factors[[factor_names[2]]]
        fa_name      <- factor_names[1]
        fb_name      <- factor_names[2]
        
        results$factor_a_col  <- fa_col
        results$factor_b_col  <- fb_col
        results$factor_a_name <- fa_name
        results$factor_b_name <- fb_name
        
        # Build data frame for analysis
        df_full <- cbind(
          processed$sample_data[, c(fa_col, fb_col), drop=FALSE],
          processed$concentrations,
          processed$totals,
          processed$ratios,
          processed$percentages
        )
        
        incProgress(0.1, detail = "Two-way ANOVA: individual SLs")
        results$twoway_individual_sl <- run_batch_twoway(df_full, sl_cols, fa_col, fb_col, alpha)
        
        incProgress(0.3, detail = "Two-way ANOVA: totals")
        results$twoway_totals <- run_batch_twoway(df_full, tot_cols, fa_col, fb_col, alpha)
        
        incProgress(0.5, detail = "Two-way ANOVA: ratios")
        results$twoway_ratios <- run_batch_twoway(df_full, rat_cols, fa_col, fb_col, alpha)
        
        incProgress(0.7, detail = "Two-way ANOVA: percentages")
        results$twoway_percentages <- run_batch_twoway(df_full, pct_cols, fa_col, fb_col, alpha)
        
      } else {
        df_sample <- processed$sample_data
        
        # Combine all columns
        df_full <- cbind(df_sample,
                          processed$concentrations[, sl_cols, drop=FALSE],
                          processed$totals,
                          processed$ratios,
                          processed$percentages)
        # Remove duplicate columns
        df_full <- df_full[, !duplicated(colnames(df_full))]
        
        incProgress(0.1, detail = "Individual sphingolipids")
        results$individual_sl_results <-
          run_batch_analysis(df_full, sl_cols, group_col, alpha)
        
        incProgress(0.4, detail = "Totals")
        results$totals_results <-
          run_batch_analysis(df_full, tot_cols, group_col, alpha)
        
        incProgress(0.6, detail = "Ratios")
        results$ratios_results <-
          run_batch_analysis(df_full, rat_cols, group_col, alpha)
        
        incProgress(0.8, detail = "Percentages")
        results$percentages_results <-
          run_batch_analysis(df_full, pct_cols, group_col, alpha)
      }
      
      incProgress(1, detail = "Done")
      results
    })
  })
  
  # ------------------------------------------------------------------
  # Quality metrics bar
  # ------------------------------------------------------------------
  output$quality_metrics_ui <- renderUI({
    req(processed_data())
    q <- validate_data_quality(processed_data())
    
    if (has_bslib) {
      bslib::layout_columns(
        col_widths = c(4, 4, 4),
        bslib::value_box("Samples",         q$n_samples,                  theme="primary"),
        bslib::value_box("Sphingolipids",   q$n_sphingolipids_detected,   theme="info"),
        bslib::value_box("Groups",          q$n_groups %||% "N/A",        theme="success")
      )
    } else {
      fluidRow(
        column(4, wellPanel(h4(q$n_samples),                p("Samples"))),
        column(4, wellPanel(h4(q$n_sphingolipids_detected), p("Sphingolipids"))),
        column(4, wellPanel(h4(q$n_groups %||% "N/A"),      p("Groups")))
      )
    }
  })
  
  # ------------------------------------------------------------------
  # LOD info strip + expander
  # ------------------------------------------------------------------
  output$lod_info_ui <- renderUI({
    req(processed_data())
    pd <- processed_data()
    lod_src  <- pd$structure$lod_source
    n_lods   <- length(pd$structure$analyte_lods)
    lod_disp <- c(lod="LOD value", half_lod="LOD/2", zero="Zero",
                  half_min="Min/2", drop="NaN")
    lod_lab  <- lod_disp[input$lod_handling] %||% input$lod_handling
    
    caption_txt <- if (lod_src == "standards") {
      sprintf("\U0001F4CA LODs: Auto-detected from standard curves (%d analytes) | Below LOD → %s | \u03b1 = %.2f",
              n_lods, lod_lab, input$alpha)
    } else {
      sprintf("\U0001F4CA LODs: Default (%.1f ng/mL) | Below LOD → %s | \u03b1 = %.2f",
              input$lod_value, lod_lab, input$alpha)
    }
    
    # Two-way design notice
    n_fac <- pd$structure$n_factors %||% 0L
    twoway_note <- if (n_fac >= 2) {
      fac_names <- names(pd$structure$factors)
      fac_src   <- pd$structure$factor_source
      tags$div(class = "alert alert-info mt-2",
               tags$strong("Two-Way Design Detected: "),
               sprintf("%s \u00d7 %s (from %s)",
                       fac_names[1], fac_names[2],
                       gsub("_", " ", fac_src)))
    } else NULL
    
    tagList(
      tags$p(class="text-muted small mt-2", caption_txt),
      twoway_note,
      # LOD detail expander
      tags$details(
        tags$summary("\U0001F52C View Per-Analyte LODs"),
        DTOutput("lod_detail_table", width="100%")
      )
    )
  })
  
  output$lod_detail_table <- renderDT({
    req(processed_data())
    pd      <- processed_data()
    lods    <- pd$structure$analyte_lods
    counts  <- pd$structure$analyte_lod_counts %||% list()
    n_samp  <- nrow(pd$sample_data)
    
    df <- data.frame(
      Analyte      = names(lods),
      LOD_ng_per_mL = round(unlist(lods), 3),
      Below_LOD    = sapply(names(lods), function(a) counts[[a]] %||% 0L),
      Pct_Replaced = paste0(round(sapply(names(lods), function(a) {
        (counts[[a]] %||% 0L) / n_samp * 100
      }), 1), "%"),
      stringsAsFactors = FALSE
    )
    
    datatable(df, rownames=FALSE, options=list(pageLength=15, dom="ltp"),
              class="table-sm table-striped")
  })
  
  # ------------------------------------------------------------------
  # Main tabs
  # ------------------------------------------------------------------
  output$main_tabs_ui <- renderUI({
    if (is.null(input$data_file)) {
      # No file uploaded – show welcome / expected input format
      tagList(
        hr(),
        h4("\U0001F4CB Expected Input Format"),
        h5("Sample sheet"),
        tags$ul(
          tags$li("Rows: Samples | Columns: Sphingolipid species"),
          tags$li("First column(s): Sample ID, Group/Type"),
          tags$li("Values: Concentrations (typically ng/mL)"),
          tags$li('Below LOD: Can be "-----", "LOD", "BLQ", "ND", etc.')
        ),
        tags$p(tags$strong('For Multiple Independent Variables add "Factor_" prefix')),
        h5("Example (one-way):"),
        tableOutput("example_table_1"),
        h5("Example (two-way with Factor_ prefix):"),
        tableOutput("example_table_2"),
        h5("LC-MS sheet"),
        tags$ul(
          tags$li("First rows: Standard curve rows (Std 1 ngmL, Std 3 ngmL, ...)"),
          tags$li('Column "Data Filename", then sphingolipid species columns')
        ),
        tags$div(class="alert alert-info",
          tags$strong("\U0001F4A1 Auto-Detection: "),
          "Sphingolipid columns and group assignments are auto-detected. ",
          "Per-analyte LODs are extracted from standard curves in the LC-MS sheet."
        )
      )
    } else {
      # File uploaded – require processed data then show analysis tabs
      req(processed_data())
      tagList(
        hr(),
        tabsetPanel(
          tabPanel("\U0001F4C8 Concentrations", concentrations_tab_ui("conc")),
          tabPanel("\U0001F4CA Totals",          totals_tab_ui("tots")),
          tabPanel("\U0001F4C9 Percentages",     percentages_tab_ui("pct")),
          tabPanel("\U0001F522 Ratios",          ratios_tab_ui("rat")),
          tabPanel("\U0001F4CA Statistics",      statistics_tab_ui("stats")),
          tabPanel("\U0001F4BE Export",          export_tab_ui("exp"))
        )
      )
    }
  })
  
  # ================================================================
  # CONCENTRATIONS TAB
  # ================================================================
  concentrations_tab_ui <- function(id) {
    ns <- NS(id)
    tagList(
      h4("Individual Sphingolipid Concentrations"),
      fluidRow(
        column(4, selectInput("conc_quick", "Quick select",
                              c("Top 10","Significant","Ceramides","Sphingomyelins","Custom"),
                              selected = "Top 10")),
        column(5, conditionalPanel(
          "input.conc_quick == 'Custom'",
          uiOutput("conc_custom_select_ui")
        )),
        column(3, checkboxInput("conc_log", "Log\u2081\u2080 scale", FALSE))
      ),
      uiOutput("conc_twoway_notice"),
      uiOutput("conc_plot_ui"),
      uiOutput("conc_interaction_ui"),
      uiOutput("conc_stats_ui")
    )
  }
  
  output$conc_custom_select_ui <- renderUI({
    req(processed_data())
    selectizeInput("conc_custom", "Select sphingolipids",
                   choices  = processed_data()$structure$sphingolipid_cols,
                   selected = head(processed_data()$structure$sphingolipid_cols, 5),
                   multiple = TRUE)
  })
  
  conc_selected <- reactive({
    req(processed_data(), analysis_results())
    pd    <- processed_data()
    res   <- analysis_results()
    avail <- pd$structure$sphingolipid_cols
    alpha_val <- input$alpha
    
    switch(input$conc_quick,
      "Top 10"       = {
        means <- colMeans(pd$concentrations[, avail, drop=FALSE], na.rm=TRUE)
        head(names(sort(means, decreasing=TRUE)), 10)
      },
      "Significant"  = {
        if (res$is_twoway) {
          sig <- Filter(function(r) {
            tw <- r$twoway_result
            (!is.na(tw$factor_a_pvalue) && tw$factor_a_pvalue < alpha_val) ||
              (!is.na(tw$factor_b_pvalue) && tw$factor_b_pvalue < alpha_val) ||
              (!is.na(tw$interaction_pvalue) && tw$interaction_pvalue < alpha_val)
          }, res$twoway_individual_sl)
          head(names(sig), 10)
        } else {
          sig <- Filter(function(r) isTRUE(r$main_test$significant),
                        res$individual_sl_results)
          head(names(sig), 10)
        }
      },
      "Ceramides"    = intersect(get_ceramides(),    avail)[1:min(10, length(intersect(get_ceramides(), avail)))],
      "Sphingomyelins" = intersect(get_sphingomyelins(), avail)[1:min(10, length(intersect(get_sphingomyelins(), avail)))],
      "Custom"       = input$conc_custom %||% head(avail, 5)
    )
  })
  
  output$conc_twoway_notice <- renderUI({
    req(analysis_results())
    res <- analysis_results()
    if (res$is_twoway) {
      tags$p(class="text-info",
             tags$strong("Two-way ANOVA: "),
             sprintf("%s \u00d7 %s", res$factor_a_name, res$factor_b_name))
    }
  })
  
  output$conc_plot_ui <- renderUI({
    n <- length(conc_selected())
    nrows <- ceiling(max(n, 1) / 3)
    h <- max(nrows * 300, 400)
    plotOutput("conc_plot", height = paste0(h, "px"))
  })

  output$conc_plot <- renderPlot({
    req(processed_data(), analysis_results(), conc_selected())
    pd   <- processed_data()
    res  <- analysis_results()
    sel  <- conc_selected()
    if (length(sel) == 0) return()
    
    df <- pd$sample_data
    for (c in sel) {
      if (c %in% colnames(pd$concentrations)) df[[c]] <- pd$concentrations[[c]]
    }
    df <- df[!is.na(df[[pd$structure$group_col]]) &
               as.character(df[[pd$structure$group_col]]) != "nan", ]
    
    if (res$is_twoway) {
      tw_stats <- res$twoway_individual_sl[sel]
      plot_twoway_multi_panel(
        data          = df,
        value_cols    = sel,
        factor_a_col  = res$factor_a_col,
        factor_b_col  = res$factor_b_col,
        twoway_results = tw_stats,
        ncols         = 3,
        factor_a_name = res$factor_a_name,
        factor_b_name = res$factor_b_name,
        ylabel        = "Concentration (ng/mL)",
        show_points   = input$show_points,
        palette       = input$color_palette,
        style         = input$plot_style
      )
    } else {
      stats_d <- res$individual_sl_results[sel]
      plot_multi_panel(
        data         = df,
        value_cols   = sel,
        group_col    = pd$structure$group_col,
        stats_results = stats_d,
        ncols        = 3,
        plot_type    = input$plot_type,
        log_scale    = input$conc_log,
        show_points  = input$show_points,
        ylabel       = "Concentration (ng/mL)",
        palette      = input$color_palette,
        style        = input$plot_style
      )
    }
  }, res = 96)
  
  output$conc_interaction_ui <- renderUI({
    req(analysis_results())
    if (!analysis_results()$is_twoway) return(NULL)
    n <- length(conc_selected())
    nrows <- ceiling(max(n, 1) / 3)
    h <- max(nrows * 300, 400)
    tagList(
      tags$h4("Interaction Plots"),
      plotOutput("conc_interaction_plot", height = paste0(h, "px"))
    )
  })
  
  output$conc_interaction_plot <- renderPlot({
    req(processed_data(), analysis_results(), conc_selected())
    pd <- processed_data(); res <- analysis_results(); sel <- conc_selected()
    if (!res$is_twoway || length(sel) == 0) return()
    df <- pd$sample_data
    for (c in sel) if (c %in% colnames(pd$concentrations)) df[[c]] <- pd$concentrations[[c]]
    df <- df[!is.na(df[[res$factor_a_col]]) & !is.na(df[[res$factor_b_col]]) &
               as.character(df[[res$factor_a_col]]) != "nan" &
               as.character(df[[res$factor_b_col]]) != "nan", ]
    plot_twoway_interaction_multi_panel(
      data=df, value_cols=sel,
      factor_a_col=res$factor_a_col, factor_b_col=res$factor_b_col,
      twoway_results=res$twoway_individual_sl[sel], ncols=3,
      factor_a_name=res$factor_a_name, factor_b_name=res$factor_b_name,
      ylabel="Concentration (ng/mL)", palette=input$color_palette, style=input$plot_style)
  }, res=96)
  
  output$conc_stats_ui <- renderUI({
    req(analysis_results())
    res <- analysis_results()
    tags$details(
      tags$summary("\U0001F4CA Statistical Summary"),
      if (res$is_twoway)
        DTOutput("conc_twoway_stats_table")
      else
        DTOutput("conc_oneway_stats_table")
    )
  })
  
  output$conc_oneway_stats_table <- renderDT({
    req(analysis_results(), conc_selected())
    res <- analysis_results(); sel <- conc_selected()
    df  <- get_significant_differences_summary(res$individual_sl_results[sel])
    datatable(df, rownames=FALSE, options=list(dom="ltp", pageLength=20),
              class="table-sm table-striped")
  })
  
  output$conc_twoway_stats_table <- renderDT({
    req(analysis_results(), conc_selected())
    res <- analysis_results(); sel <- conc_selected()
    df  <- get_twoway_differences_summary(res$twoway_individual_sl[sel])
    datatable(df, rownames=FALSE, options=list(dom="ltp", pageLength=20),
              class="table-sm table-striped")
  })
  
  # ================================================================
  # TOTALS TAB
  # ================================================================
  totals_tab_ui <- function(id) {
    tagList(
      h4("Sphingolipid Class Totals"),
      checkboxInput("tots_log", "Log\u2081\u2080 scale", FALSE),
      uiOutput("tots_plot_ui"),
      tags$details(
        tags$summary("\U0001F4CA Statistical Summary"),
        DTOutput("tots_stats_table")
      )
    )
  }
  
  output$tots_plot_ui <- renderUI({
    req(processed_data())
    key_tots <- c("total_all","total_ceramides","total_dihydroceramides",
                  "total_sphingomyelins","sphingoid_bases","sphingoid_base_phosphates",
                  "very_long_chain","long_chain")
    n <- length(intersect(key_tots, colnames(processed_data()$totals)))
    nrows <- ceiling(max(n, 1) / 3)
    h <- max(nrows * 300, 400)
    plotOutput("tots_plot", height = paste0(h, "px"))
  })

  output$tots_plot <- renderPlot({
    req(processed_data(), analysis_results())
    pd  <- processed_data()
    res <- analysis_results()

    key_tots <- c("total_all","total_ceramides","total_dihydroceramides",
                  "total_sphingomyelins","sphingoid_bases","sphingoid_base_phosphates",
                  "very_long_chain","long_chain")
    avail <- intersect(key_tots, colnames(pd$totals))
    if (length(avail) == 0) return()
    
    df <- cbind(pd$sample_data[, pd$structure$group_col, drop=FALSE],
                pd$totals[, avail, drop=FALSE])
    df <- df[!is.na(df[[pd$structure$group_col]]), ]
    
    if (res$is_twoway) {
      tot_df <- cbind(
        pd$sample_data[, c(res$factor_a_col, res$factor_b_col), drop=FALSE],
        pd$totals[, avail, drop=FALSE]
      )
      tot_df <- tot_df[!is.na(tot_df[[res$factor_a_col]]), ]
      plot_twoway_multi_panel(
        data=tot_df, value_cols=avail,
        factor_a_col=res$factor_a_col, factor_b_col=res$factor_b_col,
        twoway_results=res$twoway_totals[avail],
        ncols=3, factor_a_name=res$factor_a_name, factor_b_name=res$factor_b_name,
        ylabel="Total (ng/mL)", show_points=input$show_points,
        palette=input$color_palette, style=input$plot_style)
    } else {
      plot_multi_panel(
        data=df, value_cols=avail, group_col=pd$structure$group_col,
        stats_results=res$totals_results[avail],
        ncols=3, plot_type=input$plot_type, log_scale=input$tots_log,
        show_points=input$show_points, ylabel="Total (ng/mL)",
        palette=input$color_palette, style=input$plot_style)
    }
  }, res=96)
  
  output$tots_stats_table <- renderDT({
    req(analysis_results())
    res <- analysis_results()
    df  <- if (res$is_twoway)
             get_twoway_differences_summary(res$twoway_totals)
           else
             get_significant_differences_summary(res$totals_results)
    datatable(df, rownames=FALSE, options=list(dom="ltp"), class="table-sm table-striped")
  })
  
  # ================================================================
  # PERCENTAGES TAB
  # ================================================================
  percentages_tab_ui <- function(id) {
    tagList(
      h4("Sphingolipid Pool Composition (%)"),
      tags$p(class="text-muted", "Percentage of total pool per species, compared across groups"),
      fluidRow(
        column(4, selectInput("pct_quick", "Quick select",
                              c("Top 10 by mean %","Significant","Ceramides",
                                "Dihydroceramides","Sphingomyelins","Very Long Chain","Custom"),
                              selected="Top 10 by mean %")),
        column(5, conditionalPanel(
          "input.pct_quick == 'Custom'",
          uiOutput("pct_custom_ui")
        ))
      ),
      uiOutput("pct_sig_banner"),
      h5("Statistical Comparison by Group"),
      uiOutput("pct_plot_ui"),
      hr(),
      h5("Pool Composition – Pie Charts"),
      uiOutput("pct_pie_plot_ui"),
      hr(),
      h5("Pool Composition – Bar Comparison"),
      plotOutput("pct_bars_plot",  height="500px"),
      hr(),
      h5("Stacked Composition View"),
      plotOutput("pct_stack_plot", height="400px"),
      tags$details(
        tags$summary("\U0001F4CA Statistical Summary"),
        DTOutput("pct_stats_table")
      ),
      tags$details(
        tags$summary("\U0001F4C8 Group Mean Percentages"),
        DTOutput("pct_means_table")
      ),
      tags$details(
        tags$summary("\U0001F4CB View percentage data"),
        DTOutput("pct_raw_table")
      )
    )
  }
  
  output$pct_custom_ui <- renderUI({
    req(processed_data())
    pct_cols <- colnames(processed_data()$percentages)
    sl_names <- sub("_pct$","", pct_cols)
    selectizeInput("pct_custom_sel", "Select sphingolipids",
                   choices=sl_names, selected=head(sl_names,5), multiple=TRUE)
  })
  
  pct_selected_cols <- reactive({
    req(processed_data(), analysis_results())
    pd       <- processed_data()
    res      <- analysis_results()
    pct_df   <- pd$percentages
    pct_cols <- colnames(pct_df)
    alpha_v  <- input$alpha
    
    switch(input$pct_quick,
      "Top 10 by mean %" = {
        means <- colMeans(pct_df, na.rm=TRUE)
        head(names(sort(means, decreasing=TRUE)), 10)
      },
      "Significant" = {
        if (res$is_twoway) {
          sig <- Filter(function(r) {
            tw <- r$twoway_result
            (!is.na(tw$factor_a_pvalue) && tw$factor_a_pvalue < alpha_v) ||
              (!is.na(tw$factor_b_pvalue) && tw$factor_b_pvalue < alpha_v) ||
              (!is.na(tw$interaction_pvalue) && tw$interaction_pvalue < alpha_v)
          }, res$twoway_percentages)
          head(names(sig), 10)
        } else {
          sig <- Filter(function(r) isTRUE(r$main_test$significant), res$percentages_results)
          head(names(sig), 10)
        }
      },
      "Ceramides"       = intersect(paste0(get_ceramides(),"_pct"),    pct_cols),
      "Dihydroceramides"= intersect(paste0(get_dihydroceramides(),"_pct"), pct_cols),
      "Sphingomyelins"  = intersect(paste0(get_sphingomyelins(),"_pct"), pct_cols),
      "Very Long Chain" = intersect(paste0(get_very_long_chain(),"_pct"), pct_cols),
      "Custom"          = {
        sel_sls  <- input$pct_custom_sel %||% head(sub("_pct$","",pct_cols),5)
        paste0(sel_sls, "_pct")
      }
    )
  })
  
  output$pct_sig_banner <- renderUI({
    req(pct_selected_cols(), analysis_results())
    res <- analysis_results(); sel <- pct_selected_cols()
    if (res$is_twoway) {
      sig <- names(Filter(function(r) {
        tw <- r$twoway_result; a <- tw$alpha
        (!is.na(tw$factor_a_pvalue) && tw$factor_a_pvalue < a) ||
          (!is.na(tw$factor_b_pvalue) && tw$factor_b_pvalue < a) ||
          (!is.na(tw$interaction_pvalue) && tw$interaction_pvalue < a)
      }, res$twoway_percentages[sel]))
    } else {
      sig <- names(Filter(function(r) isTRUE(r$main_test$significant),
                           res$percentages_results[sel]))
    }
    if (length(sig) > 0)
      tags$div(class="alert alert-success",
               tags$strong("Significant differences: "),
               paste(sub("_pct$","",sig), collapse=", "))
  })
  
  output$pct_plot_ui <- renderUI({
    n <- length(pct_selected_cols())
    nrows <- ceiling(max(n, 1) / 3)
    h <- max(nrows * 300, 400)
    plotOutput("pct_plot", height = paste0(h, "px"))
  })

  output$pct_plot <- renderPlot({
    req(processed_data(), analysis_results(), pct_selected_cols())
    pd <- processed_data(); res <- analysis_results()
    sel <- pct_selected_cols()
    if (length(sel) == 0) return()
    
    disp_cols <- setNames(sub("_pct$","",sel), sel)
    
    if (res$is_twoway) {
      fa_col <- res$factor_a_col; fb_col <- res$factor_b_col
      pct_data <- cbind(
        pd$sample_data[,c(fa_col,fb_col),drop=FALSE],
        pd$percentages[,sel,drop=FALSE]
      )
      colnames(pct_data)[colnames(pct_data) %in% sel] <- disp_cols
      tw_stats <- setNames(res$twoway_percentages[sel], disp_cols)
      plot_twoway_multi_panel(
        data=pct_data, value_cols=as.character(disp_cols),
        factor_a_col=fa_col, factor_b_col=fb_col, twoway_results=tw_stats, ncols=3,
        factor_a_name=res$factor_a_name, factor_b_name=res$factor_b_name,
        ylabel="% of Total SL", show_points=input$show_points,
        palette=input$color_palette, style=input$plot_style)
    } else {
      gc <- pd$structure$group_col
      pct_data <- cbind(pd$sample_data[,gc,drop=FALSE],
                         pd$percentages[,sel,drop=FALSE])
      colnames(pct_data)[colnames(pct_data) %in% sel] <- disp_cols
      stats_d <- setNames(res$percentages_results[sel], disp_cols)
      plot_multi_panel(
        data=pct_data, value_cols=as.character(disp_cols),
        group_col=gc, stats_results=stats_d, ncols=3,
        plot_type=input$plot_type, log_scale=FALSE,
        show_points=input$show_points, ylabel="% of Total SL",
        palette=input$color_palette, style=input$plot_style)
    }
  }, res=96)
  
  output$pct_pie_plot_ui <- renderUI({
    req(processed_data())
    gc <- processed_data()$structure$group_col
    n_groups <- length(unique(na.omit(processed_data()$sample_data[[gc]])))
    nrows <- ceiling(max(n_groups, 1) / 3)
    h <- max(nrows * 350, 400)
    plotOutput("pct_pie_plot", height = paste0(h, "px"))
  })

  output$pct_pie_plot <- renderPlot({
    req(processed_data())
    pd       <- processed_data()
    pct_cols <- head(names(sort(colMeans(pd$percentages, na.rm=TRUE), decreasing=TRUE)), 15)
    gc       <- pd$structure$group_col
    pie_df   <- cbind(pd$sample_data[,gc,drop=FALSE], pd$percentages[,pct_cols,drop=FALSE])
    plot_composition_pie_charts(pie_df, gc, pct_cols,
                                 palette=input$color_palette)
  }, res=96)
  
  output$pct_bars_plot <- renderPlot({
    req(processed_data())
    pd       <- processed_data()
    pct_cols <- head(names(sort(colMeans(pd$percentages, na.rm=TRUE), decreasing=TRUE)), 15)
    gc       <- pd$structure$group_col
    bar_df   <- cbind(pd$sample_data[,gc,drop=FALSE], pd$percentages[,pct_cols,drop=FALSE])
    plot_composition_horizontal_bars(bar_df, gc, pct_cols,
                                      palette=input$color_palette, style=input$plot_style)
  }, res=96)
  
  output$pct_stack_plot <- renderPlot({
    req(processed_data())
    pd       <- processed_data()
    pct_cols <- head(names(sort(colMeans(pd$percentages, na.rm=TRUE), decreasing=TRUE)), 12)
    gc       <- pd$structure$group_col
    stk_df   <- cbind(pd$sample_data[,gc,drop=FALSE], pd$percentages[,pct_cols,drop=FALSE])
    plot_composition_stacked_horizontal(stk_df, gc, pct_cols, style=input$plot_style)
  }, res=96)
  
  output$pct_stats_table <- renderDT({
    req(analysis_results(), pct_selected_cols())
    res <- analysis_results(); sel <- pct_selected_cols()
    df  <- if (res$is_twoway)
             get_twoway_differences_summary(res$twoway_percentages[sel])
           else
             get_significant_differences_summary(res$percentages_results[sel])
    datatable(df, rownames=FALSE, options=list(dom="ltp"), class="table-sm table-striped")
  })
  
  output$pct_means_table <- renderDT({
    req(processed_data(), pct_selected_cols())
    pd <- processed_data(); sel <- pct_selected_cols()
    gc <- pd$structure$group_col
    df <- cbind(pd$sample_data[,gc,drop=FALSE], pd$percentages[,sel,drop=FALSE])
    df_long <- df %>%
      pivot_longer(cols=all_of(sel), names_to="SL", values_to="Pct") %>%
      mutate(SL = sub("_pct$","",SL)) %>%
      group_by(.data[[gc]], SL) %>%
      summarise(Mean=round(mean(Pct,na.rm=TRUE),2),
                SD  =round(sd(Pct,na.rm=TRUE),2), .groups="drop") %>%
      pivot_wider(names_from=gc, values_from=c(Mean,SD))
    datatable(df_long, rownames=FALSE, options=list(dom="ltp"), class="table-sm table-striped")
  })
  
  output$pct_raw_table <- renderDT({
    req(processed_data(), pct_selected_cols())
    pd <- processed_data(); sel <- pct_selected_cols()
    gc <- pd$structure$group_col
    df <- cbind(pd$sample_data[,gc,drop=FALSE], pd$percentages[,sel,drop=FALSE])
    datatable(df, rownames=FALSE, options=list(pageLength=15, dom="ltp"),
              class="table-sm table-striped")
  })
  
  # ================================================================
  # RATIOS TAB
  # ================================================================
  ratios_tab_ui <- function(id) {
    tagList(
      h4("Clinical Ratios"),
      fluidRow(
        column(4, selectInput("rat_quick","Quick select",
                              c("All ratios","Significant only","Key ratios","Custom"),
                              selected="All ratios")),
        column(5, conditionalPanel("input.rat_quick == 'Custom'",
                                   uiOutput("rat_custom_ui"))),
        column(3, checkboxInput("rat_log","Log\u2081\u2080 scale", FALSE))
      ),
      uiOutput("rat_sig_banner"),
      uiOutput("rat_plot_ui"),
      uiOutput("rat_interaction_ui"),
      tags$details(
        tags$summary("\U0001F4CA Statistical Summary"),
        DTOutput("rat_stats_table")
      ),
      tags$details(
        tags$summary("\U0001F4C8 Group Mean Ratios"),
        DTOutput("rat_means_table")
      )
    )
  }
  
  output$rat_custom_ui <- renderUI({
    req(processed_data())
    avail <- colnames(processed_data()$ratios)
    selectizeInput("rat_custom_sel","Select ratios",
                   choices=avail, selected=head(avail,6), multiple=TRUE)
  })
  
  KEY_RATIOS <- c("C16_to_C24_Cer","C24_1_to_C24_0_Cer","Cer_to_DHC_C16",
                  "Cer_to_DHC_C24","SM_to_Cer_C16","S1P_to_Sph",
                  "very_long_to_long","very_long_to_medium","total_Cer_to_SM",
                  "total_Cer_to_DHC","saturated_to_unsaturated")
  
  rat_selected <- reactive({
    req(processed_data(), analysis_results())
    pd    <- processed_data()
    res   <- analysis_results()
    avail <- colnames(pd$ratios)[!apply(is.na(pd$ratios), 2, all)]
    alpha_v <- input$alpha
    
    switch(input$rat_quick,
      "All ratios"      = avail,
      "Significant only" = {
        if (res$is_twoway) {
          sig <- Filter(function(r) {
            tw <- r$twoway_result
            (!is.na(tw$factor_a_pvalue) && tw$factor_a_pvalue < alpha_v) ||
              (!is.na(tw$factor_b_pvalue) && tw$factor_b_pvalue < alpha_v) ||
              (!is.na(tw$interaction_pvalue) && tw$interaction_pvalue < alpha_v)
          }, res$twoway_ratios)
          if (length(sig) > 0) names(sig) else avail
        } else {
          sig <- Filter(function(r) isTRUE(r$main_test$significant), res$ratios_results)
          if (length(sig) > 0) names(sig) else avail
        }
      },
      "Key ratios"  = { kr <- intersect(KEY_RATIOS, avail); if (length(kr)>0) kr else avail },
      "Custom"      = input$rat_custom_sel %||% head(avail,6)
    )
  })
  
  output$rat_sig_banner <- renderUI({
    req(rat_selected(), analysis_results())
    res <- analysis_results(); sel <- rat_selected()
    if (res$is_twoway) {
      sig <- names(Filter(function(r) {
        tw <- r$twoway_result; a <- tw$alpha
        (!is.na(tw$factor_a_pvalue) && tw$factor_a_pvalue < a) ||
          (!is.na(tw$factor_b_pvalue) && tw$factor_b_pvalue < a) ||
          (!is.na(tw$interaction_pvalue) && tw$interaction_pvalue < a)
      }, res$twoway_ratios[sel]))
    } else {
      sig <- names(Filter(function(r) isTRUE(r$main_test$significant),
                           res$ratios_results[sel]))
    }
    if (length(sig) > 0)
      tags$div(class="alert alert-success",
               tags$strong("Significant differences: "), paste(sig, collapse=", "))
  })
  
  output$rat_plot_ui <- renderUI({
    n <- length(rat_selected())
    nrows <- ceiling(max(n, 1) / 3)
    h <- max(nrows * 300, 400)
    plotOutput("rat_plot", height = paste0(h, "px"))
  })

  output$rat_plot <- renderPlot({
    req(processed_data(), analysis_results(), rat_selected())
    pd <- processed_data(); res <- analysis_results(); sel <- rat_selected()
    if (length(sel) == 0) return()

    if (res$is_twoway) {
      rat_data <- cbind(
        pd$sample_data[,c(res$factor_a_col, res$factor_b_col),drop=FALSE],
        pd$ratios[,sel,drop=FALSE]
      )
      plot_twoway_multi_panel(
        data=rat_data, value_cols=sel,
        factor_a_col=res$factor_a_col, factor_b_col=res$factor_b_col,
        twoway_results=res$twoway_ratios[sel], ncols=3,
        factor_a_name=res$factor_a_name, factor_b_name=res$factor_b_name,
        ylabel="Ratio", show_points=input$show_points,
        palette=input$color_palette, style=input$plot_style)
    } else {
      gc <- pd$structure$group_col
      rat_data <- cbind(pd$sample_data[,gc,drop=FALSE], pd$ratios[,sel,drop=FALSE])
      rat_data <- rat_data[!is.na(rat_data[[gc]]), ]
      plot_multi_panel(
        data=rat_data, value_cols=sel, group_col=gc,
        stats_results=res$ratios_results[sel], ncols=3,
        plot_type=input$plot_type, log_scale=input$rat_log,
        show_points=input$show_points, ylabel="Ratio",
        palette=input$color_palette, style=input$plot_style)
    }
  }, res=96)
  
  output$rat_interaction_ui <- renderUI({
    req(analysis_results())
    if (!analysis_results()$is_twoway) return(NULL)
    n <- length(rat_selected())
    nrows <- ceiling(max(n, 1) / 3)
    h <- max(nrows * 300, 400)
    tagList(
      tags$h4("Interaction Plots"),
      plotOutput("rat_interaction_plot", height = paste0(h, "px"))
    )
  })
  
  output$rat_interaction_plot <- renderPlot({
    req(processed_data(), analysis_results(), rat_selected())
    pd <- processed_data(); res <- analysis_results(); sel <- rat_selected()
    if (!res$is_twoway || length(sel) == 0) return()
    rat_data <- cbind(pd$sample_data[,c(res$factor_a_col,res$factor_b_col),drop=FALSE],
                       pd$ratios[,sel,drop=FALSE])
    rat_data <- rat_data[!is.na(rat_data[[res$factor_a_col]]) & !is.na(rat_data[[res$factor_b_col]]) &
                           as.character(rat_data[[res$factor_a_col]]) != "nan" &
                           as.character(rat_data[[res$factor_b_col]]) != "nan", ]
    plot_twoway_interaction_multi_panel(
      data=rat_data, value_cols=sel,
      factor_a_col=res$factor_a_col, factor_b_col=res$factor_b_col,
      twoway_results=res$twoway_ratios[sel], ncols=3,
      factor_a_name=res$factor_a_name, factor_b_name=res$factor_b_name,
      ylabel="Ratio", palette=input$color_palette, style=input$plot_style)
  }, res=96)
  
  output$rat_stats_table <- renderDT({
    req(analysis_results(), rat_selected())
    res <- analysis_results(); sel <- rat_selected()
    df  <- if (res$is_twoway) get_twoway_differences_summary(res$twoway_ratios[sel])
           else                get_significant_differences_summary(res$ratios_results[sel])
    datatable(df, rownames=FALSE, options=list(dom="ltp"), class="table-sm table-striped")
  })
  
  output$rat_means_table <- renderDT({
    req(processed_data(), rat_selected())
    pd  <- processed_data(); sel <- rat_selected()
    gc  <- pd$structure$group_col
    df  <- cbind(pd$sample_data[,gc,drop=FALSE], pd$ratios[,sel,drop=FALSE])
    df  <- df[!is.na(df[[gc]]), ]
    df_long <- df %>%
      pivot_longer(cols=all_of(sel), names_to="Ratio", values_to="Value") %>%
      group_by(.data[[gc]], Ratio) %>%
      summarise(Mean=round(mean(Value,na.rm=TRUE),3),
                SD  =round(sd(Value,na.rm=TRUE),3),
                Median=round(median(Value,na.rm=TRUE),3), .groups="drop")
    datatable(df_long, rownames=FALSE, options=list(pageLength=15,dom="ltp"),
              class="table-sm table-striped")
  })
  
  # ================================================================
  # STATISTICS TAB
  # ================================================================
  statistics_tab_ui <- function(id) {
    tagList(
      h4("Statistics Summary"),
      uiOutput("stats_summary_ui"),
      hr(),
      h5("Totals"),             DTOutput("stats_totals_table"),
      hr(),
      h5("Individual Sphingolipids (Significant)"), DTOutput("stats_sl_table"),
      hr(),
      h5("Percentages (Significant)"),              DTOutput("stats_pct_table"),
      hr(),
      h5("Ratios"),                                  DTOutput("stats_ratios_table")
    )
  }
  
  output$stats_summary_ui <- renderUI({
    req(analysis_results())
    res <- analysis_results()
    
    count_sig_twoway <- function(lst) {
      sum(sapply(lst, function(r) {
        if (is.null(r)) return(FALSE)
        tw <- r$twoway_result
        (!is.na(tw$factor_a_pvalue) && tw$factor_a_pvalue < tw$alpha) ||
          (!is.na(tw$factor_b_pvalue) && tw$factor_b_pvalue < tw$alpha) ||
          (!is.na(tw$interaction_pvalue) && tw$interaction_pvalue < tw$alpha)
      }))
    }
    
    if (res$is_twoway) {
      sig_t <- count_sig_twoway(res$twoway_totals)
      sig_s <- count_sig_twoway(res$twoway_individual_sl)
      sig_p <- count_sig_twoway(res$twoway_percentages)
      sig_r <- count_sig_twoway(res$twoway_ratios)
      n_t <- length(res$twoway_totals); n_s <- length(res$twoway_individual_sl)
      n_p <- length(res$twoway_percentages); n_r <- length(res$twoway_ratios)
      design_label <- sprintf("Two-Way ANOVA (%s \u00d7 %s)", res$factor_a_name, res$factor_b_name)
    } else {
      sig_t <- sum(sapply(res$totals_results,        function(r) isTRUE(r$main_test$significant)))
      sig_s <- sum(sapply(res$individual_sl_results, function(r) isTRUE(r$main_test$significant)))
      sig_p <- sum(sapply(res$percentages_results,   function(r) isTRUE(r$main_test$significant)))
      sig_r <- sum(sapply(res$ratios_results,        function(r) isTRUE(r$main_test$significant)))
      n_t <- length(res$totals_results); n_s <- length(res$individual_sl_results)
      n_p <- length(res$percentages_results); n_r <- length(res$ratios_results)
      design_label <- "One-Way (ANOVA / Kruskal-Wallis)"
    }
    
    if (has_bslib) {
      tagList(
        tags$p(class="text-muted", tags$strong("Design: "), design_label),
        bslib::layout_columns(
          col_widths = c(3,3,3,3),
          bslib::value_box("Sig. Totals",      sprintf("%d/%d", sig_t, n_t), theme="primary"),
          bslib::value_box("Sig. SLs",         sprintf("%d/%d", sig_s, n_s), theme="info"),
          bslib::value_box("Sig. Percentages", sprintf("%d/%d", sig_p, n_p), theme="success"),
          bslib::value_box("Sig. Ratios",      sprintf("%d/%d", sig_r, n_r), theme="warning")
        )
      )
    } else {
      tagList(
        p(strong("Design: "), design_label),
        fluidRow(
          column(3, wellPanel(h4(sprintf("%d/%d", sig_t,n_t)), p("Sig. Totals"))),
          column(3, wellPanel(h4(sprintf("%d/%d", sig_s,n_s)), p("Sig. SLs"))),
          column(3, wellPanel(h4(sprintf("%d/%d", sig_p,n_p)), p("Sig. %"))),
          column(3, wellPanel(h4(sprintf("%d/%d", sig_r,n_r)), p("Sig. Ratios")))
        )
      )
    }
  })
  
  output$stats_totals_table <- renderDT({
    req(analysis_results())
    res <- analysis_results()
    df  <- if (res$is_twoway) get_twoway_differences_summary(res$twoway_totals)
           else                get_significant_differences_summary(res$totals_results)
    datatable(df, rownames=FALSE, options=list(dom="ltp",pageLength=20),
              class="table-sm table-striped")
  })
  
  output$stats_sl_table <- renderDT({
    req(analysis_results())
    res <- analysis_results()
    if (res$is_twoway) {
      sig <- Filter(function(r) {
        tw <- r$twoway_result
        (!is.na(tw$factor_a_pvalue) && tw$factor_a_pvalue < tw$alpha) ||
          (!is.na(tw$factor_b_pvalue) && tw$factor_b_pvalue < tw$alpha) ||
          (!is.na(tw$interaction_pvalue) && tw$interaction_pvalue < tw$alpha)
      }, res$twoway_individual_sl)
      df <- get_twoway_differences_summary(sig)
    } else {
      sig <- Filter(function(r) isTRUE(r$main_test$significant), res$individual_sl_results)
      df  <- get_significant_differences_summary(sig)
    }
    datatable(df, rownames=FALSE, options=list(dom="ltp",pageLength=20),
              class="table-sm table-striped")
  })
  
  output$stats_pct_table <- renderDT({
    req(analysis_results())
    res <- analysis_results()
    if (res$is_twoway) {
      sig <- Filter(function(r) {
        tw <- r$twoway_result
        (!is.na(tw$factor_a_pvalue) && tw$factor_a_pvalue < tw$alpha) ||
          (!is.na(tw$factor_b_pvalue) && tw$factor_b_pvalue < tw$alpha) ||
          (!is.na(tw$interaction_pvalue) && tw$interaction_pvalue < tw$alpha)
      }, res$twoway_percentages)
      df <- get_twoway_differences_summary(sig)
    } else {
      sig <- Filter(function(r) isTRUE(r$main_test$significant), res$percentages_results)
      sig_disp <- setNames(sig, sub("_pct$","",names(sig)))
      df <- get_significant_differences_summary(sig_disp)
    }
    datatable(df, rownames=FALSE, options=list(dom="ltp",pageLength=20),
              class="table-sm table-striped")
  })
  
  output$stats_ratios_table <- renderDT({
    req(analysis_results())
    res <- analysis_results()
    df  <- if (res$is_twoway) get_twoway_differences_summary(res$twoway_ratios)
           else                get_significant_differences_summary(res$ratios_results)
    datatable(df, rownames=FALSE, options=list(dom="ltp",pageLength=20),
              class="table-sm table-striped")
  })
  
  # ================================================================
  # EXPORT TAB
  # ================================================================
  export_tab_ui <- function(id) {
    tagList(
      h4("Export Results"),
      fluidRow(
        column(6,
          h5("Individual Downloads"),
          uiOutput("export_individual_ui")
        ),
        column(6,
          h5("Complete Reports"),
          uiOutput("export_complete_ui")
        )
      )
    )
  }
  
  # Helper: get metadata columns (sample ID, group, factors, other meta)
  export_metadata <- reactive({
    req(processed_data())
    pd  <- processed_data()
    s   <- pd$structure

    # Collect all metadata columns in a logical order
    cols <- character(0)

    # 1. Sample ID
    if (!is.null(s$sample_id_col)) cols <- c(cols, s$sample_id_col)

    # 2. Individual factor columns (Factor_Sex, Factor_Age, etc.)
    fac_cols <- unlist(s$factors)
    if (length(fac_cols) > 0) cols <- c(cols, fac_cols)

    # 3. Group / interaction column
    if (!is.null(s$group_col)) cols <- c(cols, s$group_col)

    # 4. Other metadata columns
    if (length(s$other_meta_cols) > 0) cols <- c(cols, s$other_meta_cols)

    # Deduplicate and keep only columns that exist
    cols <- unique(cols)
    cols <- cols[cols %in% colnames(pd$sample_data)]

    if (length(cols) > 0) pd$sample_data[, cols, drop = FALSE]
    else data.frame(Row = seq_len(nrow(pd$sample_data)))
  })
  
  output$export_individual_ui <- renderUI({
    req(processed_data())
    tagList(
      downloadButton("dl_conc_xlsx",  "\U0001F4E5 Concentrations (Excel) ⭐"),
      br(), br(),
      downloadButton("dl_totals_csv", "\U0001F4E5 Totals (CSV)"),
      br(), br(),
      downloadButton("dl_ratios_csv", "\U0001F4E5 Ratios (CSV)"),
      br(), br(),
      downloadButton("dl_pct_csv",    "\U0001F4E5 Percentages (CSV)"),
      br(),
      tags$small(class="text-muted",
                 "⭐ Yellow cells = values replaced at/near LOD")
    )
  })
  
  output$export_complete_ui <- renderUI({
    req(processed_data())
    tagList(
      downloadButton("dl_all_xlsx",  "\U0001F4E5 All Data (Excel) ⭐"),
      br(), br(),
      downloadButton("dl_stat_xlsx", "\U0001F4E5 Statistical Report (Excel)"),
      br(), br(),
      downloadButton("dl_zip",       "\U0001F4E5 Complete Package (ZIP)")
    )
  })
  
  # Download: concentrations Excel with LOD highlighting
  output$dl_conc_xlsx <- downloadHandler(
    filename = function() sprintf("sphingolipid_concentrations_%s.xlsx",
                                   format(Sys.Date(),"%Y%m%d")),
    content  = function(file) {
      req(processed_data())
      pd <- processed_data()
      df <- cbind(export_metadata(), pd$concentrations)
      wb <- create_excel_with_lod_highlighting(df, pd$structure$analyte_lod_rows,
                                                "Concentrations")
      if (!is.null(wb)) openxlsx::saveWorkbook(wb, file, overwrite=TRUE)
      else write.csv(df, file, row.names=FALSE)
    }
  )
  
  output$dl_totals_csv <- downloadHandler(
    filename = "sphingolipid_totals.csv",
    content  = function(f) {
      req(processed_data())
      pd <- processed_data()
      write.csv(cbind(export_metadata(), pd$totals), f, row.names=FALSE)
    }
  )
  output$dl_ratios_csv <- downloadHandler(
    filename = "sphingolipid_ratios.csv",
    content  = function(f) {
      req(processed_data())
      pd <- processed_data()
      write.csv(cbind(export_metadata(), pd$ratios), f, row.names=FALSE)
    }
  )
  output$dl_pct_csv <- downloadHandler(
    filename = "sphingolipid_percentages.csv",
    content  = function(f) {
      req(processed_data())
      pd <- processed_data()
      write.csv(cbind(export_metadata(), pd$percentages), f, row.names=FALSE)
    }
  )
  
  output$dl_all_xlsx <- downloadHandler(
    filename = function() sprintf("sphingolipid_all_data_%s.xlsx",
                                   format(Sys.Date(),"%Y%m%d")),
    content  = function(file) {
      req(processed_data())
      wb <- create_full_data_excel(processed_data(), export_metadata())
      if (!is.null(wb)) openxlsx::saveWorkbook(wb, file, overwrite=TRUE)
    }
  )
  
  output$dl_stat_xlsx <- downloadHandler(
    filename = function() sprintf("statistical_report_%s.xlsx",
                                   format(Sys.Date(),"%Y%m%d")),
    content  = function(file) {
      req(processed_data(), analysis_results())
      wb <- create_statistical_report(processed_data(), analysis_results(), input$alpha)
      if (!is.null(wb)) openxlsx::saveWorkbook(wb, file, overwrite=TRUE)
    }
  )
  
  output$dl_zip <- downloadHandler(
    filename = function() sprintf("sphingolipid_analysis_%s.zip",
                                   format(Sys.time(),"%Y%m%d_%H%M")),
    content  = function(file) {
      req(processed_data(), analysis_results())
      withProgress(message="Building ZIP package...", value=0.1, {
        pd  <- processed_data()
        res <- analysis_results()

        incProgress(0.2, detail = "Generating figures...")
        figures <- tryCatch(
          generate_all_export_figures(
            processed        = pd,
            analysis_results = res,
            settings         = list(
              plot_type   = input$plot_type,
              palette     = input$color_palette,
              style       = input$plot_style,
              show_points = input$show_points,
              alpha       = input$alpha
            )
          ),
          error = function(e) {
            showNotification(paste("Figure generation warning:", e$message),
                              type = "warning", duration = 5)
            list()
          }
        )

        incProgress(0.5, detail = "Packaging results...")
        zip_path <- create_results_zip(
          processed        = pd,
          analysis_results = res,
          figures_list     = figures,
          outpath          = file,
          alpha            = input$alpha
        )
        if (is.null(zip_path) || !file.exists(zip_path)) {
          showNotification("ZIP creation failed \u2013 zip package may not be installed.",
                            type="warning")
        }
        incProgress(1)
      })
    }
  )
  
  # ------------------------------------------------------------------
  # Welcome / input format guidance (shown when no data loaded)
  # ------------------------------------------------------------------
  # ------------------------------------------------------------------
  # Example tables for welcome screen
  # ------------------------------------------------------------------
  output$example_table_1 <- renderTable({
    data.frame(
      Type      = c("Aged","Aged","Young"),
      Sample_ID = c("S001","S002","S003"),
      `C16 Cer` = c(125.4, 142.8, 98.6),
      `C24-0 Cer` = c(312.5, 287.9, "-----"),
      `C16-SM`  = c(1520.3, 1380.7, 1245.2),
      check.names = FALSE
    )
  })
  
  output$example_table_2 <- renderTable({
    data.frame(
      Factor_Age = c("Aged","Aged","Young"),
      Factor_Sex = c("Male","Female","Female"),
      Sample_ID  = c("S001","S002","S003"),
      `C16 Cer`  = c(125.4, 142.8, 98.6),
      `C24-0 Cer`= c(312.5, 287.9, "-----"),
      check.names = FALSE
    )
  })
}

# =============================================================================
# Run
# =============================================================================
shinyApp(ui = ui, server = server)
