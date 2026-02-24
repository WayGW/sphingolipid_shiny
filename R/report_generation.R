# =============================================================================
# Report Generation Module for Sphingolipid Analysis
# =============================================================================
# R equivalent of modules/report_generation.py
#
# Generates:
# 1. Excel workbooks with multiple sheets + LOD highlighting (openxlsx)
# 2. Statistical summary tables
# 3. ZIP packages with data + figures

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

has_openxlsx <- requireNamespace("openxlsx", quietly = TRUE)
has_zip      <- requireNamespace("zip",      quietly = TRUE)

# --------------------------------------------------------------------------
# Excel with LOD highlighting
# --------------------------------------------------------------------------

#' Create Excel workbook with LOD-highlighted concentrations sheet
#' @param df            data.frame to export
#' @param lod_rows_map  named list: col_name -> 0-indexed row indices with LOD replacements
#' @param sheet_name    sheet name
#' @return openxlsx Workbook object (or NULL if openxlsx unavailable)
create_excel_with_lod_highlighting <- function(df, lod_rows_map = list(),
                                                 sheet_name = "Data") {
  if (!has_openxlsx) {
    message("openxlsx not available – returning NULL")
    return(NULL)
  }
  
  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, sheet_name)
  openxlsx::writeData(wb, sheet_name, df, startRow = 1, startCol = 1)
  
  # Yellow fill style
  lod_style <- openxlsx::createStyle(fgFill = "#FFFF99")
  
  # Highlight LOD cells (lod_rows_map uses 0-based indices; Excel rows are 1-based + 1 header)
  for (col_name in names(lod_rows_map)) {
    col_idx <- which(colnames(df) == col_name)
    if (length(col_idx) == 0) next
    
    row_indices_0 <- lod_rows_map[[col_name]]  # 0-indexed
    for (r0 in row_indices_0) {
      excel_row <- r0 + 2  # +1 for 0->1 indexing, +1 for header
      openxlsx::addStyle(wb, sheet_name, lod_style,
                         rows = excel_row, cols = col_idx, stack = TRUE)
    }
  }
  
  # Auto-width columns
  openxlsx::setColWidths(wb, sheet_name, cols = seq_len(ncol(df)),
                          widths = "auto")
  wb
}

#' Create multi-sheet Excel workbook with all data and LOD highlighting
create_full_data_excel <- function(processed, metadata) {
  if (!has_openxlsx) {
    message("openxlsx not available")
    return(NULL)
  }
  
  lod_rows <- processed$structure$analyte_lod_rows %||% list()
  
  wb <- openxlsx::createWorkbook()
  lod_style  <- openxlsx::createStyle(fgFill = "#FFFF99")
  bold_style <- openxlsx::createStyle(textDecoration = "bold", fontSize = 12)
  
  .add_sheet <- function(name, df) {
    openxlsx::addWorksheet(wb, name)
    openxlsx::writeData(wb, name, df)
    openxlsx::setColWidths(wb, name, cols = seq_len(ncol(df)), widths = "auto")
  }
  
  # Sheet 1: Concentrations (with LOD highlighting)
  conc_df <- cbind(metadata, processed$concentrations)
  .add_sheet("Concentrations", conc_df)
  for (col_name in names(lod_rows)) {
    col_idx <- which(colnames(conc_df) == col_name)
    if (length(col_idx) == 0) next
    for (r0 in lod_rows[[col_name]]) {
      openxlsx::addStyle(wb, "Concentrations", lod_style,
                         rows = r0 + 2, cols = col_idx, stack = TRUE)
    }
  }
  
  # Sheet 2: Totals
  totals_df <- cbind(metadata, processed$totals)
  .add_sheet("Totals", totals_df)
  
  # Sheet 3: Ratios
  ratios_df <- cbind(metadata, processed$ratios)
  .add_sheet("Ratios", ratios_df)
  
  # Sheet 4: Percentages
  pct_df <- cbind(metadata, processed$percentages)
  .add_sheet("Percentages", pct_df)
  
  # Sheet 5: LOD Summary
  n_samples  <- nrow(processed$sample_data)
  lod_counts <- processed$structure$analyte_lod_counts %||% list()
  analyte_lods <- processed$structure$analyte_lods %||% list()
  
  lod_summary <- data.frame(
    Analyte       = names(analyte_lods),
    LOD_ng_per_mL = unlist(analyte_lods),
    Below_LOD_Count = sapply(names(analyte_lods), function(a) lod_counts[[a]] %||% 0L),
    Pct_Replaced  = round(
      sapply(names(analyte_lods), function(a) (lod_counts[[a]] %||% 0L) / n_samples * 100), 1),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  .add_sheet("LOD Summary", lod_summary)
  
  # Sheet 6: Legend
  openxlsx::addWorksheet(wb, "Legend")
  openxlsx::writeData(wb, "Legend", data.frame(
    A = c("Cell Highlighting Legend", "", "Yellow cells", "", "LOD Source", "Total Samples"),
    B = c("",                         "", "Below LOD - value replaced based on LOD handling",
          "", processed$structure$lod_source, n_samples)
  ), colNames = FALSE)
  openxlsx::addStyle(wb, "Legend", bold_style, rows=1, cols=1)
  
  wb
}

# --------------------------------------------------------------------------
# Statistical report Excel
# --------------------------------------------------------------------------

#' Create comprehensive statistical report workbook
create_statistical_report <- function(processed, analysis_results, alpha = 0.05) {
  if (!has_openxlsx) return(NULL)
  
  wb         <- openxlsx::createWorkbook()
  bold_style <- openxlsx::createStyle(textDecoration = "bold", halign = "center")
  sig_style  <- openxlsx::createStyle(fgFill = "#E8F5E9")  # light green for significant rows
  
  .write_results <- function(sheet_name, results_list, is_twoway = FALSE) {
    if (length(results_list) == 0) return()
    openxlsx::addWorksheet(wb, sheet_name)
    
    if (is_twoway) {
      summary_df <- get_twoway_differences_summary(results_list)
    } else {
      summary_df <- get_significant_differences_summary(results_list)
    }
    
    if (nrow(summary_df) == 0) return()
    openxlsx::writeData(wb, sheet_name, summary_df)
    openxlsx::addStyle(wb, sheet_name, bold_style,
                       rows = 1, cols = seq_len(ncol(summary_df)), stack = TRUE)
    openxlsx::setColWidths(wb, sheet_name, cols = seq_len(ncol(summary_df)),
                            widths = "auto")
  }
  
  is_twoway <- analysis_results$is_twoway %||% FALSE
  
  if (is_twoway) {
    .write_results("Totals",                analysis_results$twoway_totals,      TRUE)
    .write_results("Individual SLs",        analysis_results$twoway_individual_sl, TRUE)
    .write_results("Percentages",           analysis_results$twoway_percentages,  TRUE)
    .write_results("Ratios",                analysis_results$twoway_ratios,       TRUE)
  } else {
    .write_results("Totals",                analysis_results$totals_results)
    .write_results("Individual SLs",        analysis_results$individual_sl_results)
    .write_results("Percentages",           analysis_results$percentages_results)
    .write_results("Ratios",                analysis_results$ratios_results)
  }
  
  # Summary sheet
  openxlsx::addWorksheet(wb, "Summary")
  n_sl  <- length(analysis_results$individual_sl_results %||%
                   analysis_results$twoway_individual_sl)
  n_tot <- length(analysis_results$totals_results %||%
                   analysis_results$twoway_totals)
  
  openxlsx::writeData(wb, "Summary", data.frame(
    Category = c("Analysis Type", "Significance Level (α)",
                 "Total Sphingolipids Tested", "Total Totals Tested"),
    Value    = c(if (is_twoway) "Two-Way ANOVA" else "One-Way (ANOVA/KW)",
                 alpha, n_sl, n_tot)
  ))
  
  wb
}

# --------------------------------------------------------------------------
# ZIP package creation
# --------------------------------------------------------------------------

#' Write a ggplot figure to a temp PNG file; returns path
.fig_to_tempfile <- function(gg_obj, width = 10, height = 7, dpi = 300) {
  tmp <- tempfile(fileext = ".png")
  tryCatch({
    ggplot2::ggsave(tmp, plot = gg_obj, width = width, height = height, dpi = dpi)
    tmp
  }, error = function(e) NULL)
}

#' Create a ZIP archive with all analysis results
create_results_zip <- function(processed, analysis_results,
                                 figures_list = list(),
                                 outpath      = tempfile(fileext = ".zip"),
                                 alpha        = 0.05) {
  if (!has_zip) {
    message("zip package not available – cannot create ZIP")
    return(NULL)
  }
  
  tmp_dir <- tempfile()
  dir.create(tmp_dir)
  dir.create(file.path(tmp_dir, "data"))
  dir.create(file.path(tmp_dir, "figures"))
  dir.create(file.path(tmp_dir, "reports"))
  
  # Metadata
  id_cols <- c(processed$structure$sample_id_col,
                processed$structure$group_col)
  id_cols <- id_cols[!is.null(id_cols) & id_cols %in% colnames(processed$sample_data)]
  metadata <- if (length(id_cols) > 0)
    processed$sample_data[, id_cols, drop=FALSE]
  else data.frame(Row = seq_len(nrow(processed$sample_data)))
  
  # Data files
  write.csv(cbind(metadata, processed$concentrations),
            file.path(tmp_dir, "data", "concentrations.csv"), row.names=FALSE)
  write.csv(cbind(metadata, processed$totals),
            file.path(tmp_dir, "data", "totals.csv"),          row.names=FALSE)
  write.csv(cbind(metadata, processed$ratios),
            file.path(tmp_dir, "data", "ratios.csv"),          row.names=FALSE)
  write.csv(cbind(metadata, processed$percentages),
            file.path(tmp_dir, "data", "percentages.csv"),     row.names=FALSE)
  
  # Excel workbook with LOD highlighting
  if (has_openxlsx) {
    wb <- create_full_data_excel(processed, metadata)
    if (!is.null(wb))
      openxlsx::saveWorkbook(wb, file.path(tmp_dir, "data", "sphingolipid_all_data.xlsx"),
                              overwrite = TRUE)
    
    stat_wb <- create_statistical_report(processed, analysis_results, alpha)
    if (!is.null(stat_wb))
      openxlsx::saveWorkbook(stat_wb,
                              file.path(tmp_dir, "reports", "statistical_report.xlsx"),
                              overwrite = TRUE)
  }
  
  # Figures
  for (fig_name in names(figures_list)) {
    fig <- figures_list[[fig_name]]
    if (!is.null(fig)) {
      tmp_fig <- .fig_to_tempfile(fig)
      if (!is.null(tmp_fig) && file.exists(tmp_fig))
        file.copy(tmp_fig, file.path(tmp_dir, "figures", paste0(fig_name, ".png")))
    }
  }
  
  # README
  writeLines(
    c("Sphingolipid Analysis Results",
      "==============================",
      sprintf("Generated: %s", Sys.time()),
      "",
      "Contents:",
      "  data/sphingolipid_all_data.xlsx  (Primary data, with LOD highlighting)",
      "  data/concentrations.csv",
      "  data/totals.csv  |  ratios.csv  |  percentages.csv",
      "  reports/statistical_report.xlsx",
      "  figures/  (PNG files for all plots)",
      "",
      sprintf("LOD Source:     %s", processed$structure$lod_source),
      sprintf("Total Samples:  %d", nrow(processed$sample_data)),
      sprintf("Total Analytes: %d", length(processed$structure$sphingolipid_cols))
    ),
    con = file.path(tmp_dir, "README.txt")
  )
  
  # Create ZIP
  all_files <- list.files(tmp_dir, recursive = TRUE, full.names = TRUE)
  zip::zip(outpath,
            files   = all_files,
            mode    = "cherry-pick",
            root    = tmp_dir)
  
  outpath
}

# --------------------------------------------------------------------------
# LOD data export (Excel bytes for download)
# --------------------------------------------------------------------------

#' Return raw bytes of Excel workbook (for Shiny downloadHandler)
workbook_to_bytes <- function(wb) {
  if (is.null(wb) || !has_openxlsx) return(NULL)
  tmp <- tempfile(fileext = ".xlsx")
  openxlsx::saveWorkbook(wb, tmp, overwrite = TRUE)
  readBin(tmp, "raw", file.info(tmp)$size)
}

# Null-coalescing helper (if not already defined)
if (!exists("%||%")) {
  `%||%` <- function(a, b) if (!is.null(a) && length(a) > 0) a else b
}
