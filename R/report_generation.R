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

# Analysis categories for detailed per-category sheets
ANALYSIS_CATEGORIES <- list(
  Total_All_Sphingolipids = list(
    description = "All sphingolipids in panel",
    group_key   = NULL  # uses all sphingolipid_cols
  ),
  Total_Ceramides = list(
    description = "All ceramide species",
    group_key   = "ceramides"
  ),
  Total_Dihydroceramides = list(
    description = "All dihydroceramide species",
    group_key   = "dihydroceramides"
  ),
  Total_Sphingomyelins = list(
    description = "All sphingomyelin species",
    group_key   = "sphingomyelins"
  ),
  Sphingoid_Bases = list(
    description = "Free sphingoid bases (sphingosine, dihydrosphingosine, etc.)",
    group_key   = "sphingoid_bases"
  ),
  Sphingoid_Base_Phosphates = list(
    description = "Phosphorylated sphingoid bases (S1P, etc.)",
    group_key   = "sphingoid_base_phosphates"
  ),
  Very_Long_Chain = list(
    description = "Very long chain lipids (C24+)",
    group_key   = "very_long_chain"
  ),
  Long_Chain = list(
    description = "Long chain lipids (C20-C22)",
    group_key   = "long_chain"
  )
)

#' Format p-value with significance stars
.pval_stars <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  ""
}

#' Create comprehensive statistical report workbook (Streamlit-matching format)
create_statistical_report <- function(processed, analysis_results, alpha = 0.05) {
  if (!has_openxlsx) return(NULL)

  wb <- openxlsx::createWorkbook()
  title_style <- openxlsx::createStyle(textDecoration = "bold", fontSize = 14)
  header_style <- openxlsx::createStyle(textDecoration = "bold", fontSize = 12)
  bold_style  <- openxlsx::createStyle(textDecoration = "bold", halign = "center")
  section_style <- openxlsx::createStyle(textDecoration = "bold", fontSize = 11,
                                          fgFill = "#E3F2FD")

  is_twoway <- analysis_results$is_twoway %||% FALSE
  n_samples <- nrow(processed$sample_data)
  sl_cols   <- processed$structure$sphingolipid_cols
  group_col <- processed$structure$group_col

  # Helper: write a data.frame at a given start row, return next free row
  .write_at <- function(sheet, df, start_row, with_header_style = TRUE) {
    if (is.null(df) || nrow(df) == 0) return(start_row)
    openxlsx::writeData(wb, sheet, df, startRow = start_row)
    if (with_header_style) {
      openxlsx::addStyle(wb, sheet, bold_style,
                         rows = start_row, cols = seq_len(ncol(df)), stack = TRUE)
    }
    start_row + nrow(df) + 1
  }

  # Helper: write a section label
  .write_section <- function(sheet, label, row) {
    openxlsx::writeData(wb, sheet, data.frame(X = label), startRow = row, colNames = FALSE)
    openxlsx::addStyle(wb, sheet, section_style, rows = row, cols = 1, stack = TRUE)
    row + 1
  }

  # ---- OVERVIEW SHEET ----
  openxlsx::addWorksheet(wb, "Overview")
  r <- 1
  if (is_twoway) {
    openxlsx::writeData(wb, "Overview",
      data.frame(X = paste0("SPHINGOLIPID ANALYSIS REPORT \u2014 TWO-WAY ANOVA")),
      startRow = r, colNames = FALSE)
  } else {
    openxlsx::writeData(wb, "Overview",
      data.frame(X = paste0("SPHINGOLIPID ANALYSIS REPORT \u2014 ONE-WAY ANOVA")),
      startRow = r, colNames = FALSE)
  }
  openxlsx::addStyle(wb, "Overview", title_style, rows = r, cols = 1)
  r <- r + 2

  # Parameter table
  params <- data.frame(Parameter = character(), Value = character(), stringsAsFactors = FALSE)
  params <- rbind(params, data.frame(Parameter = "Total Samples", Value = as.character(n_samples)))

  if (is_twoway) {
    fa_name <- analysis_results$factor_a_name
    fb_name <- analysis_results$factor_b_name
    fa_col  <- analysis_results$factor_a_col
    fb_col  <- analysis_results$factor_b_col
    params <- rbind(params, data.frame(
      Parameter = "Experimental Design",
      Value = sprintf("%s x %s factorial", fa_name, fb_name)))

    fa_levels <- unique(na.omit(processed$sample_data[[fa_col]]))
    fb_levels <- unique(na.omit(processed$sample_data[[fb_col]]))
    params <- rbind(params, data.frame(
      Parameter = sprintf("Factor A: %s", fa_name),
      Value = paste(fa_levels, collapse = ", ")))
    params <- rbind(params, data.frame(
      Parameter = sprintf("Factor B: %s", fb_name),
      Value = paste(fb_levels, collapse = ", ")))

    # Cell sizes
    cell_info <- processed$sample_data %>%
      filter(!is.na(.data[[fa_col]]) & !is.na(.data[[fb_col]])) %>%
      group_by(.data[[fa_col]], .data[[fb_col]]) %>%
      summarise(n = n(), .groups = "drop")
    cell_str <- paste(sprintf("%s-%s: n=%d", cell_info[[1]], cell_info[[2]], cell_info$n),
                      collapse = "; ")
    params <- rbind(params, data.frame(Parameter = "Cell Sizes", Value = cell_str))
  } else {
    groups <- unique(na.omit(processed$sample_data[[group_col]]))
    params <- rbind(params, data.frame(
      Parameter = "Groups",
      Value = paste(groups, collapse = ", ")))
    grp_counts <- table(processed$sample_data[[group_col]])
    grp_str <- paste(sprintf("%s: n=%d", names(grp_counts), as.integer(grp_counts)),
                     collapse = "; ")
    params <- rbind(params, data.frame(Parameter = "Group Sizes", Value = grp_str))
  }
  params <- rbind(params,
    data.frame(Parameter = "Sphingolipids Measured", Value = as.character(length(sl_cols))),
    data.frame(Parameter = "Significance Level", Value = sprintf("\u03b1 = %.2f", alpha)),
    data.frame(Parameter = "Non-parametric Method",
               Value = if (is_twoway) "ART ANOVA (when assumptions violated)"
                       else "Kruskal-Wallis / Mann-Whitney U"))

  r <- .write_at("Overview", params, r)
  r <- r + 1

  # Summary tables for each category on the Overview sheet
  summary_categories <- list(
    list(label = "INDIVIDUAL SPHINGOLIPID RESULTS SUMMARY",
         results = if (is_twoway) analysis_results$twoway_individual_sl
                   else analysis_results$individual_sl_results),
    list(label = "TOTALS RESULTS SUMMARY",
         results = if (is_twoway) analysis_results$twoway_totals
                   else analysis_results$totals_results),
    list(label = "RATIOS RESULTS SUMMARY",
         results = if (is_twoway) analysis_results$twoway_ratios
                   else analysis_results$ratios_results),
    list(label = "PERCENTAGES RESULTS SUMMARY",
         results = if (is_twoway) analysis_results$twoway_percentages
                   else analysis_results$percentages_results)
  )

  for (cat in summary_categories) {
    if (length(cat$results) == 0) next
    r <- .write_section("Overview", cat$label, r)
    sumdf <- if (is_twoway) get_twoway_differences_summary(cat$results)
             else           get_significant_differences_summary(cat$results)
    if (nrow(sumdf) > 0) r <- .write_at("Overview", sumdf, r)
    r <- r + 1
  }
  openxlsx::setColWidths(wb, "Overview", cols = 1:13, widths = "auto")

  # ---- DETAILED RESULTS SHEETS (Individual_SL, Totals, Ratios, Percentages) ----
  .write_detailed_sheet <- function(sheet_name, sheet_title, results_list) {
    if (length(results_list) == 0) return()
    openxlsx::addWorksheet(wb, sheet_name)
    r <- 1

    # Title
    openxlsx::writeData(wb, sheet_name,
      data.frame(X = paste(sheet_title,
        if (is_twoway) "Two-Way ANOVA" else "One-Way ANOVA")),
      startRow = r, colNames = FALSE)
    openxlsx::addStyle(wb, sheet_name, header_style, rows = r, cols = 1)
    r <- r + 1

    if (is_twoway) {
      openxlsx::writeData(wb, sheet_name,
        data.frame(X = sprintf("Design: %s x %s",
          analysis_results$factor_a_name, analysis_results$factor_b_name)),
        startRow = r, colNames = FALSE)
      r <- r + 2
    } else {
      r <- r + 1
    }

    # Omnibus results summary
    r <- .write_section(sheet_name, "OMNIBUS RESULTS SUMMARY", r)
    sumdf <- if (is_twoway) get_twoway_differences_summary(results_list)
             else           get_significant_differences_summary(results_list)
    if (nrow(sumdf) > 0) r <- .write_at(sheet_name, sumdf, r)
    r <- r + 1

    # Per-variable detailed sections
    for (vname in names(results_list)) {
      res <- results_list[[vname]]
      if (is.null(res)) next

      r <- .write_section(sheet_name, sprintf("VARIABLE: %s", vname), r)

      if (is_twoway) {
        tw <- res$twoway_result
        # ANOVA table
        anova_df <- data.frame(
          Source = c(tw$factor_a_name, tw$factor_b_name, "Interaction"),
          F_statistic = c(
            if (!is.na(tw$factor_a_stat)) sprintf("%.2f", tw$factor_a_stat) else "N/A",
            if (!is.na(tw$factor_b_stat)) sprintf("%.2f", tw$factor_b_stat) else "N/A",
            if (!is.na(tw$interaction_stat)) sprintf("%.2f", tw$interaction_stat) else "N/A"
          ),
          p_value = c(
            if (!is.na(tw$factor_a_pvalue)) sprintf("%.4f", tw$factor_a_pvalue) else "N/A",
            if (!is.na(tw$factor_b_pvalue)) sprintf("%.4f", tw$factor_b_pvalue) else "N/A",
            if (!is.na(tw$interaction_pvalue)) sprintf("%.4f", tw$interaction_pvalue) else "N/A"
          ),
          Significance = c(
            .pval_stars(tw$factor_a_pvalue),
            .pval_stars(tw$factor_b_pvalue),
            .pval_stars(tw$interaction_pvalue)
          ),
          stringsAsFactors = FALSE
        )
        r <- .write_at(sheet_name, anova_df, r)

        # Cell descriptive stats
        if (!is.null(res$descriptive_stats) && nrow(res$descriptive_stats) > 0) {
          r <- r + 1
          openxlsx::writeData(wb, sheet_name,
            data.frame(X = "Cell Descriptive Statistics"),
            startRow = r, colNames = FALSE)
          r <- r + 1
          r <- .write_at(sheet_name, res$descriptive_stats, r)
        }

        # Post-hoc results (nested inside twoway_result)
        ph_tw <- tw$posthoc_results
        if (!is.null(ph_tw) && is.data.frame(ph_tw) && nrow(ph_tw) > 0) {
          r <- r + 1
          openxlsx::writeData(wb, sheet_name,
            data.frame(X = "Post-Hoc Comparisons"),
            startRow = r, colNames = FALSE)
          r <- r + 1
          r <- .write_at(sheet_name, ph_tw, r)
        }
      } else {
        mt <- res$main_test
        # Main test result
        test_df <- data.frame(
          Test = mt$test_type,
          Statistic = if (!is.na(mt$statistic)) sprintf("%.3f", mt$statistic) else "N/A",
          P_value = if (!is.na(mt$pvalue)) sprintf("%.4f", mt$pvalue) else "N/A",
          Significant = if (isTRUE(mt$significant)) "\u2714" else "",
          Effect_Size = if (!is.null(mt$effect_size) && !is.na(mt$effect_size))
                          sprintf("%.3f", mt$effect_size) else "N/A",
          Effect_Type = mt$effect_size_type %||% "",
          Interpretation = mt$effect_size_interpretation %||% "",
          stringsAsFactors = FALSE
        )
        r <- .write_at(sheet_name, test_df, r)

        # Descriptive stats
        if (!is.null(res$descriptive_stats) && nrow(res$descriptive_stats) > 0) {
          r <- r + 1
          openxlsx::writeData(wb, sheet_name,
            data.frame(X = "Group Descriptive Statistics"),
            startRow = r, colNames = FALSE)
          r <- r + 1
          r <- .write_at(sheet_name, res$descriptive_stats, r)
        }

        # Post-hoc pairwise
        ph <- res$posthoc_test$pairwise_results
        if (!is.null(ph) && nrow(ph) > 0) {
          r <- r + 1
          openxlsx::writeData(wb, sheet_name,
            data.frame(X = "Post-Hoc Pairwise Comparisons"),
            startRow = r, colNames = FALSE)
          r <- r + 1
          r <- .write_at(sheet_name, ph, r)
        }
      }
      r <- r + 1
    }

    openxlsx::setColWidths(wb, sheet_name, cols = 1:13, widths = "auto")
  }

  .write_detailed_sheet("Individual_SL", "Individual Sphingolipid",
    if (is_twoway) analysis_results$twoway_individual_sl
    else analysis_results$individual_sl_results)

  .write_detailed_sheet("Totals", "Total Sphingolipid Categories",
    if (is_twoway) analysis_results$twoway_totals
    else analysis_results$totals_results)

  .write_detailed_sheet("Ratios", "Clinical Ratios",
    if (is_twoway) analysis_results$twoway_ratios
    else analysis_results$ratios_results)

  .write_detailed_sheet("Percentages", "Sphingolipid Percentages",
    if (is_twoway) analysis_results$twoway_percentages
    else analysis_results$percentages_results)

  # ---- CATEGORY ANALYSIS SHEETS ----
  for (cat_name in names(ANALYSIS_CATEGORIES)) {
    cat_def <- ANALYSIS_CATEGORIES[[cat_name]]
    # Determine which species belong to this category
    if (is.null(cat_def$group_key)) {
      cat_species <- sl_cols
    } else {
      cat_species <- ANALYSIS_GROUPS[[cat_def$group_key]]
      cat_species <- intersect(cat_species, sl_cols)
    }
    if (length(cat_species) == 0) next

    openxlsx::addWorksheet(wb, cat_name)
    r <- 1

    # Header
    header_df <- data.frame(
      Analysis = cat_name,
      Description = cat_def$description,
      Sphingolipids_Included = paste(cat_species, collapse = ", "),
      N_Sphingolipids = length(cat_species),
      stringsAsFactors = FALSE
    )
    r <- .write_at(cat_name, header_df, r)
    r <- r + 1

    # RAW DATA section
    r <- .write_section(cat_name, "RAW DATA (Concentrations)", r)

    # Build the raw data frame
    if (is_twoway) {
      fa_col <- analysis_results$factor_a_col
      fb_col <- analysis_results$factor_b_col
      factor_df <- processed$sample_data[, c(fa_col, fb_col), drop = FALSE]
    } else {
      factor_df <- processed$sample_data[, group_col, drop = FALSE]
    }

    conc_subset <- processed$concentrations[, cat_species, drop = FALSE]
    # Total for this category
    cat_total <- rowSums(conc_subset, na.rm = TRUE)
    # Pct of total SL
    all_total <- rowSums(processed$concentrations, na.rm = TRUE)
    pct_of_total <- round(cat_total / pmax(all_total, 1e-10) * 100, 2)

    raw_df <- cbind(factor_df, conc_subset,
                    Total = cat_total,
                    Pct_of_Total_SL = pct_of_total)

    # Per-species percentage within category
    for (sp in cat_species) {
      raw_df[[paste0(sp, "_pct")]] <- round(
        conc_subset[[sp]] / pmax(cat_total, 1e-10) * 100, 2)
    }

    r <- .write_at(cat_name, raw_df, r)
    r <- r + 1

    # GROUP SUMMARY STATISTICS
    r <- .write_section(cat_name, "GROUP SUMMARY STATISTICS", r)

    if (is_twoway) {
      grp_vars <- c(fa_col, fb_col)
    } else {
      grp_vars <- group_col
    }
    summary_data <- cbind(factor_df, Total = cat_total, Pct_of_Total_SL = pct_of_total)

    group_summary <- tryCatch({
      summary_data %>%
        group_by(across(all_of(grp_vars))) %>%
        summarise(
          n = n(),
          Total_mean = round(mean(Total, na.rm = TRUE), 2),
          Total_std = round(sd(Total, na.rm = TRUE), 2),
          Total_sem = round(sd(Total, na.rm = TRUE) / sqrt(n()), 2),
          Total_median = round(median(Total, na.rm = TRUE), 2),
          Total_min = round(min(Total, na.rm = TRUE), 2),
          Total_max = round(max(Total, na.rm = TRUE), 2),
          Total_CI95_lower = round(mean(Total, na.rm = TRUE) -
            qt(0.975, n() - 1) * sd(Total, na.rm = TRUE) / sqrt(n()), 2),
          Total_CI95_upper = round(mean(Total, na.rm = TRUE) +
            qt(0.975, n() - 1) * sd(Total, na.rm = TRUE) / sqrt(n()), 2),
          Pct_of_Total_SL_mean = round(mean(Pct_of_Total_SL, na.rm = TRUE), 2),
          Pct_of_Total_SL_std = round(sd(Pct_of_Total_SL, na.rm = TRUE), 2),
          Pct_of_Total_SL_sem = round(sd(Pct_of_Total_SL, na.rm = TRUE) / sqrt(n()), 2),
          .groups = "drop"
        ) %>%
        as.data.frame()
    }, error = function(e) data.frame())

    if (nrow(group_summary) > 0) r <- .write_at(cat_name, group_summary, r)
    r <- r + 1

    # PERCENTAGE BREAKDOWN
    r <- .write_section(cat_name, "PERCENTAGE BREAKDOWN (Mean % within category by group)", r)
    pct_data <- cbind(factor_df, conc_subset)
    pct_breakdown <- tryCatch({
      pct_long <- pct_data %>%
        group_by(across(all_of(grp_vars))) %>%
        summarise(across(all_of(cat_species), ~ round(
          mean(.x, na.rm = TRUE) / max(sum(mean(.x, na.rm = TRUE)), 1e-10) * 100, 2
        )), .groups = "drop")
      as.data.frame(pct_long)
    }, error = function(e) data.frame())

    if (nrow(pct_breakdown) > 0) r <- .write_at(cat_name, pct_breakdown, r)
    r <- r + 1

    # STATISTICAL ANALYSIS for this category's total
    r <- .write_section(cat_name, "STATISTICAL ANALYSIS", r)
    # Find the matching total result - use the totals key that maps to this category
    total_key_map <- list(
      Total_All_Sphingolipids = "total_all",
      Total_Ceramides = "total_ceramides",
      Total_Dihydroceramides = "total_dihydroceramides",
      Total_Sphingomyelins = "total_sphingomyelins",
      Sphingoid_Bases = "sphingoid_bases",
      Sphingoid_Base_Phosphates = "sphingoid_base_phosphates",
      Very_Long_Chain = "very_long_chain",
      Long_Chain = "long_chain"
    )
    tk <- total_key_map[[cat_name]]
    tot_results <- if (is_twoway) analysis_results$twoway_totals
                   else analysis_results$totals_results

    if (!is.null(tk) && !is.null(tot_results[[tk]])) {
      tres <- tot_results[[tk]]
      if (is_twoway) {
        tw <- tres$twoway_result
        stat_df <- data.frame(
          Source = c(tw$factor_a_name, tw$factor_b_name, "Interaction"),
          F_statistic = c(
            if (!is.na(tw$factor_a_stat)) sprintf("%.2f", tw$factor_a_stat) else "N/A",
            if (!is.na(tw$factor_b_stat)) sprintf("%.2f", tw$factor_b_stat) else "N/A",
            if (!is.na(tw$interaction_stat)) sprintf("%.2f", tw$interaction_stat) else "N/A"
          ),
          p_value = c(
            if (!is.na(tw$factor_a_pvalue)) sprintf("%.4f", tw$factor_a_pvalue) else "N/A",
            if (!is.na(tw$factor_b_pvalue)) sprintf("%.4f", tw$factor_b_pvalue) else "N/A",
            if (!is.na(tw$interaction_pvalue)) sprintf("%.4f", tw$interaction_pvalue) else "N/A"
          ),
          Significance = c(
            .pval_stars(tw$factor_a_pvalue),
            .pval_stars(tw$factor_b_pvalue),
            .pval_stars(tw$interaction_pvalue)
          ),
          stringsAsFactors = FALSE
        )
        r <- .write_at(cat_name, stat_df, r)

        ph_tw <- tw$posthoc_results
        if (!is.null(ph_tw) && is.data.frame(ph_tw) && nrow(ph_tw) > 0) {
          r <- r + 1
          openxlsx::writeData(wb, cat_name,
            data.frame(X = "Post-Hoc Comparisons"),
            startRow = r, colNames = FALSE)
          r <- r + 1
          r <- .write_at(cat_name, ph_tw, r)
        }
      } else {
        mt <- tres$main_test
        stat_df <- data.frame(
          Test = mt$test_type,
          Statistic = if (!is.na(mt$statistic)) sprintf("%.3f", mt$statistic) else "N/A",
          P_value = if (!is.na(mt$pvalue)) sprintf("%.4f", mt$pvalue) else "N/A",
          Significant = if (isTRUE(mt$significant)) "\u2714" else "",
          Effect_Size = if (!is.null(mt$effect_size) && !is.na(mt$effect_size))
                          sprintf("%.3f", mt$effect_size) else "N/A",
          stringsAsFactors = FALSE
        )
        r <- .write_at(cat_name, stat_df, r)

        ph <- tres$posthoc_test$pairwise_results
        if (!is.null(ph) && nrow(ph) > 0) {
          r <- r + 1
          openxlsx::writeData(wb, cat_name,
            data.frame(X = "Post-Hoc Pairwise Comparisons"),
            startRow = r, colNames = FALSE)
          r <- r + 1
          r <- .write_at(cat_name, ph, r)
        }
      }
    } else {
      openxlsx::writeData(wb, cat_name,
        data.frame(X = "No matching total result found for this category"),
        startRow = r, colNames = FALSE)
    }

    openxlsx::setColWidths(wb, cat_name,
      cols = seq_len(max(ncol(raw_df), ncol(header_df), 4)), widths = "auto")
  }

  wb
}

# --------------------------------------------------------------------------
# Export figure generation
# --------------------------------------------------------------------------

#' Generate all export figures for the complete package
#'
#' Mirrors Streamlit's generate_all_export_figures().
#' Returns a named list of ggplot objects.
generate_all_export_figures <- function(processed, analysis_results, settings = list()) {
  # Extract settings with defaults
  plot_type   <- settings$plot_type   %||% "box"
  palette     <- settings$palette     %||% "Set2"
  style       <- settings$style       %||% "whitegrid"
  show_points <- settings$show_points %||% TRUE
  alpha_val   <- settings$alpha       %||% 0.05

  figs <- list()
  is_twoway <- analysis_results$is_twoway %||% FALSE
  sl_cols   <- processed$structure$sphingolipid_cols
  group_col <- processed$structure$group_col

  # Helper: safely create a plot, return NULL on error
  .safe_plot <- function(expr) {
    tryCatch(expr, error = function(e) { message("Figure error: ", e$message); NULL })
  }

  # Helper: get concentration subsets
  .get_conc_selections <- function() {
    means <- colMeans(processed$concentrations[, sl_cols, drop = FALSE], na.rm = TRUE)

    # Top 10 by mean
    top10 <- head(names(sort(means, decreasing = TRUE)), 10)

    # Significant
    if (is_twoway) {
      sig <- Filter(function(r) {
        tw <- r$twoway_result
        (!is.na(tw$factor_a_pvalue) && tw$factor_a_pvalue < alpha_val) ||
          (!is.na(tw$factor_b_pvalue) && tw$factor_b_pvalue < alpha_val) ||
          (!is.na(tw$interaction_pvalue) && tw$interaction_pvalue < alpha_val)
      }, analysis_results$twoway_individual_sl)
      sig_names <- head(names(sig), 10)
    } else {
      sig <- Filter(function(r) isTRUE(r$main_test$significant),
                    analysis_results$individual_sl_results)
      sig_names <- head(names(sig), 10)
    }
    # Fall back to top10 if nothing significant
    if (length(sig_names) == 0) sig_names <- top10

    # Class subsets
    ceramides <- intersect(get_ceramides(), sl_cols)
    sphingomyelins <- intersect(get_sphingomyelins(), sl_cols)

    list(
      top10 = top10,
      significant = sig_names,
      ceramides = ceramides,
      sphingomyelins = sphingomyelins
    )
  }

  sels <- .get_conc_selections()

  if (is_twoway) {
    fa_col <- analysis_results$factor_a_col
    fb_col <- analysis_results$factor_b_col
    fa_name <- analysis_results$factor_a_name
    fb_name <- analysis_results$factor_b_name

    # Build data frames
    df_conc <- cbind(
      processed$sample_data[, c(fa_col, fb_col), drop = FALSE],
      processed$concentrations
    )
    df_conc <- df_conc[!is.na(df_conc[[fa_col]]) & !is.na(df_conc[[fb_col]]), ]

    # --- Concentration figures ---
    conc_selections <- list(
      twoway = sels$top10, top10 = sels$top10,
      significant = sels$significant,
      ceramides = sels$ceramides, sphingomyelins = sels$sphingomyelins
    )

    for (sel_name in names(conc_selections)) {
      sel_cols <- conc_selections[[sel_name]]
      if (length(sel_cols) == 0) next
      tw_stats <- analysis_results$twoway_individual_sl[sel_cols]

      figs[[paste0("concentrations_", sel_name)]] <- .safe_plot(
        plot_twoway_multi_panel(
          data = df_conc, value_cols = sel_cols,
          factor_a_col = fa_col, factor_b_col = fb_col,
          twoway_results = tw_stats, ncols = 3,
          factor_a_name = fa_name, factor_b_name = fb_name,
          ylabel = "Concentration (ng/mL)", show_points = show_points,
          palette = palette, style = style
        )
      )

      figs[[paste0("concentrations_", sel_name, "_interaction")]] <- .safe_plot(
        plot_twoway_interaction_multi_panel(
          data = df_conc, value_cols = sel_cols,
          factor_a_col = fa_col, factor_b_col = fb_col,
          twoway_results = tw_stats, ncols = 3,
          factor_a_name = fa_name, factor_b_name = fb_name,
          ylabel = "Concentration (ng/mL)", palette = palette, style = style
        )
      )
    }

    # --- Totals figures ---
    key_tots <- c("total_all", "total_ceramides", "total_dihydroceramides",
                  "total_sphingomyelins", "sphingoid_bases", "sphingoid_base_phosphates",
                  "very_long_chain", "long_chain")
    avail_tots <- intersect(key_tots, colnames(processed$totals))
    if (length(avail_tots) > 0) {
      df_tots <- cbind(
        processed$sample_data[, c(fa_col, fb_col), drop = FALSE],
        processed$totals[, avail_tots, drop = FALSE]
      )
      df_tots <- df_tots[!is.na(df_tots[[fa_col]]), ]
      tw_tot_stats <- analysis_results$twoway_totals[avail_tots]

      figs[["totals_twoway"]] <- .safe_plot(
        plot_twoway_multi_panel(
          data = df_tots, value_cols = avail_tots,
          factor_a_col = fa_col, factor_b_col = fb_col,
          twoway_results = tw_tot_stats, ncols = 3,
          factor_a_name = fa_name, factor_b_name = fb_name,
          ylabel = "Total (ng/mL)", show_points = show_points,
          palette = palette, style = style
        )
      )
      figs[["totals_interaction"]] <- .safe_plot(
        plot_twoway_interaction_multi_panel(
          data = df_tots, value_cols = avail_tots,
          factor_a_col = fa_col, factor_b_col = fb_col,
          twoway_results = tw_tot_stats, ncols = 3,
          factor_a_name = fa_name, factor_b_name = fb_name,
          ylabel = "Total (ng/mL)", palette = palette, style = style
        )
      )
    }

    # --- Percentages figures ---
    pct_cols <- colnames(processed$percentages)
    pct_means <- colMeans(processed$percentages, na.rm = TRUE)
    top_pct <- head(names(sort(pct_means, decreasing = TRUE)), 10)
    if (length(top_pct) > 0) {
      disp_names <- setNames(sub("_pct$", "", top_pct), top_pct)
      df_pct <- cbind(
        processed$sample_data[, c(fa_col, fb_col), drop = FALSE],
        processed$percentages[, top_pct, drop = FALSE]
      )
      colnames(df_pct)[colnames(df_pct) %in% top_pct] <- disp_names
      tw_pct_stats <- setNames(
        analysis_results$twoway_percentages[top_pct], disp_names
      )

      figs[["percentages_twoway"]] <- .safe_plot(
        plot_twoway_multi_panel(
          data = df_pct, value_cols = as.character(disp_names),
          factor_a_col = fa_col, factor_b_col = fb_col,
          twoway_results = tw_pct_stats, ncols = 3,
          factor_a_name = fa_name, factor_b_name = fb_name,
          ylabel = "% of Total SL", show_points = show_points,
          palette = palette, style = style
        )
      )
      figs[["percentages_interaction"]] <- .safe_plot(
        plot_twoway_interaction_multi_panel(
          data = df_pct, value_cols = as.character(disp_names),
          factor_a_col = fa_col, factor_b_col = fb_col,
          twoway_results = tw_pct_stats, ncols = 3,
          factor_a_name = fa_name, factor_b_name = fb_name,
          ylabel = "% of Total SL", palette = palette, style = style
        )
      )
      figs[["percentages_top10"]] <- figs[["percentages_twoway"]]
    }

    # --- Ratios figures ---
    rat_cols <- colnames(processed$ratios)
    rat_avail <- rat_cols[!apply(is.na(processed$ratios), 2, all)]
    rat_sel <- head(rat_avail, 9)
    if (length(rat_sel) > 0) {
      df_rats <- cbind(
        processed$sample_data[, c(fa_col, fb_col), drop = FALSE],
        processed$ratios[, rat_sel, drop = FALSE]
      )
      df_rats <- df_rats[!is.na(df_rats[[fa_col]]), ]
      tw_rat_stats <- analysis_results$twoway_ratios[rat_sel]

      figs[["ratios_twoway"]] <- .safe_plot(
        plot_twoway_multi_panel(
          data = df_rats, value_cols = rat_sel,
          factor_a_col = fa_col, factor_b_col = fb_col,
          twoway_results = tw_rat_stats, ncols = 3,
          factor_a_name = fa_name, factor_b_name = fb_name,
          ylabel = "Ratio", show_points = show_points,
          palette = palette, style = style
        )
      )
      figs[["ratios_interaction"]] <- .safe_plot(
        plot_twoway_interaction_multi_panel(
          data = df_rats, value_cols = rat_sel,
          factor_a_col = fa_col, factor_b_col = fb_col,
          twoway_results = tw_rat_stats, ncols = 3,
          factor_a_name = fa_name, factor_b_name = fb_name,
          ylabel = "Ratio", palette = palette, style = style
        )
      )
    }

  } else {
    # ---- ONE-WAY figures ----
    df_conc <- cbind(
      processed$sample_data[, group_col, drop = FALSE],
      processed$concentrations
    )
    df_conc <- df_conc[!is.na(df_conc[[group_col]]) &
                         as.character(df_conc[[group_col]]) != "nan", ]

    conc_selections <- list(
      twoway = sels$top10, top10 = sels$top10,
      significant = sels$significant,
      ceramides = sels$ceramides, sphingomyelins = sels$sphingomyelins
    )

    for (sel_name in names(conc_selections)) {
      sel_cols <- conc_selections[[sel_name]]
      if (length(sel_cols) == 0) next
      stats_d <- analysis_results$individual_sl_results[sel_cols]

      figs[[paste0("concentrations_", sel_name)]] <- .safe_plot(
        plot_multi_panel(
          data = df_conc, value_cols = sel_cols, group_col = group_col,
          stats_results = stats_d, ncols = 3, plot_type = plot_type,
          log_scale = FALSE, show_points = show_points,
          ylabel = "Concentration (ng/mL)", palette = palette, style = style
        )
      )
    }

    # Totals
    key_tots <- c("total_all", "total_ceramides", "total_dihydroceramides",
                  "total_sphingomyelins", "sphingoid_bases", "sphingoid_base_phosphates",
                  "very_long_chain", "long_chain")
    avail_tots <- intersect(key_tots, colnames(processed$totals))
    if (length(avail_tots) > 0) {
      df_tots <- cbind(
        processed$sample_data[, group_col, drop = FALSE],
        processed$totals[, avail_tots, drop = FALSE]
      )
      df_tots <- df_tots[!is.na(df_tots[[group_col]]), ]

      figs[["totals_twoway"]] <- .safe_plot(
        plot_multi_panel(
          data = df_tots, value_cols = avail_tots, group_col = group_col,
          stats_results = analysis_results$totals_results[avail_tots],
          ncols = 3, plot_type = plot_type, show_points = show_points,
          ylabel = "Total (ng/mL)", palette = palette, style = style
        )
      )
      figs[["totals"]] <- figs[["totals_twoway"]]
    }

    # Percentages
    pct_cols <- colnames(processed$percentages)
    pct_means <- colMeans(processed$percentages, na.rm = TRUE)
    top_pct <- head(names(sort(pct_means, decreasing = TRUE)), 10)
    if (length(top_pct) > 0) {
      disp_names <- setNames(sub("_pct$", "", top_pct), top_pct)
      df_pct <- cbind(
        processed$sample_data[, group_col, drop = FALSE],
        processed$percentages[, top_pct, drop = FALSE]
      )
      colnames(df_pct)[colnames(df_pct) %in% top_pct] <- disp_names
      stats_d <- setNames(analysis_results$percentages_results[top_pct], disp_names)

      figs[["percentages_twoway"]] <- .safe_plot(
        plot_multi_panel(
          data = df_pct, value_cols = as.character(disp_names),
          group_col = group_col, stats_results = stats_d,
          ncols = 3, plot_type = plot_type, show_points = show_points,
          ylabel = "% of Total SL", palette = palette, style = style
        )
      )
      figs[["percentages_top10"]] <- figs[["percentages_twoway"]]
    }

    # Ratios
    rat_cols <- colnames(processed$ratios)
    rat_avail <- rat_cols[!apply(is.na(processed$ratios), 2, all)]
    if (length(rat_avail) > 0) {
      df_rats <- cbind(
        processed$sample_data[, group_col, drop = FALSE],
        processed$ratios[, rat_avail, drop = FALSE]
      )
      df_rats <- df_rats[!is.na(df_rats[[group_col]]), ]

      figs[["ratios_twoway"]] <- .safe_plot(
        plot_multi_panel(
          data = df_rats, value_cols = rat_avail, group_col = group_col,
          stats_results = analysis_results$ratios_results[rat_avail],
          ncols = 3, plot_type = plot_type, show_points = show_points,
          ylabel = "Ratio", palette = palette, style = style
        )
      )
      figs[["ratios"]] <- figs[["ratios_twoway"]]
    }
  }

  # --- Composition charts (always generated) ---
  pct_cols_all <- colnames(processed$percentages)
  top15_pct <- head(names(sort(colMeans(processed$percentages, na.rm = TRUE),
                                decreasing = TRUE)), 15)
  if (length(top15_pct) > 0) {
    pie_df <- cbind(
      processed$sample_data[, group_col, drop = FALSE],
      processed$percentages[, top15_pct, drop = FALSE]
    )
    figs[["percentages_pie"]] <- .safe_plot(
      plot_composition_pie_charts(pie_df, group_col, top15_pct, palette = palette)
    )
    figs[["percentages_bars"]] <- .safe_plot(
      plot_composition_horizontal_bars(pie_df, group_col, top15_pct,
                                        palette = palette, style = style)
    )
    top12_pct <- head(top15_pct, 12)
    stk_df <- cbind(
      processed$sample_data[, group_col, drop = FALSE],
      processed$percentages[, top12_pct, drop = FALSE]
    )
    figs[["percentages_stacked"]] <- .safe_plot(
      plot_composition_stacked_horizontal(stk_df, group_col, top12_pct, style = style)
    )
  }

  # Remove NULLs
  figs <- Filter(Negate(is.null), figs)
  figs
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

#' Write a ggplot figure to a temp PDF file; returns path
.fig_to_pdf_tempfile <- function(gg_obj, width = 10, height = 7) {
  tmp <- tempfile(fileext = ".pdf")
  tryCatch({
    ggplot2::ggsave(tmp, plot = gg_obj, width = width, height = height, device = "pdf")
    tmp
  }, error = function(e) NULL)
}

#' Create a ZIP archive with all analysis results
create_results_zip <- function(processed, analysis_results,
                                 figures_list = list(),
                                 outpath      = tempfile(fileext = ".zip"),
                                 alpha        = 0.05) {
  if (!has_zip) {
    message("zip package not available \u2013 cannot create ZIP")
    return(NULL)
  }

  tmp_dir <- tempfile()
  dir.create(tmp_dir)
  dir.create(file.path(tmp_dir, "data"))
  dir.create(file.path(tmp_dir, "figures"))
  dir.create(file.path(tmp_dir, "reports"))

  # Metadata: include sample ID, factor columns, group, and other meta
  s <- processed$structure
  id_cols <- character(0)
  if (!is.null(s$sample_id_col)) id_cols <- c(id_cols, s$sample_id_col)
  fac_cols <- unlist(s$factors)
  if (length(fac_cols) > 0) id_cols <- c(id_cols, fac_cols)
  if (!is.null(s$group_col)) id_cols <- c(id_cols, s$group_col)
  if (length(s$other_meta_cols) > 0) id_cols <- c(id_cols, s$other_meta_cols)
  id_cols <- unique(id_cols)
  id_cols <- id_cols[id_cols %in% colnames(processed$sample_data)]
  metadata <- if (length(id_cols) > 0)
    processed$sample_data[, id_cols, drop = FALSE]
  else data.frame(Row = seq_len(nrow(processed$sample_data)))

  # Data files
  write.csv(cbind(metadata, processed$concentrations),
            file.path(tmp_dir, "data", "concentrations.csv"), row.names = FALSE)
  write.csv(cbind(metadata, processed$totals),
            file.path(tmp_dir, "data", "totals.csv"), row.names = FALSE)
  write.csv(cbind(metadata, processed$ratios),
            file.path(tmp_dir, "data", "ratios.csv"), row.names = FALSE)
  write.csv(cbind(metadata, processed$percentages),
            file.path(tmp_dir, "data", "percentages.csv"), row.names = FALSE)

  # Full analysis CSV (all data merged)
  full_df <- cbind(metadata, processed$concentrations, processed$totals,
                   processed$ratios, processed$percentages)
  write.csv(full_df,
            file.path(tmp_dir, "data", "full_analysis.csv"), row.names = FALSE)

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

  # Figures (both PNG and PDF)
  for (fig_name in names(figures_list)) {
    fig <- figures_list[[fig_name]]
    if (!is.null(fig)) {
      # PNG
      tmp_png <- .fig_to_tempfile(fig)
      if (!is.null(tmp_png) && file.exists(tmp_png))
        file.copy(tmp_png, file.path(tmp_dir, "figures", paste0(fig_name, ".png")))
      # PDF
      tmp_pdf <- .fig_to_pdf_tempfile(fig)
      if (!is.null(tmp_pdf) && file.exists(tmp_pdf))
        file.copy(tmp_pdf, file.path(tmp_dir, "figures", paste0(fig_name, ".pdf")))
    }
  }

  # README
  n_figs <- length(list.files(file.path(tmp_dir, "figures")))
  writeLines(
    c("Sphingolipid Analysis Results",
      "==============================",
      sprintf("Generated: %s", Sys.time()),
      "",
      "Contents:",
      "  data/sphingolipid_all_data.xlsx  (Primary data, with LOD highlighting)",
      "  data/concentrations.csv",
      "  data/totals.csv  |  ratios.csv  |  percentages.csv",
      "  data/full_analysis.csv  (All data merged)",
      "  reports/statistical_report.xlsx",
      sprintf("  figures/  (%d files: PNG + PDF for all plots)", n_figs),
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
