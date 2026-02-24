# =============================================================================
# Data Processing Module for Sphingolipid Analysis
# =============================================================================
# R equivalent of modules/data_processing.py
#
# Handles:
# 1. Loading Excel / ODS files (multi-sheet, auto-detection)
# 2. Detecting data structure (group col, sample ID col, sphingolipid cols)
# 3. Per-analyte LOD extraction from standard curves
# 4. Data cleaning (LOD replacement, type coercion)
# 5. Calculating concentrations, percentages, totals, ratios
# 6. Two-way factorial design detection (Factor_ prefix or metadata sheet)

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
})

# Try to load readODS for .ods files
has_readODS <- requireNamespace("readODS", quietly = TRUE)

# --------------------------------------------------------------------------
# Constants
# --------------------------------------------------------------------------
LOD_STRING_VALUES <- c("-----", "----", "---", "LOD", "BLQ", "ND", "N/D",
                        "<LOD", "<LOQ", "BLOQ", "", "NA", "N/A", "nd", "blq")

STANDARD_PATTERNS <- c("std\\s*\\d+", "standard", "cal\\s*\\d+",
                        "calibr", "qc\\s*\\d*", "blank")

SAMPLE_ID_PATTERNS <- c("^sample[\\s_-]*(id|name|#)?$", "^name$",
                         "^id$", "^specimen$")

GROUP_PATTERNS <- c("^(group|type|category|class|condition|treatment)$",
                    "^sample[\\s_-]*type$")

PREFERRED_SHEET_PATTERNS <- c("serum[\\s_-]*c", "plasma[\\s_-]*c",
                               "processed", "corrected", "final", "results",
                               "dry[\\s_-]*(content|fecal)", "liver")

LCMS_DATA_PATTERNS <- c("lc[\\s_-]*ms[\\s_-]*data", "^data$",
                         "raw[\\s_-]*data", "standards")

# --------------------------------------------------------------------------
# Internal helpers
# --------------------------------------------------------------------------

.is_lod_string <- function(x) {
  str_trim(as.character(x)) %in% LOD_STRING_VALUES |
    grepl("^[-]+$", str_trim(as.character(x)))
}

.matches_any <- function(string, patterns) {
  any(sapply(patterns, function(p) grepl(p, string, ignore.case = TRUE, perl = TRUE)))
}

.get_sheet_names <- function(filepath) {
  ext <- tolower(tools::file_ext(filepath))
  if (ext == "ods") {
    if (!has_readODS) stop("readODS package required for .ods files. Install with: install.packages('readODS')")
    readODS::list_ods_sheets(filepath)
  } else {
    readxl::excel_sheets(filepath)
  }
}

.read_sheet_raw <- function(filepath, sheet) {
  ext <- tolower(tools::file_ext(filepath))
  if (ext == "ods") {
    readODS::read_ods(filepath, sheet = sheet, col_names = FALSE, na = "")
  } else {
    readxl::read_excel(filepath, sheet = sheet, col_names = FALSE, na = "")
  }
}

# --------------------------------------------------------------------------
# Sheet selection
# --------------------------------------------------------------------------

.find_best_sheet <- function(sheet_names) {
  # Check for preferred sheet names first
  for (pat in PREFERRED_SHEET_PATTERNS) {
    matches <- grep(pat, sheet_names, ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) return(matches[1])
  }
  # Fall back: skip LC-MS/data sheets
  for (sheet in sheet_names) {
    if (!.matches_any(sheet, LCMS_DATA_PATTERNS)) return(sheet)
  }
  sheet_names[1]
}

.find_lcms_sheet <- function(sheet_names) {
  for (pat in LCMS_DATA_PATTERNS) {
    matches <- grep(pat, sheet_names, ignore.case = TRUE, value = TRUE)
    if (length(matches) > 0) return(matches[1])
  }
  # Check first sheet if it looks like LC-MS
  if (length(sheet_names) > 0) {
    first_lower <- tolower(sheet_names[1])
    if (any(sapply(c("lc","data","ms"), function(x) grepl(x, first_lower)))) {
      return(sheet_names[1])
    }
  }
  NULL
}

# --------------------------------------------------------------------------
# Public helper: list sample sheets for UI selection
# --------------------------------------------------------------------------

#' Get sample (non-infrastructure) sheets from a file
#'
#' @param filepath Path to Excel / ODS file
#' @return list with sample_sheets, best_sheet, all_sheets
get_sample_sheets <- function(filepath) {
  sheet_names <- .get_sheet_names(filepath)

  # Identify LC-MS / standards sheets
  lcms_sheets <- character(0)
  for (pat in LCMS_DATA_PATTERNS) {
    matches <- grep(pat, sheet_names, ignore.case = TRUE, value = TRUE)
    lcms_sheets <- union(lcms_sheets, matches)
  }
  # Heuristic from .find_lcms_sheet: first sheet containing "lc", "data", "ms"
  if (length(sheet_names) > 0) {
    first_lower <- tolower(sheet_names[1])
    if (any(sapply(c("lc", "data", "ms"), function(x) grepl(x, first_lower)))) {
      lcms_sheets <- union(lcms_sheets, sheet_names[1])
    }
  }

  # Identify metadata sheets
  meta_sheets <- grep("metadata|sample.meta|factors", sheet_names,
                       ignore.case = TRUE, value = TRUE)

  # Sample sheets = everything except LC-MS + metadata
  infra_sheets  <- union(lcms_sheets, meta_sheets)
  sample_sheets <- setdiff(sheet_names, infra_sheets)

  # Fallback: if filtering removed everything, return all sheets

  if (length(sample_sheets) == 0) sample_sheets <- sheet_names

  best_sheet <- .find_best_sheet(sheet_names)
  if (!(best_sheet %in% sample_sheets) && length(sample_sheets) > 0) {
    best_sheet <- .find_best_sheet(sample_sheets)
  }

  list(
    sample_sheets = sample_sheets,
    best_sheet    = best_sheet,
    all_sheets    = sheet_names
  )
}

# --------------------------------------------------------------------------
# Header / data-start detection
# --------------------------------------------------------------------------

.find_header_row <- function(raw_df, sphingolipid_panel) {
  # Scan first 15 rows for a row containing >=2 known sphingolipid names
  panel_names <- sphingolipid_panel$abbreviation
  max_scan <- min(15, nrow(raw_df))
  
  best_row <- 1
  best_count <- 0
  
  for (i in seq_len(max_scan)) {
    row_vals <- as.character(unlist(raw_df[i, ]))
    count <- sum(row_vals %in% panel_names)
    if (count > best_count) {
      best_count <- count
      best_row <- i
    }
  }
  best_row
}

# --------------------------------------------------------------------------
# Structure detection
# --------------------------------------------------------------------------

#' Detect data structure from a raw (no-header) data frame
#' Returns a list with structure metadata
detect_structure <- function(raw_df, sphingolipid_panel = SPHINGOLIPID_PANEL) {
  header_row <- .find_header_row(raw_df, sphingolipid_panel)
  
  # Set header
  headers <- as.character(unlist(raw_df[header_row, ]))
  
  # Data rows start after header
  data_df <- raw_df[(header_row + 1):nrow(raw_df), ]
  colnames(data_df) <- headers
  data_df <- data_df[!apply(data_df, 1, function(r) all(is.na(r))), ]  # drop empty rows
  
  panel_names <- sphingolipid_panel$abbreviation
  
  # Identify sphingolipid columns (exact match to panel)
  sl_cols <- headers[headers %in% panel_names]
  
  # Identify metadata columns
  non_sl <- headers[!(headers %in% panel_names) & !is.na(headers) & headers != ""]
  
  sample_id_col <- NULL
  group_col     <- NULL
  other_meta    <- character(0)
  
  for (col in non_sl) {
    col_lower <- tolower(str_trim(col))
    
    # Sample ID detection
    if (.matches_any(col_lower, SAMPLE_ID_PATTERNS)) {
      if (is.null(sample_id_col)) sample_id_col <- col
    # Group detection
    } else if (.matches_any(col_lower, GROUP_PATTERNS) ||
               col_lower %in% c("type", "group", "condition", "treatment")) {
      if (is.null(group_col)) group_col <- col
    } else if (!grepl("^factor_", col, ignore.case = TRUE)) {
      other_meta <- c(other_meta, col)
    }
  }
  
  # If no explicit group col found, use first non-SL, non-Factor_ column that
  # contains repeated string values (likely a grouping variable)
  if (is.null(group_col) && length(non_sl) > 0) {
    for (col in non_sl) {
      # Skip Factor_ prefix columns – they are handled by two-way detection later
      if (grepl("^factor_", col, ignore.case = TRUE)) next
      if (col %in% colnames(data_df)) {
        vals <- data_df[[col]]
        n_unique <- length(unique(na.omit(vals)))
        n_total  <- sum(!is.na(vals))
        if (n_unique >= 2 && n_unique <= (n_total * 0.8) && n_total > 0) {
          group_col <- col
          break
        }
      }
    }
  }
  
  list(
    header_row       = header_row,
    headers          = headers,
    sample_id_col    = sample_id_col,
    group_col        = group_col,
    other_meta_cols  = other_meta,
    sphingolipid_cols = sl_cols,
    n_factors        = 0L,
    factors          = list(),
    factor_source    = "",
    analyte_lods     = list(),
    analyte_lod_counts = list(),
    analyte_lod_rows = list(),
    lod_source       = "default",
    sheet_used       = NULL
  )
}

# --------------------------------------------------------------------------
# Parse raw data into a clean sample data frame
# --------------------------------------------------------------------------

.parse_data <- function(raw_df, structure) {
  header_row <- structure$header_row
  headers    <- structure$headers
  
  data_df <- raw_df[(header_row + 1):nrow(raw_df), ]
  colnames(data_df) <- headers
  data_df <- data_df[!apply(data_df, 1, function(r) all(is.na(r))), ]
  
  # Remove standard / calibration rows
  group_col <- structure$group_col
  if (!is.null(group_col) && group_col %in% colnames(data_df)) {
    std_mask <- grepl(paste(STANDARD_PATTERNS, collapse = "|"),
                      as.character(data_df[[group_col]]),
                      ignore.case = TRUE)
    data_df <- data_df[!std_mask, ]
  }
  
  # Also remove rows where sample ID looks like a standard
  sid <- structure$sample_id_col
  if (!is.null(sid) && sid %in% colnames(data_df)) {
    std_mask2 <- grepl(paste(STANDARD_PATTERNS, collapse = "|"),
                       as.character(data_df[[sid]]),
                       ignore.case = TRUE)
    data_df <- data_df[!std_mask2, ]
  }
  
  # Remove "Data Filename"-style rows with std patterns
  if ("Data Filename" %in% colnames(data_df)) {
    std_mask3 <- grepl(paste(STANDARD_PATTERNS, collapse = "|"),
                       as.character(data_df[["Data Filename"]]),
                       ignore.case = TRUE)
    data_df <- data_df[!std_mask3, ]
  }
  
  rownames(data_df) <- NULL
  data_df
}

# --------------------------------------------------------------------------
# LOD extraction from standard curves
# --------------------------------------------------------------------------

#' Extract per-analyte LODs from the LC-MS standards sheet
#' Uses the minimum positive standard concentration as LOD
extract_lods_from_standards <- function(filepath, sl_cols) {
  sheet_names <- tryCatch(.get_sheet_names(filepath), error = function(e) character(0))
  lcms_sheet  <- .find_lcms_sheet(sheet_names)
  
  if (is.null(lcms_sheet)) return(list())
  
  raw <- tryCatch(.read_sheet_raw(filepath, lcms_sheet), error = function(e) NULL)
  if (is.null(raw)) return(list())
  
  # Find header row
  panel <- SPHINGOLIPID_PANEL
  header_row <- .find_header_row(raw, panel)
  
  if (header_row > nrow(raw)) return(list())
  
  headers <- as.character(unlist(raw[header_row, ]))
  if (nrow(raw) <= header_row) return(list())
  
  data_part <- raw[(header_row + 1):nrow(raw), ]
  colnames(data_part) <- headers
  
  # Find filename column
  fn_col <- headers[grepl("data.filename|filename|data file", headers, ignore.case = TRUE)][1]
  
  # Find standard rows
  std_rows <- which(apply(data_part, 1, function(r) {
    val <- if (!is.null(fn_col) && fn_col %in% names(r)) r[[fn_col]] else r[[1]]
    grepl(paste(STANDARD_PATTERNS, collapse = "|"), as.character(val), ignore.case = TRUE)
  }))
  
  if (length(std_rows) == 0) return(list())
  
  std_data <- data_part[std_rows, ]
  
  # For each sphingolipid column, find minimum positive value in std rows
  lods <- list()
  for (col in sl_cols) {
    if (col %in% colnames(std_data)) {
      vals <- suppressWarnings(as.numeric(as.character(std_data[[col]])))
      pos_vals <- vals[!is.na(vals) & vals > 0]
      if (length(pos_vals) > 0) {
        lods[[col]] <- min(pos_vals)
      }
    }
  }
  lods
}

# --------------------------------------------------------------------------
# Data cleaning: handle LOD replacements
# --------------------------------------------------------------------------

#' Clean one sphingolipid column: replace below-LOD strings and apply strategy
.clean_sl_column <- function(vals_raw, lod_val, lod_handling) {
  n <- length(vals_raw)
  numeric_vals <- suppressWarnings(as.numeric(as.character(vals_raw)))
  
  # Identify LOD positions: NA after coercion OR matched LOD strings
  is_lod <- .is_lod_string(vals_raw) | is.na(numeric_vals)
  # But don't flag genuinely NA (empty) as below-LOD if they were truly empty
  # Keep track of which ones we replaced
  lod_rows <- which(is_lod)
  
  replacement <- switch(lod_handling,
    "zero"     = 0,
    "lod"      = lod_val,
    "half_lod" = lod_val / 2,
    "drop"     = NA_real_,
    "half_min" = NA_real_,  # handled after
    NA_real_
  )
  
  cleaned <- numeric_vals
  cleaned[is_lod] <- replacement
  
  if (lod_handling == "half_min") {
    pos_vals <- cleaned[!is.na(cleaned) & cleaned > 0 & !is_lod]
    half_min <- if (length(pos_vals) > 0) min(pos_vals) / 2 else lod_val / 2
    cleaned[is_lod] <- half_min
  }
  
  list(values = cleaned, lod_rows = lod_rows)
}

#' Apply LOD cleaning to full data frame
clean_data <- function(df, structure, lod_handling = "half_lod", analyte_lods = list(), default_lod = 1.0) {
  sl_cols <- structure$sphingolipid_cols
  lod_counts <- list()
  lod_rows_map <- list()
  
  for (col in sl_cols) {
    if (!(col %in% colnames(df))) next
    lod_val <- if (!is.null(analyte_lods[[col]])) analyte_lods[[col]] else default_lod
    
    result <- .clean_sl_column(df[[col]], lod_val, lod_handling)
    df[[col]]         <- result$values
    lod_counts[[col]] <- length(result$lod_rows)
    lod_rows_map[[col]] <- result$lod_rows - 1  # 0-indexed for compat
  }
  
  attr(df, "lod_counts") <- lod_counts
  attr(df, "lod_rows")   <- lod_rows_map
  df
}

# --------------------------------------------------------------------------
# Two-way factor detection
# --------------------------------------------------------------------------

.detect_factor_prefix_columns <- function(df, structure) {
  factor_cols <- grep("^factor_", colnames(df), ignore.case = TRUE, value = TRUE)
  if (length(factor_cols) < 2) return(list())
  
  factors <- list()
  for (col in factor_cols[1:min(2, length(factor_cols))]) {
    display_name <- sub("^factor_", "", col, ignore.case = TRUE)
    factors[[display_name]] <- col
  }
  factors
}

.detect_metadata_sheet <- function(filepath, df, structure) {
  sheet_names <- tryCatch(.get_sheet_names(filepath), error = function(e) character(0))
  meta_sheets <- grep("metadata|sample.meta|factors", sheet_names,
                      ignore.case = TRUE, value = TRUE)
  if (length(meta_sheets) == 0) return(list())
  
  meta_raw <- tryCatch(.read_sheet_raw(filepath, meta_sheets[1]), error = function(e) NULL)
  if (is.null(meta_raw)) return(list())
  
  # Try to parse headers and find factor columns
  if (nrow(meta_raw) < 2) return(list())
  
  headers <- as.character(unlist(meta_raw[1, ]))
  factor_cols <- grep("^factor_", headers, ignore.case = TRUE, value = TRUE)
  if (length(factor_cols) < 2) return(list())
  
  factors <- list()
  for (col in factor_cols[1:min(2, length(factor_cols))]) {
    display_name <- sub("^factor_", "", col, ignore.case = TRUE)
    factors[[display_name]] <- col
  }
  factors
}

# --------------------------------------------------------------------------
# Derived calculations: percentages, totals, ratios
# --------------------------------------------------------------------------

#' Calculate % of total sphingolipid pool for each species
calculate_percentages <- function(df, sl_cols) {
  sl_df <- df[, sl_cols, drop = FALSE]
  # Force numeric (check.names=FALSE preserves column names with spaces/hyphens)
  sl_df <- data.frame(lapply(sl_df, function(x) suppressWarnings(as.numeric(as.character(x)))), check.names = FALSE)
  
  total_pool <- rowSums(sl_df, na.rm = TRUE)
  total_pool[total_pool == 0] <- NA
  
  pct_df <- sweep(sl_df, 1, total_pool, "/") * 100
  colnames(pct_df) <- paste0(sl_cols, "_pct")
  pct_df
}

#' Calculate class/group totals
calculate_totals <- function(df, sl_cols) {
  sl_df <- df[, sl_cols, drop = FALSE]
  sl_df <- data.frame(lapply(sl_df, function(x) suppressWarnings(as.numeric(as.character(x)))), check.names = FALSE)
  
  totals <- data.frame(row.names = seq_len(nrow(sl_df)))
  
  # Total all
  totals$total_all <- rowSums(sl_df, na.rm = TRUE)
  
  # By class
  groups <- list(
    total_ceramides        = get_ceramides(),
    total_dihydroceramides = get_dihydroceramides(),
    total_sphingomyelins   = get_sphingomyelins(),
    sphingoid_bases        = get_sphingoid_bases(),
    sphingoid_base_phosphates = get_sphingoid_base_phosphates(),
    hexosylceramides       = get_hexosylceramides(),
    ceramide_1_phosphates  = get_ceramide_1_phosphates(),
    very_long_chain        = get_very_long_chain(),
    long_chain             = get_long_chain(),
    medium_chain           = get_medium_chain(),
    short_chain            = get_short_chain(),
    saturated              = get_saturated(),
    unsaturated            = get_unsaturated()
  )
  
  for (grp_name in names(groups)) {
    avail <- intersect(groups[[grp_name]], sl_cols)
    if (length(avail) > 0) {
      totals[[grp_name]] <- rowSums(sl_df[, avail, drop = FALSE], na.rm = TRUE)
    }
  }
  
  totals
}

#' Calculate clinical ratios
calculate_ratios <- function(df, sl_cols, lod_value = 1.0) {
  sl_df <- df[, sl_cols, drop = FALSE]
  sl_df <- data.frame(lapply(sl_df, function(x) suppressWarnings(as.numeric(as.character(x)))), check.names = FALSE)
  
  ratios <- data.frame(row.names = seq_len(nrow(sl_df)))
  
  for (ratio_name in names(CLINICAL_RATIOS)) {
    spec <- CLINICAL_RATIOS[[ratio_name]]
    num_spec <- spec$num
    den_spec <- spec$den
    
    # Expand group references
    expand_spec <- function(s) {
      res <- character(0)
      for (item in s) {
        if (item %in% names(ANALYSIS_GROUPS)) {
          res <- c(res, ANALYSIS_GROUPS[[item]])
        } else {
          res <- c(res, item)
        }
      }
      res
    }
    
    num_cols <- intersect(expand_spec(num_spec), sl_cols)
    den_cols <- intersect(expand_spec(den_spec), sl_cols)
    
    if (length(num_cols) > 0 && length(den_cols) > 0) {
      numerator   <- rowSums(sl_df[, num_cols, drop = FALSE], na.rm = TRUE)
      denominator <- rowSums(sl_df[, den_cols, drop = FALSE], na.rm = TRUE)
      denominator[denominator == 0] <- lod_value / 2
      ratios[[ratio_name]] <- numerator / denominator
    }
  }
  
  ratios
}

# --------------------------------------------------------------------------
# Main entry point
# --------------------------------------------------------------------------

#' Load and fully process a sphingolipid data file
#'
#' @param filepath Path to Excel / ODS file
#' @param lod_handling One of "half_lod", "lod", "zero", "half_min", "drop"
#' @param lod_value Fallback LOD value (ng/mL) when auto-detection fails
#' @param sheet_name Override sheet selection (NULL = auto-detect)
#' @return A list (ProcessedData) with all results
load_and_process <- function(filepath, lod_handling = "half_lod",
                              lod_value = 1.0, sheet_name = NULL) {
  
  sheet_names <- .get_sheet_names(filepath)
  
  # Select main data sheet
  selected_sheet <- if (!is.null(sheet_name)) sheet_name else .find_best_sheet(sheet_names)
  raw_df <- .read_sheet_raw(filepath, selected_sheet)
  
  # Detect structure
  structure <- detect_structure(raw_df)
  structure$sheet_used <- selected_sheet
  
  # Extract per-analyte LODs from standards sheet
  analyte_lods <- extract_lods_from_standards(filepath, structure$sphingolipid_cols)
  
  if (length(analyte_lods) > 0) {
    structure$analyte_lods <- analyte_lods
    structure$lod_source   <- "standards"
  } else {
    structure$analyte_lods <- setNames(
      as.list(rep(lod_value, length(structure$sphingolipid_cols))),
      structure$sphingolipid_cols
    )
    structure$lod_source <- "default"
  }
  
  # Parse sample data (no standards)
  sample_df <- .parse_data(raw_df, structure)
  
  # Clean data (LOD handling)
  sample_df <- clean_data(sample_df, structure,
                           lod_handling  = lod_handling,
                           analyte_lods  = structure$analyte_lods,
                           default_lod   = lod_value)
  
  structure$analyte_lod_counts <- attr(sample_df, "lod_counts")
  structure$analyte_lod_rows   <- attr(sample_df, "lod_rows")
  
  # Detect two-way factors
  meta_factors   <- .detect_metadata_sheet(filepath, sample_df, structure)
  prefix_factors <- .detect_factor_prefix_columns(sample_df, structure)
  
  if (length(meta_factors) >= 2) {
    structure$factors       <- meta_factors
    structure$n_factors     <- min(length(meta_factors), 2L)
    structure$factor_source <- "metadata_sheet"
  } else if (length(prefix_factors) >= 2) {
    structure$factors       <- prefix_factors
    structure$n_factors     <- min(length(prefix_factors), 2L)
    structure$factor_source <- "prefix_columns"
  }
  
  # When two-way factors are detected but no separate group column exists,
  # create an interaction column so one-way tests can still run as fallback
  # and the "Groups" info box shows meaningful labels.
  if (structure$n_factors >= 2) {
    fac_cols <- unlist(structure$factors)          # e.g. c("Factor_Sex", "Factor_Age")
    # If group_col is NULL or IS one of the factor columns, build interaction
    if (is.null(structure$group_col) ||
        structure$group_col %in% fac_cols) {
      fa <- as.character(sample_df[[ fac_cols[1] ]])
      fb <- as.character(sample_df[[ fac_cols[2] ]])
      interaction_vals <- paste(fa, fb, sep = ":")
      # Mark rows where either factor is NA (e.g. note rows, empty rows)
      interaction_vals[is.na(sample_df[[ fac_cols[1] ]]) |
                       is.na(sample_df[[ fac_cols[2] ]]) |
                       trimws(fa) == "" | trimws(fb) == ""] <- NA
      sample_df[["Group_Interaction"]] <- interaction_vals
      structure$group_col <- "Group_Interaction"
    }
  }
  
  # Get concentration columns
  sl_cols <- intersect(structure$sphingolipid_cols, colnames(sample_df))
  concentrations <- sample_df[, sl_cols, drop = FALSE]
  
  # Force numeric
  for (col in sl_cols) {
    sample_df[[col]] <- suppressWarnings(as.numeric(as.character(sample_df[[col]])))
  }
  concentrations <- sample_df[, sl_cols, drop = FALSE]
  
  # Derived calculations
  percentages <- calculate_percentages(sample_df, sl_cols)
  totals      <- calculate_totals(sample_df, sl_cols)
  ratios      <- calculate_ratios(sample_df, sl_cols, lod_value = lod_value)
  
  list(
    raw_data       = raw_df,
    sample_data    = sample_df,
    structure      = structure,
    concentrations = concentrations,
    percentages    = percentages,
    totals         = totals,
    ratios         = ratios
  )
}

# --------------------------------------------------------------------------
# Data quality assessment
# --------------------------------------------------------------------------

validate_data_quality <- function(processed) {
  sl_cols <- processed$structure$sphingolipid_cols
  group_col <- processed$structure$group_col
  
  q <- list(
    n_samples              = nrow(processed$sample_data),
    n_sphingolipids_detected = length(sl_cols),
    n_groups               = NA,
    groups                 = NULL,
    lod_source             = processed$structure$lod_source,
    analyte_lods           = processed$structure$analyte_lods,
    analyte_lod_counts     = processed$structure$analyte_lod_counts
  )
  
  if (!is.null(group_col) && group_col %in% colnames(processed$sample_data)) {
    grps <- unique(na.omit(processed$sample_data[[group_col]]))
    q$n_groups <- length(grps)
    q$groups   <- grps
  }
  
  q
}
