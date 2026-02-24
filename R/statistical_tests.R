# =============================================================================
# Statistical Testing Module for Sphingolipid Analysis
# =============================================================================
# R equivalent of modules/statistical_tests.py
#
# 1. Assumption testing (normality, homoscedasticity)
# 2. Automatic test selection
# 3. Effect size calculations
# 4. Post-hoc tests with multiple comparison correction
# 5. Two-way ANOVA (parametric + ART for non-parametric)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stats)
})

# Optional packages
has_car    <- requireNamespace("car",     quietly = TRUE)
has_rstatix <- requireNamespace("rstatix", quietly = TRUE)
has_ARTool  <- requireNamespace("ARTool",  quietly = TRUE)

# --------------------------------------------------------------------------
# Normality testing
# --------------------------------------------------------------------------

#' Test normality for a numeric vector (Shapiro-Wilk or Anderson-Darling)
#' Returns: list(stat, pvalue, passed)
check_normality <- function(x, alpha = 0.05) {
  x <- as.numeric(na.omit(x))
  if (length(x) < 3)  return(list(stat = NA, pvalue = 1, passed = TRUE))
  if (length(x) > 5000) x <- sample(x, 5000)
  
  # Shapiro-Wilk  (works up to n=5000, but really n=3..5000)
  res <- tryCatch(shapiro.test(x), error = function(e) NULL)
  if (!is.null(res)) {
    return(list(stat = res$statistic, pvalue = res$p.value,
                passed = res$p.value > alpha))
  }
  list(stat = NA, pvalue = 1, passed = TRUE)
}

#' Test normality for all groups
#' Returns list with per-group results and overall decision
check_all_normality <- function(df, value_col, group_col, alpha = 0.05) {
  groups      <- unique(na.omit(df[[group_col]]))
  per_group   <- list()
  all_passed  <- TRUE
  
  for (g in groups) {
    vals <- df[[value_col]][df[[group_col]] == g]
    res  <- check_normality(vals, alpha)
    per_group[[as.character(g)]] <- res
    if (!res$passed) all_passed <- FALSE
  }
  
  list(per_group = per_group, overall_normality = all_passed,
       group_sizes = setNames(
         sapply(groups, function(g) sum(!is.na(df[[value_col]][df[[group_col]] == g]))),
         groups
       ))
}

# --------------------------------------------------------------------------
# Homoscedasticity (Levene's test)
# --------------------------------------------------------------------------

check_homoscedasticity <- function(df, value_col, group_col, alpha = 0.05) {
  if (has_car) {
    res <- tryCatch(
      car::leveneTest(as.formula(paste("`", value_col, "` ~ factor(`", group_col, "`)", sep="")),
                      data = df, center = "median"),
      error = function(e) NULL
    )
    if (!is.null(res)) {
      pval <- res$`Pr(>F)`[1]
      return(list(stat = res$`F value`[1], pvalue = pval, passed = pval > alpha))
    }
  }
  # Fallback: Bartlett's test
  res <- tryCatch(
    bartlett.test(df[[value_col]], df[[group_col]]),
    error = function(e) NULL
  )
  if (!is.null(res)) {
    return(list(stat = res$statistic, pvalue = res$p.value,
                passed = res$p.value > alpha))
  }
  list(stat = NA, pvalue = 1, passed = TRUE)
}

# --------------------------------------------------------------------------
# Effect sizes
# --------------------------------------------------------------------------

#' Cohen's d for two-group comparison
cohens_d <- function(x, y) {
  x <- na.omit(x); y <- na.omit(y)
  if (length(x) < 2 || length(y) < 2) return(NA)
  n1 <- length(x); n2 <- length(y)
  pooled_sd <- sqrt(((n1-1)*var(x) + (n2-1)*var(y)) / (n1+n2-2))
  if (pooled_sd == 0) return(NA)
  abs(mean(x) - mean(y)) / pooled_sd
}

#' Rank-biserial correlation (Mann-Whitney effect size)
rank_biserial <- function(x, y) {
  x <- na.omit(x); y <- na.omit(y)
  n1 <- length(x); n2 <- length(y)
  if (n1 == 0 || n2 == 0) return(NA)
  U <- wilcox.test(x, y)$statistic
  r <- 1 - (2 * U) / (n1 * n2)
  abs(r)
}

#' Eta-squared from F statistic
eta_squared_from_F <- function(F_stat, df_num, df_den) {
  SS_between <- F_stat * df_num
  SS_total   <- SS_between + df_den
  SS_between / SS_total
}

#' Epsilon-squared for Kruskal-Wallis
epsilon_squared_kw <- function(H, n, k) {
  (H - k + 1) / (n - k)
}

#' Interpret effect size generically
interpret_effect_size <- function(d, type = "eta2") {
  if (is.na(d)) return("N/A")
  thresholds <- switch(type,
    "d"    = c(small = 0.2, medium = 0.5, large = 0.8),
    "r"    = c(small = 0.1, medium = 0.3, large = 0.5),
    "eta2" = c(small = 0.01, medium = 0.06, large = 0.14),
    c(small = 0.01, medium = 0.06, large = 0.14)
  )
  if (d >= thresholds["large"])  return("large")
  if (d >= thresholds["medium"]) return("medium")
  if (d >= thresholds["small"])  return("small")
  "negligible"
}

# --------------------------------------------------------------------------
# Post-hoc tests
# --------------------------------------------------------------------------

#' Tukey HSD post-hoc
.run_tukey <- function(df, value_col, group_col) {
  fit <- tryCatch(
    aov(as.formula(paste("`", value_col, "` ~ factor(`", group_col, "`)", sep="")), data = df),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)
  
  tuk <- tryCatch(TukeyHSD(fit), error = function(e) NULL)
  if (is.null(tuk)) return(NULL)
  
  res_mat <- tuk[[1]]
  data.frame(
    group1      = sub("-.*", "", rownames(res_mat)),
    group2      = sub(".*-", "", rownames(res_mat)),
    pvalue      = res_mat[, "p adj"],
    pvalue_adj  = res_mat[, "p adj"],
    significant = res_mat[, "p adj"] < 0.05,
    stringsAsFactors = FALSE
  )
}

#' Games-Howell post-hoc (via rstatix if available, else manual)
.run_games_howell <- function(df, value_col, group_col, alpha = 0.05) {
  if (has_rstatix) {
    res <- tryCatch(
      rstatix::games_howell_test(df,
                                  as.formula(paste("`", value_col, "` ~ `", group_col, "`", sep="")),
                                  conf.level = 1 - alpha),
      error = function(e) NULL
    )
    if (!is.null(res)) {
      return(data.frame(
        group1      = res$group1,
        group2      = res$group2,
        pvalue      = res$p.adj,
        pvalue_adj  = res$p.adj,
        significant = res$p.adj < alpha,
        stringsAsFactors = FALSE
      ))
    }
  }
  # Fallback to Tukey
  .run_tukey(df, value_col, group_col)
}

#' Dunn's post-hoc test
.run_dunn <- function(df, value_col, group_col, correction = "BH", alpha = 0.05) {
  if (has_rstatix) {
    res <- tryCatch(
      rstatix::dunn_test(df,
                          as.formula(paste("`", value_col, "` ~ `", group_col, "`", sep="")),
                          p.adjust.method = tolower(correction)),
      error = function(e) NULL
    )
    if (!is.null(res)) {
      return(data.frame(
        group1      = res$group1,
        group2      = res$group2,
        pvalue      = res$p,
        pvalue_adj  = res$p.adj,
        significant = res$p.adj < alpha,
        stringsAsFactors = FALSE
      ))
    }
  }
  NULL
}

# --------------------------------------------------------------------------
# Main analysis function: one-way / two-group
# --------------------------------------------------------------------------

#' Analyze one variable: check assumptions, choose test, run post-hoc
#' Returns a structured list (FullAnalysisResult equivalent)
analyze_variable <- function(df, value_col, group_col, alpha = 0.05) {
  df_clean <- df[!is.na(df[[group_col]]) &
                   as.character(df[[group_col]]) != "nan" &
                   !is.na(df[[value_col]]), ]
  
  groups      <- unique(df_clean[[group_col]])
  group_sizes <- setNames(
    sapply(groups, function(g) sum(df_clean[[group_col]] == g)),
    groups
  )
  total_n <- nrow(df_clean)
  
  if (total_n < 4 || length(groups) < 2) {
    return(.null_result(value_col, groups, alpha))
  }
  
  # ---- Assumption checks ----
  norm_res <- check_all_normality(df_clean, value_col, group_col, alpha)
  hom_res  <- check_homoscedasticity(df_clean, value_col, group_col, alpha)
  
  all_normal      <- norm_res$overall_normality
  equal_variances <- hom_res$passed
  n_groups        <- length(groups)
  min_group_size  <- min(group_sizes)
  
  # ---- Select test ----
  if (n_groups == 2) {
    g1 <- df_clean[[value_col]][df_clean[[group_col]] == groups[1]]
    g2 <- df_clean[[value_col]][df_clean[[group_col]] == groups[2]]
    
    if (all_normal && equal_variances && min_group_size >= 5) {
      # Student's t-test
      tt  <- t.test(g1, g2, var.equal = TRUE)
      es  <- cohens_d(g1, g2)
      return(.make_result_2grp("independent_t_test", tt$statistic, tt$p.value,
                               es, "cohens_d", groups, alpha,
                               tt$parameter, norm_res, hom_res, group_sizes))
    } else if (all_normal && !equal_variances && min_group_size >= 5) {
      # Welch's t-test
      tt <- t.test(g1, g2, var.equal = FALSE)
      es <- cohens_d(g1, g2)
      return(.make_result_2grp("welch_t_test", tt$statistic, tt$p.value,
                               es, "cohens_d", groups, alpha,
                               tt$parameter, norm_res, hom_res, group_sizes))
    } else {
      # Mann-Whitney U
      wt  <- wilcox.test(g1, g2, exact = FALSE)
      es  <- rank_biserial(g1, g2)
      return(.make_result_2grp("mann_whitney_u", wt$statistic, wt$p.value,
                               es, "rank_biserial_r", groups, alpha,
                               NULL, norm_res, hom_res, group_sizes))
    }
  } else {
    # ---- Multi-group ----
    if (all_normal && equal_variances) {
      # One-way ANOVA
      fit <- aov(as.formula(paste("`", value_col, "` ~ factor(`", group_col, "`)", sep="")),
                 data = df_clean)
      s   <- summary(fit)[[1]]
      F_stat <- s[1, "F value"]
      pval   <- s[1, "Pr(>F)"]
      df_num <- s[1, "Df"]
      df_den <- s[2, "Df"]
      es  <- eta_squared_from_F(F_stat, df_num, df_den)
      
      posthoc <- if (!is.null(pval) && pval < alpha) {
        if (equal_variances) .run_tukey(df_clean, value_col, group_col)
        else                 .run_games_howell(df_clean, value_col, group_col, alpha)
      } else NULL
      
      return(.make_result_multigrp("one_way_anova", F_stat, pval,
                                   es, "eta_squared", groups, alpha,
                                   posthoc, norm_res, hom_res, group_sizes))
      
    } else if (all_normal && !equal_variances) {
      # Welch's ANOVA
      wa <- tryCatch(oneway.test(as.formula(paste("`", value_col, "` ~ factor(`", group_col, "`)", sep="")),
                                 data = df_clean, var.equal = FALSE),
                     error = function(e) NULL)
      if (!is.null(wa)) {
        es <- eta_squared_from_F(wa$statistic, wa$parameter[1], wa$parameter[2])
        posthoc <- if (!is.na(wa$p.value) && wa$p.value < alpha)
          .run_games_howell(df_clean, value_col, group_col, alpha) else NULL
        return(.make_result_multigrp("welch_anova", wa$statistic, wa$p.value,
                                     es, "eta_squared", groups, alpha,
                                     posthoc, norm_res, hom_res, group_sizes))
      }
    }
    
    # Kruskal-Wallis (non-parametric fallback)
    kw  <- kruskal.test(as.formula(paste("`", value_col, "` ~ factor(`", group_col, "`)", sep="")),
                        data = df_clean)
    H   <- kw$statistic
    k   <- length(groups)
    es  <- max(0, epsilon_squared_kw(H, total_n, k))
    
    posthoc <- if (!is.na(kw$p.value) && kw$p.value < alpha)
      .run_dunn(df_clean, value_col, group_col, alpha = alpha) else NULL
    
    return(.make_result_multigrp("kruskal_wallis", H, kw$p.value,
                                  es, "epsilon_squared", groups, alpha,
                                  posthoc, norm_res, hom_res, group_sizes))
  }
}

# --------------------------------------------------------------------------
# Two-way ANOVA
# --------------------------------------------------------------------------

#' Run two-way ANOVA (parametric or ART fallback)
run_twoway_anova <- function(df, value_col, factor_a_col, factor_b_col,
                              alpha = 0.05) {
  df_clean <- df[!is.na(df[[value_col]]) &
                   !is.na(df[[factor_a_col]]) &
                   !is.na(df[[factor_b_col]]), ]
  
  if (nrow(df_clean) < 4) return(NULL)
  
  # Check normality overall
  all_vals     <- df_clean[[value_col]]
  norm_overall <- check_normality(all_vals, alpha)
  
  fa_name <- sub("^factor_", "", factor_a_col, ignore.case = TRUE)
  fb_name <- sub("^factor_", "", factor_b_col, ignore.case = TRUE)
  
  result <- list(
    variable_name  = value_col,
    factor_a_name  = fa_name,
    factor_b_name  = fb_name,
    factor_a_col   = factor_a_col,
    factor_b_col   = factor_b_col,
    test_type      = "two_way_anova",
    factor_a_stat  = NA, factor_a_pvalue  = NA, factor_a_df  = c(0, 0),
    factor_b_stat  = NA, factor_b_pvalue  = NA, factor_b_df  = c(0, 0),
    interaction_stat = NA, interaction_pvalue = NA, interaction_df = c(0, 0),
    interaction_significant = FALSE,
    effect_sizes   = list(),
    posthoc_results = NULL,
    anova_table    = NULL,
    alpha          = alpha,
    assumption_notes = ""
  )
  
  # Parametric two-way ANOVA
  fit <- tryCatch(
    aov(as.formula(paste0("`", value_col, "` ~ `", factor_a_col,
                          "` * `", factor_b_col, "`")),
        data = df_clean),
    error = function(e) NULL
  )
  
  if (!is.null(fit)) {
    s <- summary(fit)[[1]]
    rownames_s <- trimws(rownames(s))
    
    get_row <- function(pattern) {
      idx <- grep(pattern, rownames_s, ignore.case = TRUE)
      if (length(idx) > 0) s[idx[1], ] else NULL
    }
    
    fa_row   <- get_row(gsub("`", "", factor_a_col))
    fb_row   <- get_row(gsub("`", "", factor_b_col))
    int_row  <- get_row(":")
    res_row  <- get_row("Residuals")
    
    ss_total <- sum(s[, "Sum Sq"], na.rm = TRUE)
    
    extract_row <- function(row, name_suffix) {
      if (is.null(row)) return()
      f   <- row[, "F value"]
      p   <- row[, "Pr(>F)"]
      df1 <- row[, "Df"]
      df2 <- if (!is.null(res_row)) res_row[, "Df"] else NA
      ss  <- row[, "Sum Sq"]
      list(stat = f, pvalue = p, df = c(df1, df2),
           eta2 = ss / ss_total)
    }
    
    fa_data  <- extract_row(fa_row,  "A")
    fb_data  <- extract_row(fb_row,  "B")
    int_data <- extract_row(int_row, "AB")
    
    if (!is.null(fa_data)) {
      result$factor_a_stat   <- fa_data$stat
      result$factor_a_pvalue <- fa_data$pvalue
      result$factor_a_df     <- fa_data$df
      result$effect_sizes[[fa_name]] <- fa_data$eta2
    }
    if (!is.null(fb_data)) {
      result$factor_b_stat   <- fb_data$stat
      result$factor_b_pvalue <- fb_data$pvalue
      result$factor_b_df     <- fb_data$df
      result$effect_sizes[[fb_name]] <- fb_data$eta2
    }
    if (!is.null(int_data)) {
      result$interaction_stat      <- int_data$stat
      result$interaction_pvalue    <- int_data$pvalue
      result$interaction_df        <- int_data$df
      result$interaction_significant <- (!is.na(int_data$pvalue) && int_data$pvalue < alpha)
      result$effect_sizes[["interaction"]] <- int_data$eta2
    }
    
    # Post-hoc: simple main effects via pairwise.t.test within levels
    posthoc_rows <- list()
    fa_levels <- unique(df_clean[[factor_a_col]])
    for (fa_lvl in fa_levels) {
      sub_df <- df_clean[df_clean[[factor_a_col]] == fa_lvl, ]
      if (length(unique(sub_df[[factor_b_col]])) >= 2) {
        ph <- tryCatch(
          pairwise.t.test(sub_df[[value_col]], sub_df[[factor_b_col]],
                          p.adjust.method = "BH")$p.value,
          error = function(e) NULL
        )
        if (!is.null(ph)) {
          ph_df <- as.data.frame(as.table(ph))
          ph_df <- ph_df[!is.na(ph_df$Freq), ]
          ph_df$condition <- fa_lvl
          ph_df$factor_tested <- fb_name
          ph_df$significant <- ph_df$Freq < alpha
          posthoc_rows[[length(posthoc_rows)+1]] <- ph_df
        }
      }
    }
    if (length(posthoc_rows) > 0) {
      result$posthoc_results <- do.call(rbind, posthoc_rows)
    }
    
    # ANOVA table
    result$anova_table <- s
    
  } else if (has_ARTool) {
    # ART ANOVA fallback
    art_fit <- tryCatch({
      m <- ARTool::art(as.formula(paste0(value_col, " ~ ", factor_a_col,
                                         " * ", factor_b_col)),
                       data = df_clean)
      ARTool::anova(m)
    }, error = function(e) NULL)
    
    if (!is.null(art_fit)) {
      result$test_type <- "art_anova"
      result$assumption_notes <- "Non-parametric ART ANOVA used"
      # Parse ART output
      fa_row  <- art_fit[grepl(factor_a_col, art_fit$Term, ignore.case = TRUE), ]
      fb_row  <- art_fit[grepl(factor_b_col, art_fit$Term, ignore.case = TRUE), ]
      int_row <- art_fit[grepl(":", art_fit$Term), ]
      
      if (nrow(fa_row) > 0) {
        result$factor_a_stat   <- fa_row$F[1]
        result$factor_a_pvalue <- fa_row$`Pr(>F)`[1]
      }
      if (nrow(fb_row) > 0) {
        result$factor_b_stat   <- fb_row$F[1]
        result$factor_b_pvalue <- fb_row$`Pr(>F)`[1]
      }
      if (nrow(int_row) > 0) {
        result$interaction_stat      <- int_row$F[1]
        result$interaction_pvalue    <- int_row$`Pr(>F)`[1]
        result$interaction_significant <- (!is.na(int_row$`Pr(>F)`[1]) && int_row$`Pr(>F)`[1] < alpha)
      }
    }
  }
  
  # Wrap in FullTwoWayAnalysisResult structure
  list(
    variable_name   = value_col,
    twoway_result   = result,
    descriptive_stats = .cell_means(df_clean, value_col, factor_a_col, factor_b_col)
  )
}

.cell_means <- function(df, value_col, fa_col, fb_col) {
  tryCatch(
    df %>% group_by(.data[[fa_col]], .data[[fb_col]]) %>%
      summarise(n = n(), mean = mean(.data[[value_col]], na.rm=TRUE),
                sd = sd(.data[[value_col]], na.rm=TRUE), .groups="drop"),
    error = function(e) NULL
  )
}

# --------------------------------------------------------------------------
# Batch analysis across all variables
# --------------------------------------------------------------------------

#' Run analysis for all columns in a list
run_batch_analysis <- function(df, value_cols, group_col, alpha = 0.05,
                                progress_cb = NULL) {
  results <- list()
  for (i in seq_along(value_cols)) {
    col <- value_cols[i]
    if (!is.null(progress_cb)) progress_cb(i, length(value_cols), col)
    results[[col]] <- tryCatch(
      analyze_variable(df, col, group_col, alpha),
      error = function(e) .null_result(col, character(0), alpha)
    )
  }
  results
}

#' Run two-way batch analysis
run_batch_twoway <- function(df, value_cols, fa_col, fb_col, alpha = 0.05) {
  results <- list()
  for (col in value_cols) {
    results[[col]] <- tryCatch(
      run_twoway_anova(df, col, fa_col, fb_col, alpha),
      error = function(e) NULL
    )
  }
  results
}

# --------------------------------------------------------------------------
# APA formatting
# --------------------------------------------------------------------------

format_apa_statistics <- function(result) {
  if (is.null(result)) return("")
  
  test_type <- result$main_test$test_type
  stat      <- result$main_test$statistic
  pval      <- result$main_test$pvalue
  es        <- result$main_test$effect_size
  es_type   <- result$main_test$effect_size_type
  n_groups  <- length(result$assumptions$group_sizes)
  total_n   <- result$assumptions$total_n
  
  stat_str <- switch(test_type,
    "kruskal_wallis" = sprintf("H(%d) = %.2f", n_groups - 1, stat),
    "one_way_anova"  = sprintf("F(%d, %d) = %.2f",
                               n_groups - 1, total_n - n_groups, stat),
    "welch_anova"    = sprintf("F = %.2f", stat),
    "mann_whitney_u" = sprintf("U = %.2f", stat),
    "independent_t_test" = sprintf("t(%d) = %.2f", total_n - 2, stat),
    "welch_t_test"   = sprintf("t = %.2f", stat),
    sprintf("stat = %.2f", stat)
  )
  
  p_str <- if (!is.na(pval) && pval < 0.001) "p < .001"
           else if (!is.na(pval)) sprintf("p = %.3f", pval)
           else "p = NA"
  
  es_str <- if (!is.null(es) && !is.na(es)) {
    if (!is.null(es_type) && grepl("eta", es_type))
      sprintf("\u03b7\u00b2 = %.2f", es)
    else if (!is.null(es_type) && grepl("cohen", es_type, ignore.case=TRUE))
      sprintf("d = %.2f", es)
    else
      sprintf("ES = %.2f", es)
  } else ""
  
  paste(c(stat_str, p_str, es_str), collapse = ", ")
}

#' APA format for two-way result
format_twoway_apa <- function(twoway_result_wrapper) {
  if (is.null(twoway_result_wrapper)) return("")
  tw <- twoway_result_wrapper$twoway_result
  parts <- character(0)
  
  fa <- tw$factor_a_name; fb <- tw$factor_b_name
  fmt_f <- function(name, F_stat, pval, df_vec) {
    if (is.na(F_stat)) return(NULL)
    p_str <- if (pval < 0.001) "p < .001" else sprintf("p = %.3f", pval)
    sprintf("%s: F(%s) = %.2f, %s", name,
            paste(round(df_vec), collapse=","), F_stat, p_str)
  }
  
  p1 <- fmt_f(fa, tw$factor_a_stat, tw$factor_a_pvalue, tw$factor_a_df)
  p2 <- fmt_f(fb, tw$factor_b_stat, tw$factor_b_pvalue, tw$factor_b_df)
  p3 <- fmt_f(paste(fa, "×", fb), tw$interaction_stat,
               tw$interaction_pvalue, tw$interaction_df)
  
  paste(na.omit(c(p1, p2, p3)), collapse = "; ")
}

# --------------------------------------------------------------------------
# Significant differences summary
# --------------------------------------------------------------------------

get_significant_differences_summary <- function(results_list) {
  rows <- list()
  for (name in names(results_list)) {
    r <- results_list[[name]]
    if (is.null(r)) next
    
    n_sig_pairs <- 0
    sig_pairs_str <- ""
    ph <- r$posthoc_test$pairwise_results
    if (!is.null(ph) && nrow(ph) > 0) {
      sig_ph <- ph[ph$significant == TRUE, ]
      n_sig_pairs <- nrow(sig_ph)
      if (n_sig_pairs > 0) {
        ps <- paste0(sig_ph$group1[1:min(3,n_sig_pairs)],
                     " vs ",
                     sig_ph$group2[1:min(3,n_sig_pairs)])
        sig_pairs_str <- paste(ps, collapse = "; ")
        if (n_sig_pairs > 3) sig_pairs_str <- paste0(sig_pairs_str, " (+", n_sig_pairs-3, " more)")
      }
    }
    
    rows[[length(rows)+1]] <- data.frame(
      Variable    = name,
      Test        = r$main_test$test_type,
      Statistic   = sprintf("%.3f", r$main_test$statistic),
      P_value     = sprintf("%.4f", r$main_test$pvalue),
      Significant = ifelse(r$main_test$significant, "\u2714", ""),
      Effect_Size = if (!is.null(r$main_test$effect_size) && !is.na(r$main_test$effect_size))
                     sprintf("%.3f", r$main_test$effect_size) else "N/A",
      Sig_Pairs   = n_sig_pairs,
      Pairwise    = sig_pairs_str,
      stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0) return(data.frame())
  do.call(rbind, rows)
}

get_twoway_differences_summary <- function(twoway_results) {
  rows <- list()
  for (name in names(twoway_results)) {
    r <- twoway_results[[name]]
    if (is.null(r)) next
    tw <- r$twoway_result
    
    rows[[length(rows)+1]] <- data.frame(
      Variable     = name,
      `Factor A`   = tw$factor_a_name,
      `FA p-value` = sprintf("%.4f", tw$factor_a_pvalue),
      `FA sig`     = ifelse(!is.na(tw$factor_a_pvalue) && tw$factor_a_pvalue < tw$alpha, "\u2714", ""),
      `Factor B`   = tw$factor_b_name,
      `FB p-value` = sprintf("%.4f", tw$factor_b_pvalue),
      `FB sig`     = ifelse(!is.na(tw$factor_b_pvalue) && tw$factor_b_pvalue < tw$alpha, "\u2714", ""),
      `Int p-value` = sprintf("%.4f", tw$interaction_pvalue),
      `Int sig`     = ifelse(!is.na(tw$interaction_pvalue) && tw$interaction_pvalue < tw$alpha, "\u2714", ""),
      stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0) return(data.frame())
  do.call(rbind, rows)
}

# --------------------------------------------------------------------------
# Helper constructors
# --------------------------------------------------------------------------

.null_result <- function(var_name, groups, alpha) {
  list(
    variable_name = var_name,
    assumptions = list(overall_normality = TRUE, group_sizes = list(),
                       total_n = 0, homoscedasticity_passed = TRUE),
    main_test = list(test_type = "none", statistic = NA, pvalue = NA,
                     significant = FALSE, effect_size = NA,
                     effect_size_type = NA, effect_size_interpretation = NA,
                     groups_compared = groups, alpha = alpha, df = NA),
    posthoc_test = NULL
  )
}

.make_result_2grp <- function(test_type, stat, pval, es, es_type, groups,
                               alpha, df_val, norm_res, hom_res, group_sizes) {
  list(
    variable_name = "",
    assumptions = list(
      overall_normality = norm_res$overall_normality,
      group_sizes = group_sizes,
      total_n = sum(unlist(group_sizes)),
      homoscedasticity_passed = hom_res$passed
    ),
    main_test = list(
      test_type   = test_type,
      statistic   = as.numeric(stat),
      pvalue      = pval,
      significant = (!is.na(pval) && pval < alpha),
      effect_size = es,
      effect_size_type = es_type,
      effect_size_interpretation = interpret_effect_size(es,
          if (es_type == "cohens_d") "d" else "r"),
      groups_compared = groups,
      alpha = alpha,
      df = df_val
    ),
    posthoc_test = NULL
  )
}

.make_result_multigrp <- function(test_type, stat, pval, es, es_type, groups,
                                   alpha, posthoc_df, norm_res, hom_res, group_sizes) {
  posthoc <- if (!is.null(posthoc_df))
    list(test_type = "posthoc", statistic = NA, pvalue = NA,
         pairwise_results = posthoc_df, significant = FALSE)
  else NULL
  
  list(
    variable_name = "",
    assumptions = list(
      overall_normality = norm_res$overall_normality,
      group_sizes = group_sizes,
      total_n = sum(unlist(group_sizes)),
      homoscedasticity_passed = hom_res$passed
    ),
    main_test = list(
      test_type   = test_type,
      statistic   = as.numeric(stat),
      pvalue      = pval,
      significant = (!is.na(pval) && pval < alpha),
      effect_size = es,
      effect_size_type = es_type,
      effect_size_interpretation = interpret_effect_size(es, "eta2"),
      groups_compared = groups,
      alpha = alpha,
      df = NA
    ),
    posthoc_test = posthoc
  )
}
