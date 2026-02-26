# =============================================================================
# Visualization Module for Sphingolipid Analysis
# =============================================================================
# R / ggplot2 equivalent of modules/visualization.py
#
# All functions return ggplot2 / patchwork objects.
# Multi-panel figures use patchwork::wrap_plots().

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
})

has_patchwork <- requireNamespace("patchwork", quietly = TRUE)
has_ggsignif  <- requireNamespace("ggsignif",  quietly = TRUE)

if (has_patchwork) library(patchwork)
if (has_ggsignif)  library(ggsignif)

# --------------------------------------------------------------------------
# Palette helpers
# --------------------------------------------------------------------------

AVAILABLE_PALETTES <- c(
  "Set2"       = "Set2 (Default - Soft pastels)",
  "Set1"       = "Set1 (Bold primary)",
  "Paired"     = "Paired (Light/dark pairs)",
  "Dark2"      = "Dark2 (Darker pastels)",
  "colorblind" = "Colorblind-friendly",
  "tab10"      = "Tab10 (Matplotlib default)",
  "Pastel1"    = "Pastel1 (Very soft)",
  "Accent"     = "Accent (High contrast)"
)

COLORBLIND_PALETTE <- c("#E69F00","#56B4E9","#009E73","#F0E442",
                         "#0072B2","#D55E00","#CC79A7","#999999")

#' Get discrete color vector for groups
get_group_colors <- function(groups, palette_name = "Set2") {
  n <- length(groups)
  cols <- if (palette_name == "colorblind") {
    rep_len(COLORBLIND_PALETTE, n)
  } else if (palette_name == "tab10") {
    scales::hue_pal()(n)
  } else {
    tryCatch(
      RColorBrewer::brewer.pal(max(3, n), palette_name)[seq_len(n)],
      error = function(e) scales::hue_pal()(n)
    )
  }
  setNames(cols[seq_len(n)], groups)
}

#' Choose ggplot2 theme based on style name
get_theme <- function(style = "whitegrid") {
  switch(style,
    "whitegrid" = theme_bw() + theme(panel.grid.minor = element_blank()),
    "white"     = theme_classic(),
    "darkgrid"  = theme_gray(),
    "ticks"     = theme_classic() + theme(axis.ticks = element_line()),
    theme_bw()
  )
}

# --------------------------------------------------------------------------
# Single-panel group comparison
# --------------------------------------------------------------------------

#' Create one-panel group comparison plot (box / violin / bar)
plot_group_comparison <- function(data, value_col, group_col,
                                   title       = NULL,
                                   ylabel      = NULL,
                                   plot_type   = "box",
                                   show_points = TRUE,
                                   sig_pairs   = NULL,
                                   log_scale   = FALSE,
                                   palette     = "Set2",
                                   style       = "whitegrid") {
  
  df <- data[!is.na(data[[group_col]]) &
               as.character(data[[group_col]]) != "nan" &
               !is.na(data[[value_col]]), ]
  
  groups  <- unique(df[[group_col]])
  colors  <- get_group_colors(groups, palette)
  the_theme <- get_theme(style)
  
  y_lab <- ylabel %||% value_col
  
  # Optional log10 transform
  if (log_scale) {
    min_pos <- min(df[[value_col]][df[[value_col]] > 0], na.rm = TRUE)
    floor_v <- if (!is.na(min_pos)) min_pos / 10 else 0.001
    df[[value_col]] <- log10(pmax(df[[value_col]], floor_v, na.rm = FALSE))
    y_lab <- paste0("log\u2081\u2080(", y_lab, ")")
  }
  
  p <- ggplot(df, aes(x = .data[[group_col]], y = .data[[value_col]],
                       fill = .data[[group_col]], color = .data[[group_col]])) +
    scale_fill_manual(values  = colors) +
    scale_color_manual(values = colors) +
    labs(x = NULL, y = y_lab, title = title %||% value_col) +
    the_theme +
    theme(legend.position = "none",
          axis.text.x     = element_text(angle = 45, hjust = 1))
  
  p <- switch(plot_type,
    "violin" = p + geom_violin(alpha = 0.4, draw_quantiles = c(0.5)),
    "box"    = p + geom_boxplot(alpha = 0.7, outlier.shape = NA),
    "bar"    = {
      p + stat_summary(fun = mean, geom = "bar", width = 0.6, alpha = 0.8) +
          stat_summary(fun.data = mean_se, geom = "errorbar",
                       width = 0.3, color = "black")
    },
    p + geom_boxplot(alpha = 0.7, outlier.shape = NA)
  )
  
  if (show_points) {
    p <- p + geom_jitter(width = 0.15, alpha = 0.6, size = 2,
                          color = "black", shape = 16)
  }
  
  # Significance annotations
  if (!is.null(sig_pairs) && length(sig_pairs) > 0 && has_ggsignif) {
    comparisons <- lapply(sig_pairs, function(x) x[1:2])
    annotations <- sapply(sig_pairs, function(x) x[3])
    p <- p + ggsignif::geom_signif(
      comparisons  = comparisons,
      annotations  = annotations,
      map_signif_level = FALSE,
      y_position   = NULL,
      step_increase = 0.12,
      tip_length   = 0.03,
      color        = "black",
      textsize     = 4
    )
  }
  
  p
}

# --------------------------------------------------------------------------
# Multi-panel group comparison with stats
# --------------------------------------------------------------------------

#' Create multi-panel comparison grid with significance annotations
#'
#' @param data          data.frame
#' @param value_cols    character vector of columns to plot
#' @param group_col     grouping column name
#' @param stats_results named list of analysis results (from analyze_variable)
#' @param ncols         number of grid columns
#' @param plot_type     "box", "violin", or "bar"
#' @param log_scale     log10 transform?
#' @param show_points   overlay individual data points?
#' @param ylabel        y-axis label
#' @param palette       colour palette name
#' @param style         ggplot2 theme name
#' @return patchwork object
plot_multi_panel <- function(data, value_cols, group_col,
                              stats_results = list(),
                              ncols       = 3,
                              plot_type   = "box",
                              log_scale   = FALSE,
                              show_points = TRUE,
                              ylabel      = "Concentration",
                              palette     = "Set2",
                              style       = "whitegrid") {
  
  plots <- lapply(value_cols, function(col) {
    
    # Get significant pairs from stats result
    sig_pairs <- NULL
    if (!is.null(stats_results[[col]])) {
      sig_pairs <- .extract_sig_pairs(stats_results[[col]], max_pairs = 3)
    }
    
    # Title includes p-value
    title_text <- if (!is.null(stats_results[[col]])) {
      p <- stats_results[[col]]$main_test$pvalue
      sig <- if (!is.na(p) && p < 0.05) "*" else ""
      if (!is.na(p)) sprintf("%s (p=%.3f)%s", col, p, sig) else col
    } else col
    
    tryCatch(
      plot_group_comparison(
        data       = data,
        value_col  = col,
        group_col  = group_col,
        title      = title_text,
        ylabel     = ylabel,
        plot_type  = plot_type,
        show_points = show_points,
        sig_pairs  = sig_pairs,
        log_scale  = log_scale,
        palette    = palette,
        style      = style
      ),
      error = function(e) {
        ggplot() + annotate("text", x=0.5, y=0.5, label=paste("Error:", col)) +
          theme_void()
      }
    )
  })
  
  if (has_patchwork && length(plots) > 0) {
    patchwork::wrap_plots(plots, ncol = ncols) &
      theme(plot.margin = margin(5,5,5,5,"pt"))
  } else if (length(plots) > 0) {
    plots[[1]]
  } else {
    ggplot() + theme_void()
  }
}

# --------------------------------------------------------------------------
# Two-way ANOVA multi-panel
# --------------------------------------------------------------------------

#' Multi-panel for two-way factorial design (grouped bar / box)
plot_twoway_multi_panel <- function(data, value_cols,
                                     factor_a_col, factor_b_col,
                                     twoway_results = list(),
                                     ncols          = 3,
                                     factor_a_name  = NULL,
                                     factor_b_name  = NULL,
                                     ylabel         = "Concentration",
                                     show_points    = TRUE,
                                     palette        = "Set2",
                                     style          = "whitegrid") {
  
  fa_name <- factor_a_name %||% sub("^factor_", "", factor_a_col, ignore.case = TRUE)
  fb_name <- factor_b_name %||% sub("^factor_", "", factor_b_col, ignore.case = TRUE)
  
  groups_fb <- unique(data[[factor_b_col]])
  colors    <- get_group_colors(groups_fb, palette)
  the_theme <- get_theme(style)
  
  plots <- lapply(value_cols, function(col) {
    tw <- twoway_results[[col]]
    
    title_text <- if (!is.null(tw)) {
      tw_res <- tw$twoway_result
      parts <- character(0)
      if (!is.na(tw_res$factor_a_pvalue) && tw_res$factor_a_pvalue < tw_res$alpha)
        parts <- c(parts, sprintf("%s*", fa_name))
      if (!is.na(tw_res$factor_b_pvalue) && tw_res$factor_b_pvalue < tw_res$alpha)
        parts <- c(parts, sprintf("%s*", fb_name))
      if (!is.na(tw_res$interaction_pvalue) && tw_res$interaction_pvalue < tw_res$alpha)
        parts <- c(parts, "Int*")
      if (length(parts) > 0)
        sprintf("%s (%s)", col, paste(parts, collapse=", "))
      else
        col
    } else col
    
    df <- data[!is.na(data[[factor_a_col]]) & !is.na(data[[factor_b_col]]) &
                 !is.na(data[[col]]), ]
    
    tryCatch({
      p <- ggplot(df, aes(x = .data[[factor_a_col]], y = .data[[col]],
                           fill = .data[[factor_b_col]])) +
        stat_summary(fun = mean, geom = "bar",
                     position = position_dodge(0.8), width = 0.7, alpha = 0.8) +
        stat_summary(fun.data = mean_se, geom = "errorbar",
                     position = position_dodge(0.8), width = 0.3) +
        scale_fill_manual(values = colors, name = fb_name) +
        labs(x = fa_name, y = ylabel, title = title_text) +
        the_theme +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              legend.position = "bottom")
      
      if (show_points) {
        p <- p + geom_jitter(aes(color = .data[[factor_b_col]]),
                              position = position_jitterdodge(dodge.width = 0.8,
                                                               jitter.width = 0.1),
                              alpha = 0.5, size = 1.5) +
          scale_color_manual(values = colors, guide = "none")
      }
      p
    }, error = function(e) {
      ggplot() + annotate("text", x=0.5, y=0.5, label=paste("Error:", col)) +
        theme_void()
    })
  })
  
  if (has_patchwork && length(plots) > 0) {
    patchwork::wrap_plots(plots, ncol = ncols,
                          guides = "collect") &
      theme(legend.position = "bottom",
            plot.margin     = margin(5,5,5,5,"pt"))
  } else if (length(plots) > 0) {
    plots[[1]]
  } else {
    ggplot() + theme_void()
  }
}

#' Interaction line plots (means ± SE) for two-way design
plot_twoway_interaction_multi_panel <- function(data, value_cols,
                                                  factor_a_col, factor_b_col,
                                                  twoway_results = list(),
                                                  ncols          = 3,
                                                  factor_a_name  = NULL,
                                                  factor_b_name  = NULL,
                                                  ylabel         = "Concentration",
                                                  palette        = "Set2",
                                                  style          = "whitegrid") {
  fa_name <- factor_a_name %||% sub("^factor_", "", factor_a_col, ignore.case = TRUE)
  fb_name <- factor_b_name %||% sub("^factor_", "", factor_b_col, ignore.case = TRUE)

  # Pre-filter: remove rows with NA/empty in either factor
  keep <- !is.na(data[[factor_a_col]]) & !is.na(data[[factor_b_col]]) &
            trimws(as.character(data[[factor_a_col]])) != "" &
            trimws(as.character(data[[factor_b_col]])) != ""
  data <- data[keep, , drop = FALSE]

  groups_fb <- unique(data[[factor_b_col]])
  colors    <- get_group_colors(groups_fb, palette)
  the_theme <- get_theme(style)

  plots <- lapply(value_cols, function(col) {
    df <- data[!is.na(data[[col]]), , drop = FALSE]

    tryCatch({
      # Compute summary stats using aggregate (avoids dplyr .data issues)
      vals   <- df[[col]]
      grp_a  <- df[[factor_a_col]]
      grp_b  <- df[[factor_b_col]]
      summ   <- aggregate(vals, by = list(fa = grp_a, fb = grp_b), FUN = function(x) {
        c(Mean = mean(x, na.rm = TRUE), SE = sd(x, na.rm = TRUE) / sqrt(length(x)))
      })
      summ <- data.frame(
        fa   = summ$fa,
        fb   = summ$fb,
        Mean = summ$x[, "Mean"],
        SE   = summ$x[, "SE"]
      )

      ggplot(summ, aes(x = fa, y = Mean, color = fb, group = fb)) +
        geom_line(linewidth = 1) +
        geom_point(size = 3) +
        geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE),
                      width = 0.15) +
        scale_color_manual(values = colors, name = fb_name) +
        labs(x = fa_name, y = ylabel, title = col) +
        the_theme +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              legend.position = "bottom")
    }, error = function(e) {
      ggplot() + annotate("text", x=0.5, y=0.5,
                          label=paste("Error:", col, "\n", conditionMessage(e))) +
        theme_void()
    })
  })

  if (has_patchwork && length(plots) > 0) {
    patchwork::wrap_plots(plots, ncol = ncols, guides = "collect") &
      theme(legend.position = "bottom")
  } else if (length(plots) > 0) plots[[1]] else ggplot() + theme_void()
}

# --------------------------------------------------------------------------
# Composition charts
# --------------------------------------------------------------------------

#' Pie charts of sphingolipid pool composition (one per group)
plot_composition_pie_charts <- function(data, group_col, pct_cols,
                                         title      = "Sphingolipid Pool Composition",
                                         top_n      = 10,
                                         other_threshold = 2.0,
                                         palette    = "Set2") {
  
  groups <- unique(na.omit(data[[group_col]]))
  n_groups <- length(groups)
  if (n_groups == 0) return(ggplot() + theme_void())
  
  # Compute mean % per group
  mean_data <- data %>%
    filter(!is.na(.data[[group_col]])) %>%
    group_by(.data[[group_col]]) %>%
    summarise(across(all_of(pct_cols), ~ mean(.x, na.rm=TRUE)), .groups="drop")
  
  # For each group, keep top_n and lump rest as "Other"
  plots <- lapply(groups, function(grp) {
    row <- mean_data[mean_data[[group_col]] == grp, pct_cols, drop=FALSE]
    vals <- as.numeric(row[1, ])
    names(vals) <- sub("_pct$", "", pct_cols)
    vals <- sort(vals, decreasing = TRUE)
    
    # Lump small values
    big   <- vals[vals >= other_threshold]
    other <- sum(vals[vals < other_threshold], na.rm = TRUE)
    if (other > 0) big <- c(big, Other = other)
    big <- head(big, top_n + 1)
    
    df_pie <- data.frame(label = names(big), pct = as.numeric(big),
                          stringsAsFactors = FALSE)
    df_pie$label <- factor(df_pie$label, levels = df_pie$label)
    
    n_slices <- nrow(df_pie)
    pie_cols <- if (n_slices <= 8) {
      tryCatch(RColorBrewer::brewer.pal(max(3,n_slices), palette)[1:n_slices],
               error = function(e) scales::hue_pal()(n_slices))
    } else scales::hue_pal()(n_slices)
    
    ggplot(df_pie, aes(x="", y=pct, fill=label)) +
      geom_bar(stat="identity", width=1) +
      coord_polar("y", start=0) +
      scale_fill_manual(values = pie_cols) +
      labs(title = grp, fill = NULL) +
      theme_void() +
      theme(legend.text = element_text(size=7),
            plot.title  = element_text(hjust=0.5, size=10, face="bold"))
  })
  
  if (has_patchwork) {
    ncols_pie <- min(n_groups, 3)
    patchwork::wrap_plots(plots, ncol = ncols_pie) +
      patchwork::plot_annotation(title = title)
  } else plots[[1]]
}

#' Horizontal grouped bar chart of mean % compositions
plot_composition_horizontal_bars <- function(data, group_col, pct_cols,
                                              title     = "Sphingolipid Pool Composition",
                                              top_n     = 15,
                                              show_values = TRUE,
                                              palette   = "Set2",
                                              style     = "whitegrid") {
  
  groups <- unique(na.omit(data[[group_col]]))
  colors <- get_group_colors(groups, palette)
  the_theme <- get_theme(style)
  
  pct_cols_top <- head(pct_cols, top_n)
  sl_names <- sub("_pct$", "", pct_cols_top)
  
  mean_data <- data %>%
    filter(!is.na(.data[[group_col]])) %>%
    group_by(.data[[group_col]]) %>%
    summarise(across(all_of(pct_cols_top), ~ mean(.x, na.rm=TRUE)), .groups="drop") %>%
    pivot_longer(cols = all_of(pct_cols_top),
                 names_to  = "Species",
                 values_to = "MeanPct") %>%
    mutate(Species = sub("_pct$", "", Species))
  
  p <- ggplot(mean_data,
              aes(x = MeanPct, y = reorder(Species, MeanPct),
                  fill = .data[[group_col]])) +
    geom_bar(stat="identity", position=position_dodge(0.8), width=0.7) +
    scale_fill_manual(values = colors, name = NULL) +
    labs(x = "Mean % of Total SL", y = NULL, title = title) +
    the_theme +
    theme(legend.position = "bottom",
          panel.grid.major.y = element_blank())
  
  if (show_values) {
    p <- p + geom_text(aes(label = sprintf("%.1f%%", MeanPct)),
                        position = position_dodge(0.8),
                        hjust = -0.1, size = 2.5)
  }
  p
}

#' Stacked horizontal bar chart (100% stacked, one bar per group)
plot_composition_stacked_horizontal <- function(data, group_col, pct_cols,
                                                  title  = "Sphingolipid Pool Composition",
                                                  top_n  = 12,
                                                  style  = "whitegrid") {
  
  the_theme <- get_theme(style)
  pct_cols_top <- head(pct_cols, top_n)
  
  mean_data <- data %>%
    filter(!is.na(.data[[group_col]])) %>%
    group_by(.data[[group_col]]) %>%
    summarise(across(all_of(pct_cols_top), ~ mean(.x, na.rm=TRUE)), .groups="drop") %>%
    pivot_longer(cols = all_of(pct_cols_top),
                 names_to  = "Species",
                 values_to = "MeanPct") %>%
    mutate(Species = sub("_pct$", "", Species))
  
  n_species <- length(unique(mean_data$Species))
  sp_cols <- tryCatch(
    colorRampPalette(RColorBrewer::brewer.pal(min(12, n_species), "Paired"))(n_species),
    error = function(e) scales::hue_pal()(n_species)
  )
  names(sp_cols) <- unique(mean_data$Species)
  
  ggplot(mean_data, aes(x     = .data[[group_col]],
                         y     = MeanPct,
                         fill  = Species)) +
    geom_bar(stat="identity", position="stack", width=0.6) +
    scale_fill_manual(values = sp_cols) +
    coord_flip() +
    labs(x = NULL, y = "% of Total Sphingolipid Pool",
         fill = NULL, title = title) +
    the_theme +
    theme(legend.position  = "right",
          legend.text      = element_text(size = 8))
}

# --------------------------------------------------------------------------
# Summary figure (for export)
# --------------------------------------------------------------------------

#' Summary figure of key totals with significance
create_summary_figure <- function(data, group_col, totals_df,
                                   key_cols   = c("total_all","total_ceramides",
                                                  "total_sphingomyelins"),
                                   stats_list = list(),
                                   plot_type  = "bar",
                                   palette    = "Set2",
                                   style      = "whitegrid") {
  
  avail <- intersect(key_cols, colnames(totals_df))
  if (length(avail) == 0) return(ggplot() + theme_void())
  
  combined <- cbind(data[, group_col, drop=FALSE], totals_df[, avail, drop=FALSE])
  
  plot_multi_panel(
    data         = combined,
    value_cols   = avail,
    group_col    = group_col,
    stats_results = stats_list[avail],
    ncols        = min(3, length(avail)),
    plot_type    = plot_type,
    ylabel       = "Total (ng/mL)",
    palette      = palette,
    style        = style
  )
}

# --------------------------------------------------------------------------
# Internal helpers
# --------------------------------------------------------------------------

#' Extract top significant pairs from a one-way analysis result
.extract_sig_pairs <- function(result, max_pairs = 3) {
  if (is.null(result$posthoc_test)) return(NULL)
  ph <- result$posthoc_test$pairwise_results
  if (is.null(ph) || nrow(ph) == 0) return(NULL)
  
  sig <- ph[ph$significant == TRUE, ]
  if (nrow(sig) == 0) return(NULL)
  
  # Sort by p-value
  p_col <- if ("pvalue_adj" %in% colnames(sig)) "pvalue_adj" else "pvalue"
  if (p_col %in% colnames(sig)) sig <- sig[order(sig[[p_col]]), ]
  sig <- head(sig, max_pairs)
  
  apply(sig, 1, function(r) {
    p <- as.numeric(r[p_col])
    annot <- if (!is.na(p) && p < 0.001) "***"
             else if (!is.na(p) && p < 0.01) "**"
             else if (!is.na(p) && p < 0.05) "*"
             else "ns"
    c(r["group1"], r["group2"], annot)
  }, simplify = FALSE)
}

# Null-coalescing operator (R 4.4+ has |> but not %||%)
`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0 && !is.na(a[1])) a else b
