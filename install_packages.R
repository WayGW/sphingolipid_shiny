# =============================================================================
# install_packages.R
# =============================================================================
# Run this ONCE to install all required and optional R packages.
# Then launch the app with:   shiny::runApp(".")
# =============================================================================

# ---- Required ---------------------------------------------------------------
required_packages <- c(
  "shiny",        # Core Shiny framework
  "DT",           # Interactive data tables
  "readxl",       # Read Excel files (.xlsx, .xls)
  "dplyr",        # Data manipulation
  "tidyr",        # Data reshaping (pivot_longer/wider)
  "ggplot2",      # Plotting
  "stringr",      # String manipulation
  "tools"         # File extension utilities (base R, usually installed)
)

# ---- Strongly Recommended ---------------------------------------------------
recommended_packages <- c(
  "bslib",        # Modern Bootstrap UI themes
  "patchwork",    # Combine multiple ggplot2 figures
  "openxlsx",     # Create/edit Excel workbooks with formatting
  "RColorBrewer", # Colour palettes (Set2, Paired, etc.)
  "car",          # Levene's test for homoscedasticity
  "rstatix",      # Convenience wrappers: Tukey HSD, Games-Howell, Dunn's test
  "scales"        # Scale functions for ggplot2
)

# ---- Optional ---------------------------------------------------------------
optional_packages <- c(
  "readODS",      # Read .ods files (LibreOffice Calc format)
  "zip",          # Create ZIP archives for the "Complete Package" export
  "ggsignif",     # Significance brackets on ggplot2 plots
  "ARTool",       # Aligned Rank Transform ANOVA (non-parametric two-way)
  "nortest"       # Additional normality tests (Anderson-Darling)
)

# ---- Installation -----------------------------------------------------------
install_if_missing <- function(pkgs) {
  missing <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
  if (length(missing) > 0) {
    message("Installing: ", paste(missing, collapse = ", "))
    install.packages(missing, dependencies = TRUE)
  } else {
    message("All packages already installed: ", paste(pkgs, collapse = ", "))
  }
}

cat("=== Installing required packages ===\n")
install_if_missing(required_packages)

cat("\n=== Installing recommended packages ===\n")
install_if_missing(recommended_packages)

cat("\n=== Installing optional packages ===\n")
install_if_missing(optional_packages)

cat("\n=== Done! Run the app with: ===\n")
cat("shiny::runApp('.')\n")
cat("\n=== Or from the R console in the project root: ===\n")
cat("source('install_packages.R')  # only needed once\n")
cat("shiny::runApp('.')            # launches the app\n")
