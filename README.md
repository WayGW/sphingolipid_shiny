# Sphingolipid Analysis Pipeline — R Shiny App

> R/Shiny port of the original Python/Streamlit sphingolipid analysis pipeline.

---

## Quick Start

```r
# 1. Install packages (run once)
source("install_packages.R")

# 2. Launch the app
shiny::runApp(".")
```

---

## File Structure

```
sphingolipid_shiny/
├── app.R                    # Main Shiny app (UI + Server)
├── install_packages.R       # Package installer (run once)
├── README.md
└── R/
    ├── sphingolipid_species.R   # Species panel, analysis groups, clinical ratios
    ├── data_processing.R        # File loading, structure detection, LOD handling
    ├── statistical_tests.R      # Normality, ANOVA, Kruskal-Wallis, post-hoc, two-way
    ├── visualization.R          # ggplot2 multi-panel plots, composition charts
    └── report_generation.R      # Excel export (openxlsx), ZIP packaging
```

---

## Features (mirrors the Python/Streamlit version)

| Feature | Python (Streamlit) | R (Shiny) |
|---|---|---|
| File formats | xlsx, xls, ods | xlsx, xls, ods* |
| Auto sheet detection | ✓ | ✓ |
| Per-analyte LOD from standards | ✓ | ✓ |
| LOD replacement strategies | lod, half_lod, zero, half_min, drop | ✓ |
| One-way stats (auto-select) | t-test / Welch / Mann-Whitney / ANOVA / KW | ✓ |
| Post-hoc tests | Tukey / Games-Howell / Dunn | ✓ |
| Two-way ANOVA | ✓ (Factor_ prefix or metadata sheet) | ✓ |
| Non-parametric two-way | ART ANOVA | ART ANOVA (optional) |
| Concentrations tab | ✓ | ✓ |
| Totals tab | ✓ | ✓ |
| Percentages tab (pie, bars, stacked) | ✓ | ✓ |
| Ratios tab | ✓ | ✓ |
| Statistics summary | ✓ | ✓ |
| Excel export (LOD-highlighted) | ✓ (openpyxl) | ✓ (openxlsx) |
| Statistical report Excel | ✓ | ✓ |
| ZIP package export | ✓ | ✓ (zip pkg) |

\* `.ods` requires `readODS` package

---

## Package Dependencies

### Required
- `shiny`, `DT`, `readxl`, `dplyr`, `tidyr`, `ggplot2`, `stringr`

### Strongly Recommended
- `bslib` — modern Bootstrap 5 UI (graceful fallback without it)
- `patchwork` — multi-panel plots
- `openxlsx` — Excel export with cell highlighting
- `RColorBrewer` — colour palettes
- `car` — Levene's test
- `rstatix` — Games-Howell, Dunn's test
- `scales` — ggplot2 helpers

### Optional
- `readODS` — for `.ods` files
- `zip` — for ZIP export
- `ggsignif` — significance brackets on plots
- `ARTool` — non-parametric two-way ANOVA
- `nortest` — additional normality tests

---

## Input Data Format

### Sample / Processed data sheet
| Type | Sample_ID | C16 Cer | C24-0 Cer | C16-SM | ... |
|---|---|---|---|---|---|
| Aged | S001 | 125.4 | 312.5 | 1520.3 | ... |
| Aged | S002 | 142.8 | 287.9 | 1380.7 | ... |
| Young | S003 | 98.6 | ----- | 1245.2 | ... |

- Below-LOD values: `-----`, `LOD`, `BLQ`, `ND`, `<LOD`, `<LOQ`, blank
- Auto-detected group column (first repeating-value column)

### Two-way design: use `Factor_` prefix
| Factor_Age | Factor_Sex | Sample_ID | C16 Cer | ... |
|---|---|---|---|---|
| Aged | Male | S001 | 125.4 | ... |
| Aged | Female | S002 | 142.8 | ... |
| Young | Female | S003 | 98.6 | ... |

### LC-MS data sheet (for automatic LOD extraction)
| Data Filename | C16 Cer | C24-0 Cer | C16-SM | ... |
|---|---|---|---|---|
| Std 1 ngmL | 1.3 | 1.1 | ---- | ... |
| Std 3 ngmL | 3.0 | 2.9 | 3.1 | ... |
| Std 10 ngmL | 9.9 | 10.1 | 10.0 | ... |

The minimum positive standard value is used as the LOD for each analyte.

---

## Statistical Logic

The app automatically selects the appropriate test:

| # Groups | Normal + Equal Var | Normal + Unequal Var | Non-Normal |
|---|---|---|---|
| 2 | Student's t-test | Welch's t-test | Mann-Whitney U |
| 3+ | One-way ANOVA | Welch's ANOVA | Kruskal-Wallis |

Post-hoc:
- ANOVA + equal variance → **Tukey HSD**
- ANOVA + unequal variance → **Games-Howell**
- Kruskal-Wallis → **Dunn's test** (BH correction)

Two-way:
- Normal data → **Two-way ANOVA** (`aov(y ~ A * B)`)
- Non-normal → **ART ANOVA** (requires `ARTool` package)

---

## Differences from Python Version

| Aspect | Python | R |
|---|---|---|
| Plotting | matplotlib + seaborn | ggplot2 + patchwork |
| Stats engine | scipy | base R + rstatix + car |
| Excel | openpyxl | openxlsx |
| UI framework | Streamlit | Shiny + bslib |
| Session state | `st.session_state` | Shiny `reactive()` |
| Figure format | matplotlib Figure | ggplot2 grob / patchwork |
