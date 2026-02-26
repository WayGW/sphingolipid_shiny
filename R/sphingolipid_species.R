# =============================================================================
# Sphingolipid Species Configuration
# =============================================================================
# R equivalent of config/sphingolipid_species.py
# Defines all sphingolipid species, classification groups, and clinical ratios.

# --------------------------------------------------------------------------
# SPHINGOLIPID PANEL  (names must match LC-MS column headers exactly)
# --------------------------------------------------------------------------
SPHINGOLIPID_PANEL <- data.frame(
  abbreviation = c(
    # Sphingoid bases
    "S-d18-1", "S-d18-0", "3KDHS",
    # Sphingoid base phosphates
    "S1P-d18-1", "S1P-d18-0",
    # Ceramides (d18:1)
    "C12 Cer", "C14 Cer", "C16 Cer", "C18-1 Cer", "C18 Cer", "C18-0 Cer",
    "C20 Cer", "C22 Cer", "C24-1 Cer", "C24 Cer", "C24-0 Cer", "C26-1 Cer", "C26 Cer",
    # Dihydroceramides (d18:0) — canonical (space-separated) and variant (hyphen/compact)
    "C14 DHC", "C16 DHC", "C16-DHC", "C18-1 DHC", "C18-1DHC", "C18 DHC", "C18DHC",
    "C20 DHC", "C22 DHC", "C24-1 DHC", "C24-1DHC", "C24 DHC", "C24DHC",
    "C24-0 DHC", "C26-1 DHC", "C26 DHC",
    # Ceramide-1-phosphates — canonical (C1P) and variant (CP)
    "C16 C1P", "C16-CP", "C18 C1P", "C18-CP", "C24-1 C1P", "C24 C1P", "C24-CP",
    # Sphingomyelins
    "C14-SM", "C16-SM", "C17-SM", "C18-1-SM", "C18-SM",
    "C20-SM", "C22-SM", "C24-1-SM", "C24-SM", "C24-0 SM",
    "C26-1-SM", "C261-SM", "C26-SM",
    # Hexosylceramides — canonical (HexCer) and variant (GLU-C)
    "GLU-C", "C16 HexCer", "C18 HexCer", "C24-1 HexCer", "C24 HexCer"
  ),
  full_name = c(
    "Sphingosine", "Dihydrosphingosine (Sphinganine)", "3-Keto-dihydrosphingosine",
    "Sphingosine-1-Phosphate (d18:1)", "Sphinganine-1-Phosphate (d18:0)",
    "N-lauroyl-D-erythro-sphingosine (C12 Cer)",
    "N-myristoyl-D-erythro-sphingosine (C14 Cer)",
    "N-palmitoyl-D-erythro-sphingosine (C16 Cer)",
    "N-oleoyl-D-erythro-sphingosine (C18:1 Cer)",
    "N-stearoyl-D-erythro-sphingosine (C18 Cer)",
    "N-stearoyl-D-erythro-sphingosine (C18:0 Cer)",
    "N-eicosanoyl-D-erythro-sphingosine (C20 Cer)",
    "N-behenoyl-D-erythro-sphingosine (C22 Cer)",
    "N-nervonoyl-D-erythro-sphingosine (C24:1 Cer)",
    "N-lignoceroyl-D-erythro-sphingosine (C24 Cer)",
    "N-lignoceroyl-D-erythro-sphingosine (C24:0 Cer)",
    "N-hexacosenoyl-D-erythro-sphingosine (C26:1 Cer)",
    "N-hexacosanoyl-D-erythro-sphingosine (C26 Cer)",
    "C14 Dihydroceramide", "C16 Dihydroceramide", "C16 Dihydroceramide (alt)",
    "C18:1 Dihydroceramide", "C18:1 Dihydroceramide (alt)",
    "C18 Dihydroceramide", "C18 Dihydroceramide (alt)",
    "C20 Dihydroceramide", "C22 Dihydroceramide",
    "C24:1 Dihydroceramide", "C24:1 Dihydroceramide (alt)",
    "C24 Dihydroceramide", "C24 Dihydroceramide (alt)",
    "C24:0 Dihydroceramide", "C26:1 Dihydroceramide", "C26 Dihydroceramide",
    "C16 Ceramide-1-phosphate", "C16 Ceramide-1-phosphate (alt)",
    "C18 Ceramide-1-phosphate", "C18:1 Ceramide-1-phosphate (alt)",
    "C24:1 Ceramide-1-phosphate", "C24 Ceramide-1-phosphate", "C24 Ceramide-1-phosphate (alt)",
    "C14 Sphingomyelin", "C16 Sphingomyelin", "C17 Sphingomyelin",
    "C18:1 Sphingomyelin", "C18 Sphingomyelin",
    "C20 Sphingomyelin", "C22 Sphingomyelin", "C24:1 Sphingomyelin", "C24 Sphingomyelin",
    "C24:0 Sphingomyelin",
    "C26:1 Sphingomyelin", "C26:1 Sphingomyelin (alt)", "C26 Sphingomyelin",
    "Glucosylceramide", "C16 Hexosylceramide", "C18 Hexosylceramide",
    "C24:1 Hexosylceramide", "C24 Hexosylceramide"
  ),
  sphingo_class = c(
    "sphingoid_base", "sphingoid_base", "sphingoid_base",
    "sphingoid_base_phosphate", "sphingoid_base_phosphate",
    rep("ceramide", 13),
    rep("dihydroceramide", 16),
    rep("ceramide_1_phosphate", 7),
    rep("sphingomyelin", 13),
    rep("hexosylceramide", 5)
  ),
  chain_length = c(
    "NA", "NA", "NA",
    "NA", "NA",
    # Ceramides: C12,C14,C16,C18-1,C18,C18-0,C20,C22,C24-1,C24,C24-0,C26-1,C26
    "short", "short", "medium", "medium", "medium", "medium",
    "long", "long", "very_long", "very_long", "very_long", "very_long", "very_long",
    # DHC: C14,C16,C16-,C18-1,C18-1,C18,C18,C20,C22,C24-1,C24-1,C24,C24,C24-0,C26-1,C26
    "short", "medium", "medium", "medium", "medium", "medium", "medium",
    "long", "long", "very_long", "very_long", "very_long", "very_long",
    "very_long", "very_long", "very_long",
    # C1P: C16,C16-,C18,C18-,C24-1,C24,C24-
    "medium", "medium", "medium", "medium", "very_long", "very_long", "very_long",
    # SM: C14,C16,C17,C18-1,C18,C20,C22,C24-1,C24,C24-0,C26-1,C261,C26
    "short", "medium", "medium", "medium", "medium",
    "long", "long", "very_long", "very_long", "very_long",
    "very_long", "very_long", "very_long",
    # HexCer: GLU-C,C16,C18,C24-1,C24
    "medium", "medium", "medium", "very_long", "very_long"
  ),
  saturation = c(
    "NA", "NA", "NA",
    "NA", "NA",
    # Ceramides
    "saturated", "saturated", "saturated", "monounsaturated", "saturated", "saturated",
    "saturated", "saturated", "monounsaturated", "saturated", "saturated", "monounsaturated", "saturated",
    # DHC
    "saturated", "saturated", "saturated", "monounsaturated", "monounsaturated", "saturated", "saturated",
    "saturated", "saturated", "monounsaturated", "monounsaturated", "saturated", "saturated",
    "saturated", "monounsaturated", "saturated",
    # C1P
    "saturated", "saturated", "saturated", "monounsaturated", "monounsaturated", "saturated", "saturated",
    # SM
    "saturated", "saturated", "saturated", "monounsaturated", "saturated",
    "saturated", "saturated", "monounsaturated", "saturated", "saturated",
    "monounsaturated", "monounsaturated", "saturated",
    # HexCer
    "NA", "saturated", "saturated", "monounsaturated", "saturated"
  ),
  carbon_number = c(
    NA, NA, NA,
    NA, NA,
    # Ceramides
    12, 14, 16, 18, 18, 18, 20, 22, 24, 24, 24, 26, 26,
    # DHC
    14, 16, 16, 18, 18, 18, 18, 20, 22, 24, 24, 24, 24, 24, 26, 26,
    # C1P
    16, 16, 18, 18, 24, 24, 24,
    # SM
    14, 16, 17, 18, 18, 20, 22, 24, 24, 24, 26, 26, 26,
    # HexCer
    16, 16, 18, 24, 24
  ),
  stringsAsFactors = FALSE
)

# Build lookup: abbreviation -> species info
SPHINGO_LOOKUP <- setNames(
  split(SPHINGOLIPID_PANEL, seq_len(nrow(SPHINGOLIPID_PANEL))),
  SPHINGOLIPID_PANEL$abbreviation
)

# --------------------------------------------------------------------------
# ANALYSIS GROUPS  (maps group name -> vector of species abbreviations)
# --------------------------------------------------------------------------
ANALYSIS_GROUPS <- list(
  ceramides      = c("C12 Cer","C14 Cer","C16 Cer","C18-1 Cer","C18 Cer","C18-0 Cer",
                     "C20 Cer","C22 Cer","C24-1 Cer","C24 Cer","C24-0 Cer",
                     "C26-1 Cer","C26 Cer"),
  dihydroceramides = c("C14 DHC","C16 DHC","C16-DHC",
                       "C18-1 DHC","C18-1DHC","C18 DHC","C18DHC",
                       "C20 DHC","C22 DHC",
                       "C24-1 DHC","C24-1DHC","C24 DHC","C24DHC","C24-0 DHC",
                       "C26-1 DHC","C26 DHC"),
  sphingomyelins = c("C14-SM","C16-SM","C17-SM","C18-1-SM","C18-SM",
                     "C20-SM","C22-SM","C24-1-SM","C24-SM","C24-0 SM",
                     "C26-1-SM","C261-SM","C26-SM"),
  sphingoid_bases = c("S-d18-1","S-d18-0","3KDHS"),
  sphingoid_base_phosphates = c("S1P-d18-1","S1P-d18-0"),
  hexosylceramides = c("GLU-C","C16 HexCer","C18 HexCer","C24-1 HexCer","C24 HexCer"),
  ceramide_1_phosphates = c("C16 C1P","C16-CP","C18 C1P","C18-CP",
                            "C24-1 C1P","C24 C1P","C24-CP"),

  # Chain length groups (across ceramide + SM + DHC)
  very_long_chain = c("C24-1 Cer","C24 Cer","C24-0 Cer","C26-1 Cer","C26 Cer",
                      "C24-1 DHC","C24-1DHC","C24 DHC","C24DHC","C24-0 DHC",
                      "C26-1 DHC","C26 DHC",
                      "C24-1-SM","C24-SM","C24-0 SM","C26-1-SM","C261-SM","C26-SM",
                      "C24-1 C1P","C24 C1P","C24-CP",
                      "C24-1 HexCer","C24 HexCer"),
  long_chain      = c("C20 Cer","C22 Cer","C20 DHC","C22 DHC","C20-SM","C22-SM"),
  medium_chain    = c("C16 Cer","C18-1 Cer","C18 Cer","C18-0 Cer",
                      "C16 DHC","C16-DHC","C18-1 DHC","C18-1DHC","C18 DHC","C18DHC",
                      "C16-SM","C17-SM","C18-1-SM","C18-SM",
                      "C16 C1P","C16-CP","C18 C1P","C18-CP",
                      "GLU-C","C16 HexCer","C18 HexCer"),
  short_chain     = c("C12 Cer","C14 Cer","C14 DHC","C14-SM"),

  # Saturation groups
  saturated       = c("C12 Cer","C14 Cer","C16 Cer","C18 Cer","C18-0 Cer",
                      "C20 Cer","C22 Cer","C24 Cer","C24-0 Cer","C26 Cer",
                      "C14 DHC","C16 DHC","C16-DHC","C18 DHC","C18DHC",
                      "C20 DHC","C22 DHC","C24 DHC","C24DHC","C24-0 DHC","C26 DHC",
                      "C14-SM","C16-SM","C17-SM","C18-SM","C20-SM","C22-SM",
                      "C24-SM","C24-0 SM","C26-SM",
                      "C16 C1P","C16-CP","C24 C1P","C24-CP",
                      "C16 HexCer","C24 HexCer"),
  unsaturated     = c("C18-1 Cer","C24-1 Cer","C26-1 Cer",
                      "C18-1 DHC","C18-1DHC","C24-1 DHC","C24-1DHC","C26-1 DHC",
                      "C18-1-SM","C24-1-SM","C26-1-SM","C261-SM",
                      "C18 C1P","C18-CP","C24-1 C1P",
                      "C18 HexCer","C24-1 HexCer")
)

# --------------------------------------------------------------------------
# CLINICAL RATIOS  (name -> list(numerator_group, denominator_group))
# --------------------------------------------------------------------------
CLINICAL_RATIOS <- list(
  # Individual species ratios
  C16_to_C24_Cer          = list(num = c("C16 Cer"),            den = c("C24 Cer","C24-0 Cer")),
  C24_1_to_C24_0_Cer      = list(num = c("C24-1 Cer"),          den = c("C24 Cer","C24-0 Cer")),
  C18_to_C16_Cer          = list(num = c("C18 Cer","C18-0 Cer"), den = c("C16 Cer")),

  # Enzyme activity markers (desaturase/elongase)
  Cer_to_DHC_C16          = list(num = c("C16 Cer"),            den = c("C16 DHC","C16-DHC")),
  Cer_to_DHC_C24          = list(num = c("C24 Cer","C24-0 Cer"), den = c("C24 DHC","C24DHC","C24-0 DHC")),
  SM_to_Cer_C16           = list(num = c("C16-SM"),             den = c("C16 Cer")),
  S1P_to_Sph              = list(num = c("S1P-d18-1"),           den = c("S-d18-1")),
  S1P_d18_1_to_d18_0      = list(num = c("S1P-d18-1"),           den = c("S1P-d18-0")),

  # Chain length comparisons
  very_long_to_long       = list(num = "very_long_chain",       den = "long_chain"),
  very_long_to_medium     = list(num = "very_long_chain",       den = "medium_chain"),
  long_to_medium          = list(num = "long_chain",            den = "medium_chain"),
  long_to_short           = list(num = "long_chain",            den = "short_chain"),
  medium_to_short         = list(num = "medium_chain",          den = "short_chain"),

  # Class comparisons
  total_Cer_to_SM         = list(num = "ceramides",             den = "sphingomyelins"),
  total_Cer_to_DHC        = list(num = "ceramides",             den = "dihydroceramides"),
  saturated_to_unsaturated = list(num = "saturated",            den = "unsaturated")
)

# --------------------------------------------------------------------------
# HELPER FUNCTIONS
# --------------------------------------------------------------------------

#' Get all sphingolipid abbreviations in panel
get_all_species <- function() SPHINGOLIPID_PANEL$abbreviation

#' Get ceramide species
get_ceramides          <- function() ANALYSIS_GROUPS$ceramides
get_dihydroceramides   <- function() ANALYSIS_GROUPS$dihydroceramides
get_sphingomyelins     <- function() ANALYSIS_GROUPS$sphingomyelins
get_sphingoid_bases    <- function() ANALYSIS_GROUPS$sphingoid_bases
get_sphingoid_base_phosphates <- function() ANALYSIS_GROUPS$sphingoid_base_phosphates
get_hexosylceramides   <- function() ANALYSIS_GROUPS$hexosylceramides
get_ceramide_1_phosphates <- function() ANALYSIS_GROUPS$ceramide_1_phosphates
get_very_long_chain    <- function() ANALYSIS_GROUPS$very_long_chain
get_long_chain         <- function() ANALYSIS_GROUPS$long_chain
get_medium_chain       <- function() ANALYSIS_GROUPS$medium_chain
get_short_chain        <- function() ANALYSIS_GROUPS$short_chain
get_saturated          <- function() ANALYSIS_GROUPS$saturated
get_unsaturated        <- function() ANALYSIS_GROUPS$unsaturated

#' Check which columns in a vector match known sphingolipid names
#' Returns a logical vector
validate_columns <- function(columns) {
  columns %in% SPHINGOLIPID_PANEL$abbreviation
}

#' Get species info for a given abbreviation
get_species_info <- function(abbrev) {
  if (abbrev %in% SPHINGOLIPID_PANEL$abbreviation) {
    SPHINGOLIPID_PANEL[SPHINGOLIPID_PANEL$abbreviation == abbrev, ]
  } else {
    NULL
  }
}
