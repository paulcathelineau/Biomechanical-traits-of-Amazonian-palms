# ============================================================================
# prep_data_interspecific.R
# ----------------------------------------------------------------------------
# ROLE   : Import and clean the raw biomechanical data.
#          Library sourced by main_interspecific.R (PART 1).
# PROVIDES
#   prepare_data(xls_file, scale_deformation, include_deformation)
#     Reads the morpho (sheet 1) and biomech (sheet 2) sheets, harmonises the
#     palm identifiers, merges both tables and returns one tidy data frame with
#     species, site and base_id as factors (+ replica index).
# REQUIRES : tidyverse, readxl, janitor.
# ============================================================================

library(tidyverse)
library(lme4)
library(DHARMa)
library(influence.ME)
library(janitor)
library(readxl)

# ----------------------------------------------------------------------
# 1 : Import and clean the raw data
# ----------------------------------------------------------------------
prepare_data <- function(xls_file,
                         scale_deformation   = FALSE,   # optional: divide deformation by 100
                         include_deformation = TRUE     # optional: keep the deformation column
) {

  # Import ----------------------------------------------------------
  morpho  <- read_excel(xls_file, sheet = 1) |> clean_names()
  biomech <- read_excel(xls_file, sheet = 2) |> clean_names()

  # Clean the identifiers -------------------------------------------
  morpho2 <- morpho |>
    mutate(base_id = gsub("-", "_", non_redundant_palm_id, fixed = TRUE))

  biomech2 <- biomech |>
    mutate(
      base_id = sub("_(\\d+)$", "", sample_id),
      replica = as.integer(sub(".*_(\\d+)$", "\\1", sample_id))
    )

  # Optional: divide deformation by 100 -----------------------------
  if (scale_deformation && "maximum_strain" %in% names(biomech2)) {
    biomech2 <- biomech2 |>
      mutate(maximum_strain = maximum_strain / 100)
  }

  # Merge -----------------------------------------------------------
  df <- biomech2 |>
    left_join(morpho2, by = "base_id", suffix = c("_bio", "_morpho")) |>
    mutate(
      base_id = factor(base_id),
      species = factor(species),
      site    = factor(site)
    ) |>
    dplyr::select(sample_id, base_id, replica, everything())

  # Optional: drop the deformation column if not needed
  if (!include_deformation && "maximum_strain" %in% names(df)) {
    df <- df |> select(-maximum_strain)
  }

  return(df)
}
