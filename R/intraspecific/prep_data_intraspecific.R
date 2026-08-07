# ============================================================================
# prep_data_intraspecific.R
# ----------------------------------------------------------------------------
# ROLE   : Import, clean and split the raw biomechanical data by species.
#          Library sourced by main_intraspecific.R (PART 1).
# PROVIDES
#   prepare_data(xls_file, scale_deformation, include_deformation)
#       Read the morpho (sheet 1) and biomech (sheet 2) sheets, harmonise the
#       palm identifiers, merge both tables -> one tidy data frame.
#   prepare_intraspecific(xls_file, ...)
#       Call prepare_data(), apply the identified exclusions (same as
#       main_interspecific.R PART 1: undetermined individuals dropped,
#       truncated-tensile-test coupons NA'd), then split into one data frame
#       per species (returned in `my_list`) with a sample-size summary.
#   add_ont(df_sp, sp_name)
#       Build the ontogenetic covariate `ont` (rachis length for paramaca,
#       height otherwise), coercing the raw column to numeric.
# REQUIRES : tidyverse, readxl, janitor, purrr, tibble.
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
                         scale_deformation   = FALSE,   # optional: divide strain by 100
                         include_deformation = TRUE     # optional: keep the strain column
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

  # Optional: divide strain by 100 ----------------------------------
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

  # Optional: drop the strain column if not needed
  if (!include_deformation && "maximum_strain" %in% names(df)) {
    df <- df |> select(-maximum_strain)
  }

  return(df)
}

# ----------------------------------------------------------------------
# 2 : Split the data into per-species intraspecific datasets
# ----------------------------------------------------------------------
prepare_intraspecific <- function(xls_file,
                                  scale_deformation   = FALSE,
                                  include_deformation = TRUE) {

  # 1) Reuse prepare_data() defined above ---------------------------
  df <- prepare_data(
    xls_file            = xls_file,
    scale_deformation   = scale_deformation,
    include_deformation = include_deformation
  )

  # 1b) Identified exclusions -- propagated from the interspecific pipeline
  #     (main_interspecific.R PART 1) so both analyses share one cleaned
  #     dataset. --------------------------------------------------------
  # Undetermined/unassigned individuals ("sp. X", "rodriguesii") carry no
  # usable species identity for a within-species comparison.
  df <- df |>
    dplyr::filter(!grepl("sp\\. ?X|rodriguesii", as.character(species), ignore.case = TRUE)) |>
    droplevels()

  # Truncated tensile tests: these two coupons stopped before rupture (strain
  # range < 0.002; the stress-strain curve never reached failure), so their
  # tensile-derived values (Ey, UTS, strain at rupture, specific modulus) are
  # invalid measurement errors. Density is a separate mass/volume measurement
  # and is retained. Only the tensile traits are set to NA (then dropped
  # per-trait by complete.cases downstream, in diagnostic_intra()).
  bad_tensile_samples <- c("GALB_0126_3", "GALB_0116_1")
  df <- df |>
    dplyr::mutate(dplyr::across(
      dplyr::any_of(c("young_modulus", "ultimate_tensile_strength",
                      "maximum_strain", "specific_modulus")),
      ~ ifelse(sample_id %in% bad_tensile_samples, NA_real_, .x)
    ))

  # 2) One sub-dataset per species ----------------------------------
  my_list <- list(
    sciophilum = df |> dplyr::filter(species == "sciophilum"),
    paramaca   = df |> dplyr::filter(species == "paramaca"),
    oleracea   = df |> dplyr::filter(species == "oleracea"),
    bacaba     = df |> dplyr::filter(species == "bacaba"),
    bataua     = df |> dplyr::filter(species == "bataua")
  )

  # 3) Sample-size table --------------------------------------------
  counts <- tibble::tibble(
    dataset = names(my_list),
    n_rows  = purrr::map_int(my_list, nrow)
  ) |>
    mutate(total = sum(n_rows))

  message("\nSample sizes of the intraspecific datasets:")
  print(counts)

  # 4) Return -------------------------------------------------------
  return(list(
    df      = df,
    my_list = my_list,
    counts  = counts
  ))
}

# ----------------------------------------------------------------------
# 3 : Build the ontogenetic covariate `ont`
#     paramaca -> longest-rachis length ; other species -> height
# ----------------------------------------------------------------------
add_ont <- function(df_sp, sp_name) {

  if (sp_name %in% c("paramaca")) {

    df_clean <- df_sp %>%
      filter(!length_of_the_longest_rachis_m %in% c("NA", "NACC", "", " ")) %>%
      mutate(
        length_of_the_longest_rachis_m = case_when(
          length_of_the_longest_rachis_m == "NAP" ~ "0",
          TRUE ~ as.character(length_of_the_longest_rachis_m)
        ),
        length_of_the_longest_rachis_m = as.numeric(length_of_the_longest_rachis_m),
        ont = length_of_the_longest_rachis_m
      )

    # If no valid row remains, create ont = NA
    if (nrow(df_clean) == 0) {
      df_clean <- df_sp %>% mutate(ont = NA_real_)
    }

    return(df_clean)

  } else {

    df_clean <- df_sp %>%
      filter(!height %in% c("NA", "NACC", "", " ")) %>%
      mutate(
        height = case_when(
          height == "NAP" ~ "0",
          TRUE ~ as.character(height)
        ),
        height = as.numeric(height),
        ont = height
      )

    if (nrow(df_clean) == 0) {
      df_clean <- df_sp %>% mutate(ont = NA_real_)
    }

    return(df_clean)
  }
}
