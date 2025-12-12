# prep_data_interspecific.R ---------------------------------------------------------------

library(tidyverse)
library(lme4)
library(DHARMa)
library(influence.ME)
library(janitor)
library(readxl)

# ----------------------------------------------------------------------
# 1 : Fonction pour importer / nettoyer les données
# ----------------------------------------------------------------------
prepare_data <- function(xls_file,
                         scale_deformation = FALSE,   # optionnel
                         include_deformation = TRUE   # optionnel
) {
  
  # Import ----------------------------------------------------------
  morpho <- read_excel(xls_file, sheet = 1) |> clean_names()
  biomech <- read_excel(xls_file, sheet = 2) |> clean_names()
  
  # Nettoyage des identifiants --------------------------------------
  morpho2 <- morpho |>
    mutate(base_id = gsub("-", "_", non_redundant_palm_id, fixed = TRUE))
  
  biomech2 <- biomech |>
    mutate(
      base_id = sub("_(\\d+)$", "", sample_id),
      replica = as.integer(sub(".*_(\\d+)$", "\\1", sample_id))
    )
  
  # Option : division deformation par 100 ----------------------------
  if (scale_deformation && "maximal_deformation" %in% names(biomech2)) {
    biomech2 <- biomech2 |>
      mutate(maximal_deformation = maximal_deformation / 100)
  }
  
  # Fusion -----------------------------------------------------------
  df <- biomech2 |>
    left_join(morpho2, by = "base_id", suffix = c("_bio", "_morpho")) |>
    mutate(
      base_id = factor(base_id),
      species = factor(species),
      site = factor(site)
    ) |>
    dplyr::select(sample_id, base_id, replica, everything())
  
  # Option : retirer la colonne deformation si inutile
  if (!include_deformation && "maximal_deformation" %in% names(df)) {
    df <- df |> select(-maximal_deformation)
  }
  
  return(df)
}

# ----------------------------------------------------------------------
# Cook’s threshold
# ----------------------------------------------------------------------
.cooks_threshold <- function(n_groups) {
  4 / n_groups
}