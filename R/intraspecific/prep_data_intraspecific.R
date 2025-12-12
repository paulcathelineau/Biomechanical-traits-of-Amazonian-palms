# prep_data_intraspecific.R ---------------------------------------------------------------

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
# 2 : Fonction pour préparer les jeux de données intra-spécifiques
# ----------------------------------------------------------------------
prepare_intraspecific <- function(xls_file,
                                  scale_deformation = FALSE,
                                  include_deformation = TRUE) {
  
  # 1) Appel simple à prepare_data() déjà définie plus haut -------
  df <- prepare_data(
    xls_file = xls_file,
    scale_deformation = scale_deformation,
    include_deformation = include_deformation
  )
  
  # 2) Création automatique des sous-datasets ----------------------
  df_as   <- df |> dplyr::filter(species == "sciophilum")
  df_ap   <- df |> dplyr::filter(species == "paramaca")
  df_eo   <- df |> dplyr::filter(species == "oleracea")
  df_obac <- df |> dplyr::filter(species == "bacaba")
  df_obat <- df |> dplyr::filter(species == "bataua")
  
  # Liste complète
  my_list <- list(
    sciophilum   = df_as,
    paramaca   = df_ap,
    oleracea   = df_eo,
    bacaba = df_obac,
    bataua = df_obat
  )
  
  # Liste “hautes” (sans paramaca)
  list_h <- list(
    df_as   = df_as,
    df_eo   = df_eo,
    df_obac = df_obac,
    df_obat = df_obat
  )
  
  # 3) Tableau des effectifs ---------------------------------------
  counts <- tibble::tibble(
    dataset = names(my_list),
    n_rows  = purrr::map_int(my_list, nrow)
  ) |>
    mutate(total = sum(n_rows))
  
  # Affichage console propre
  message("\n📊 Effectifs des datasets intraspécifiques :")
  print(counts)
  
  # 4) Retour -------------------------------------------------------
  return(list(
    df      = df,
    my_list = my_list,
    list_h  = list_h,
    counts  = counts
  ))
}

# Création de la variable ont (Ontogénie)
add_ont <- function(df_sp, sp_name) {
  
  if (sp_name == "paramaca") {
    
    df_sp %>%
      filter(!length_of_the_longest_rachis_m %in% c("NA", "NACC", "", " ")) %>%
      mutate(
        length_of_the_longest_rachis_m = case_when(
          length_of_the_longest_rachis_m == "NAP" ~ "0",
          TRUE ~ as.character(length_of_the_longest_rachis_m)
        ),
        length_of_the_longest_rachis_m = as.numeric(length_of_the_longest_rachis_m),
        ont = length_of_the_longest_rachis_m
      )
    
  } else {
    
    df_sp %>%
      filter(!height %in% c("NA", "NACC", "", " ")) %>%
      mutate(
        height = case_when(
          height == "NAP" ~ "0",
          TRUE ~ as.character(height)
        ),
        height = as.numeric(height),
        ont = height
      )
  }
}
# ----------------------------------------------------------------------
# Cook’s threshold
# ----------------------------------------------------------------------
.cooks_threshold <- function(n_groups) {
  4 / n_groups
}