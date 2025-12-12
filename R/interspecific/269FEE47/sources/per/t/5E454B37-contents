# ----------------------------------------------------------------------------
# Auteur : Paul Cathelineau
# Date : 09-12-2025
# Objectifs :
#   - Analyser les données biomécaniques
#   - Analyse des modèles LMM :
#     - Outliers 
#     - Homoscédasticité
#     - Sauvegarde modele global rds
# ----------------------------------------------------------------------------


# Données -----------------------------------------------------------------
# Librairies
library(tidyverse)
library(readxl)
library(janitor)
library(lme4)
library(DHARMa)
library(influence.ME)
library(readr)
library(nlme)
source("E:/R/04082025_MAIN_QII/R/Analysis_main_QII/utils.R")

# Chemins et dossiers
setwd("E:/R/04082025_MAIN_QII/Data/")
xls_file <- "2025-10-06 Biomechanics data.xlsx"
diag_out_dir <- file.path(getwd(), "intraspe_lmer_diagnostics")
dir.create(diag_out_dir, recursive = TRUE, showWarnings = FALSE)


# Import et mise en forme des données
df <- prepare_data(xls_file, scale_deformation = FALSE)

df_as <- df |>
  dplyr::filter(species == "sciophilum")

df_ap <- df |>
  dplyr::filter(species == "paramaca")

df_eo <- df |>
  dplyr::filter(species == "oleracea")

df_obac <- df |>
  dplyr::filter(species == "bacaba")

df_obat <- df |>
  dplyr::filter(species == "bataua")

my_list <- list(
  df_as = df_as,
  df_ap = df_ap,
  df_eo = df_eo,
  df_obac = df_obac,
  df_obat = df_obat
)

list_h <- list(
  df_as = df_as,
  df_eo = df_eo,
  df_obac = df_obac,
  df_obat = df_obat
)

a = 0
for (name in names(my_list)) {
  a = nrow(my_list[[name]]) + a
  cat(name, ":", nrow(my_list[[name]]), "\n")
}
cat("total :", a)


# Main code ---------------------------------------------------------------

responses <- c(
  "ultimate_tensile_strength",
  "maximal_deformation",
  "young_modulus",
  "density"
)

all_dfs <- my_list  # df_as, df_ap, df_eo, df_obac, df_obat

diag_list <- purrr::imap(all_dfs, function(df_sub, df_name) {
  purrr::map(responses, function(resp) {
    tryCatch(
      diagnostic_intra(df_sub, resp, df_label = df_name),
      error = function(e) {
        message("[DIAG SKIP] ", resp, " [", df_name, "] -> ", e$message)
        NULL
      }
    )
  }) |> purrr::compact()
}) |> unlist(recursive = FALSE)


# SAUVEGARDE DES DONNÉES SIMPLIFIÉES — SANS MODELES, SANS DIAGNOSTICS
# Construction d’une liste par espèce
by_species <- list(
  sciophilum = df_as,
  paramaca   = df_ap,
  oleracea   = df_eo,
  bacaba     = df_obac,
  bataua     = df_obat
)

# Structure finale du RDS : uniquement les données propres
final_data <- list(
  df_global   = df,         # dataframe complet fusionné
  by_species  = by_species  # df par espèce
)

# Sauvegarde propre
rds_out <- file.path(diag_out_dir, "data_intraspe_clean.rds")
saveRDS(final_data, rds_out)

cat("\n✔ Objet de données SIMPLIFIÉ sauvegardé dans : ", rds_out, "\n")

# Vérification
obj <- readRDS(rds_out)
str(obj, max.level = 2)


# TEST DES TRANSFORMATIONS — amélioration de la normalité & homosc --------
# Liste des transformations
transformations <- list(
  none  = function(x) x,
  log   = function(x) ifelse(x > 0, log(x), NA),
  log1p = function(x) log1p(x),
  sqrt  = function(x) ifelse(x >= 0, sqrt(x), NA)
)

# Transformation logit uniquement pour maximal_deformation (0-1)
logit <- function(x) {
  eps <- 1e-6
  x <- pmin(pmax(x, eps), 1 - eps)
  log(x / (1 - x))
}

# Boucle sur espèces × variables × transformations
for (df_name in names(my_list)) {
  df_sub <- my_list[[df_name]]
  
  for (response in responses) {
    
    # Cas spécial logit
    if (response == "maximal_deformation") {
      message("\n### LOGIT TRANSFORMATION APPLIED TO maximal_deformation ###\n")
      diagnostic_transformed(df_sub, response, df_name, "logit", logit)
    }
    
    # Autres transformations
    for (t_name in names(transformations)) {
      diagnostic_transformed(df_sub, response, df_name, t_name, transformations[[t_name]])
    }
  }
}

message("\n📘 FIN DES DIAGNOSTICS TRANSFORMÉS — tous les fichiers sont générés.\n")

# LME avec poids
lme_varident_results <- purrr::imap(all_dfs, function(df_sub, df_name) {
  purrr::map(responses, function(resp) {
    run_lme_varident(df_sub, resp, df_name)
  }) |> compact()
})

### LME avec poids non retenu car n'est pas tout le temps le meilleur modèle => artecfact d'analyse
