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
source("E:/R/04082025_MAIN_QII/R/Analysis_main_QII/utils.R")

# Chemins et dossiers
setwd("E:/R/04082025_MAIN_QII/Data/")
xls_file <- "2025-10-06 Biomechanics data.xlsx"
diag_out_dir <- file.path(getwd(), "interspe_lmer_diagnostics")
dir.create(diag_out_dir, recursive = TRUE, showWarnings = FALSE)


# Import et mise en forme des données
df <- prepare_data(xls_file, scale_deformation = FALSE)

# Main code ---------------------------------------------------------------
responses <- c(
  "ultimate_tensile_strength",
  "maximal_deformation",
  "young_modulus",
  "specific_modulus",
  "density"
)

diag_index <- purrr::map(responses, function(resp) {
  tryCatch(
    diagnostic_inter(df, resp),
    error = function(e) {
      message("[DIAG SKIP] ", resp, " -> ", e$message)
      NULL
    }
  )
}) |> purrr::compact()


# Construction de la table récapitulative
diag_tbl <- purrr::map_df(diag_index, function(x) {
  tibble::tibble(
    response   = x$response,
    fig_comb   = x$fig_comb,
    dharma_csv = x$dharma_csv,
    cooks_csv  = x$cooks_csv,
    report_txt = x$report_txt
  )
})

diag_index_csv <- file.path(diag_out_dir, "lmer_diagnostic_index.csv")
readr::write_csv(diag_tbl, diag_index_csv)
print(diag_tbl)
cat("\nIndex écrit dans : ", diag_index_csv, "\n", sep = "")

# Sauvegarde RDS global
# Liste des modèles lmer
all_models <- purrr::map(diag_index, "model")
names(all_models) <- purrr::map_chr(diag_index, "response")

global_object <- list(
  models     = all_models,
  diag_index = diag_tbl
)

global_rds <- file.path(diag_out_dir, "interspe_lmer_models.rds")
saveRDS(global_object, global_rds)
cat("✅ Fichier RDS global écrit dans : ", global_rds, "\n", sep = "")