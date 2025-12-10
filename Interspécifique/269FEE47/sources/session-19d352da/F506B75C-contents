# ----------------------------------------------------------------------------
# Auteur : Paul Cathelineau
# Date : 09-12-2025
# Objectifs : ANALYSE INTRASPECIFIQUE BIOMÉCANIQUE
#   PARTIE 1 ― Données + diagnostics LMM interspécifiques
#   PARTIE 2 ― Modèles + transformations
#   PARTIE 3 ― Analyse des modèles
#   PARTIE 4 ― Analyse post-hoc
#   PARTIE 5 ― Export tableau final
# ----------------------------------------------------------------------------


# ----------------------------------------------------------------------------
# PARTIE 1 — DONNÉES + LMM intraspécifiques
# ----------------------------------------------------------------------------
# Librairies
library(tidyverse)
library(readxl)
library(janitor)
library(lme4)
library(DHARMa)
library(influence.ME)
library(readr)
library(nlme)
library(glmmTMB)
library(car)
library(sjPlot)
library(readr)
library(dplyr)
library(lmerTest)
library(emmeans)
library(multcomp)
library(multcompView)
library(ggplot2)
library(cowplot)
library(janitor)
library(tidyr)
library(purrr)
library(MuMIn)
library(lattice)
library(gridExtra)
library(performance)
library(tibble)
library(gt)
library(scales)
library(ggeffects)

source("E:/R/04082025_MAIN_QII/R/Analysis_main_QII/intraspecific/prep_data_intraspecific.R")
source("E:/R/04082025_MAIN_QII/R/Analysis_main_QII/intraspecific/diagnostic_intraspecific.R")
source("E:/R/04082025_MAIN_QII/R/Analysis_main_QII/intraspecific/intraspecific_models_analysis.R")
source("E:/R/04082025_MAIN_QII/R/Analysis_main_QII/intraspecific/intraspecific_figures.R")

# Chemins et dossiers
setwd("E:/R/04082025_MAIN_QII/Data/")
xls_file <- "2025-10-06 Biomechanics data.xlsx"
diag_out_dir <- file.path(getwd(), "intraspe_lmer_diagnostics")

dir.create(diag_out_dir, recursive = TRUE, showWarnings = FALSE)

out_dir   <- "E:/R/04082025_MAIN_QII/Out/"
diag_out  <- file.path(out_dir, "intraspe_lmer")
diag_dir <- file.path(diag_out, "diagnostics")
diag_model_dir <- file.path(diag_out, "model_tests")

dir.create(diag_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(diag_model_dir, recursive = TRUE, showWarnings = FALSE)

# Import et mise en forme des données
prep <- prepare_intraspecific(xls_file)

df      <- prep$df
my_list <- prep$my_list
list_h  <- prep$list_h
counts  <- prep$counts
list2env(my_list, envir = .GlobalEnv)

# ----------------------------------------------------------------------------
# PARTIE 2 — Modèles + transformations
# ----------------------------------------------------------------------------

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

# ----------------------------------------------------------------------------
# PARTIE 3 — Analyse des modèles
# ----------------------------------------------------------------------------

# PALETTE
site_colors <- c(
  "NOUR" = "#1b9e77",   # vert
  "GALB" = "#d95f02",   # orange
  "MC87" = "#7570b3"   # violet
)

df <- final_data$df_global

# SPLIT PAR ESPECE & VARIABLES

species_vec <- sort(unique(df$species))
list_df <- lapply(species_vec, function(sp) {
  df_sp <- df %>% dplyr::filter(species == sp)
  message(sp, ": ", nrow(df_sp), " lignes")
  df_sp
})
names(list_df) <- species_vec

variables <- c("ultimate_tensile_strength", "young_modulus",
               "density", "maximal_deformation")

df_all_species <- bind_rows(list_df)


# LMM + AICc + R² + p-values + HEATMAPS + TABLE R² -------------
results_list <- lapply(names(list_df), function(sp) {
  
  res_sp <- lapply(variables, function(v) analyze_model(list_df[[sp]], sp, v))
  
  # garder uniquement les data.frame
  res_sp <- res_sp[vapply(res_sp, function(x) inherits(x, "data.frame"), FUN.VALUE = logical(1))]
  
  if (length(res_sp) == 0) return(NULL)
  
  bind_rows(res_sp)
})

# retirer les NULL
results_list <- results_list[!vapply(results_list, is.null, logical(1))]

# table finale
results <- bind_rows(results_list) %>%
  filter(!is.na(variable))

write_csv(results,
          file.path(diag_out, "model_tests", "SUMMARY_pvalues_models.csv"))

write_csv(results %>% dplyr::select(species, variable, best_AICc_model,
                                    R2m_best, R2c_best, p_model_best),
          file.path(diag_out, "model_tests", "SUMMARY_R2_MODELS.csv"))

message("📄 Tables p-values et R2 par modèle enregistrées.")

df_tab <- results %>%
  dplyr::select(species, variable, best_AICc_model,
                R2m_best, R2c_best, p_model_best) %>%
  arrange(species, variable)

table_R2 <- df_tab %>%
  mutate(
    R2m_best     = round(R2m_best, 3),
    R2c_best     = round(R2c_best, 3),
    p_model_best = signif(p_model_best, 3)
  ) %>%
  gt() %>%
  tab_header(
    title = md("**R² marginal & conditionnel — meilleur modèle AICc**")
  ) %>%
  cols_label(
    species         = "Espèce",
    variable        = "Variable",
    best_AICc_model = "Modèle retenu",
    R2m_best        = "R² marginal",
    R2c_best        = "R² conditionnel",
    p_model_best    = "p (LRT)"
  )

gtsave(table_R2,
       filename = file.path(diag_out, "model_tests", "TABLE_R2_BESTMODELS.png"))


# ----------------------------------------------------------------------------
# PARTIE 4 — Analyse post-hoc
# ----------------------------------------------------------------------------

species_labels <- c(
  "sciophilum" = "Astrocaryum sciophilum",
  "paramaca"   = "Astrocaryum paramaca",
  "oleracea"   = "Euterpe oleracea",
  "bacaba"     = "Oenocarpus bacaba",
  "bataua"     = "Oenocarpus bataua"
)

# --- Helper : Appliquer les labels espèces ---
apply_species_labels <- function(df) {
  df %>%
    mutate(
      species = factor(
        species,
        levels = names(species_labels),
        labels = species_labels
      )
    )
}

# Fusion finale
out <- run_cld_contrasts(
  df_all_species = df_all_species,
  variables = variables,
  results = results,
  add_ont = add_ont,
  species_labels = species_labels,
  diag_out = diag_out
)

cld_final <- out$cld
contrast_final <- out$contrasts

# Sauvegardes
write_csv(cld_final, file.path(diag_out, "model_tests", "CLD_ALLVARS.csv"))
write_csv(contrast_final, file.path(diag_out, "model_tests", "CONTRASTS_ALLVARS.csv"))

message("\n📄 Lettres CLD et contrastes enregistrés.\n")

# TABLE CONTRASTS
contrast_table_df <- format_contrasts_table(contrast_final)
table_gt <- make_gt_contrast_table(contrast_table_df, diag_out)

# BOXPLOTS SITE
model_map <- results %>%
  dplyr::select(species, variable, best_AICc_model)
plot_boxplots_site(df_all_species, variables, model_map, cld_final, species_labels, diag_out)

# PARTIE 4 — FIGURES ONTOGENY / BOTH / FULL

# MODELE ONTOGENY (pente unique)

plot_ontogeny(
  results       = results,
  variables     = variables,
  species_labels = species_labels,
  diag_out      = diag_out,
  list_df       = list_df,
  site_colors   = site_colors
)

# MODELE BOTH (effets additifs : site + ont) → lignes parallèles

plot_both(
  results        = results,
  variables      = variables,
  species_labels = species_labels,
  diag_out       = diag_out,
  list_df        = list_df,
  site_colors    = site_colors
)


# MODELE FULL (interaction site × ont) → pentes différentes

plot_full(
  results        = results,
  variables      = variables,
  species_labels = species_labels,
  diag_out       = diag_out,
  list_df        = list_df,
  site_colors    = site_colors
)
