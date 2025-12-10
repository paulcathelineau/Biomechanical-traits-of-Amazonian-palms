# ----------------------------------------------------------------------------
# Auteur : Paul Cathelineau
# Date : 09-12-2025
# Objectifs : ANALYSE INTERSPÉCIFIQUE BIOMÉCANIQUE
#   PARTIE 1 ― Données + diagnostics LMM interspécifiques
#   PARTIE 2 ― Modèles + transformations
#   PARTIE 3 ― Analyse modèles
#   PARTIE 4 ― Analyse post-hoc
#   PARTIE 5 ― Export tableau final
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
# PARTIE 1 — DONNÉES + LMM interspécifiques
# ----------------------------------------------------------------------------

# Librairies 
library(tidyverse)
library(readxl)
library(janitor)
library(lme4)
library(DHARMa)
library(influence.ME)
library(readr)
library(glmmTMB)
library(car)
library(sjPlot)
library(dplyr)
library(lmerTest)     # ranova(), Satterthwaite/KR
library(emmeans)
library(multcomp)
library(multcompView)
library(ggplot2)
library(cowplot)
library(gt)
library(scales)
source("E:/R/04082025_MAIN_QII/R/Analysis_main_QII/interspecific/prep_data_interspecific.R")
source("E:/R/04082025_MAIN_QII/R/Analysis_main_QII/interspecific/diagnostic_interspecific.R")
source("E:/R/04082025_MAIN_QII/R/Analysis_main_QII/interspecific/interspecific_models_analysis.R")
source("E:/R/04082025_MAIN_QII/R/Analysis_main_QII/interspecific/interspecific_figures.R")

# Chemins et dossiers
setwd("E:/R/04082025_MAIN_QII/Data/")
xls_file <- "2025-10-06 Biomechanics data.xlsx"
diag_out_dir <- file.path(getwd(), "interspe_lmer_diagnostics")
dir.create(diag_out_dir, recursive = TRUE, showWarnings = FALSE)

export_dir <- "E:/R/04082025_MAIN_QII/Out/interspe_lmer"
dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)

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

# ----------------------------------------------------------------------------
# PARTIE 2 — Modèles + transformations optimales
# ----------------------------------------------------------------------------

mods_diag <- global_object$models
# On s'assure d'avoir les 4 variables d'intérêt
needed <- c("density", "maximal_deformation", "young_modulus", "ultimate_tensile_strength")
stopifnot(all(needed %in% names(mods_diag)))

# Transformation des variables --------------------------------------------

prep_d  <- prepare_from_global_model(mods_diag[["density"]],
                                     response_name = "density",
                                     transform = "log")
prep_md <- prepare_from_global_model(mods_diag[["maximal_deformation"]],
                                     response_name = "maximal_deformation",
                                     transform = "none")
prep_y  <- prepare_from_global_model(mods_diag[["young_modulus"]],
                                     response_name = "young_modulus",
                                     transform = "log")
prep_u  <- prepare_from_global_model(mods_diag[["ultimate_tensile_strength"]],
                                     response_name = "ultimate_tensile_strength",
                                     transform = "log")

density                   <- prep_d$df_clean
maximal_deformation       <- prep_md$df_clean
young_modulus             <- prep_y$df_clean
ultimate_tensile_strength <- prep_u$df_clean

# TRANSFORMATION :
#  - density contient maintenant "log_density"
#  - young_modulus contient "log_young_modulus"
#  - ultimate_tensile_strength contient "log_ultimate_tensile_strength"
#  - maximal_deformation est encore en % ici (on divisera par 100 dans la partie modèle)

# ----------------------------------------------------------------------------
# PARTIE 3 — DONNÉES + LMM interspécifiques
# ----------------------------------------------------------------------------
# Modèle test avec Maximum likelihood puis REML ---------------------------

# Density (log-transformed)
df_d <- density
stopifnot(all(c("log_density","species","base_id") %in% names(df_d)))
model_df_d <- lmer(log_density ~ species + (1 | base_id), data = df_d, REML = FALSE)
cat("\n[Density] Effets fixes (ML):\n"); print(drop1(model_df_d, test = "Chisq"))
cat("\n[Density] Anova II (ML):\n");     print(car::Anova(model_df_d, type = "II"))
cat("\n[Density] Effet aléatoire (ranova, ML):\n"); print(ranova(model_df_d))

# Maximal deformation (fraction 0-1)
df_md <- maximal_deformation
stopifnot(all(c("maximal_deformation","species","base_id") %in% names(df_md)))
df_md$maximal_deformation <- df_md$maximal_deformation / 100
model_gauss <- lmer(maximal_deformation ~ species + (1 | base_id), data = df_md, REML = FALSE)
cat("\n[MaxDefo] Effets fixes (ML):\n"); print(drop1(model_gauss, test = "Chisq"))
cat("\n[MaxDefo] Anova II (ML):\n");     print(car::Anova(model_gauss, type = "II"))
cat("\n[MaxDefo] Effet aléatoire (ranova, ML):\n"); print(ranova(model_gauss))

# Young modulus (log-transformed)
df_y <- young_modulus
stopifnot(all(c("log_young_modulus","species","base_id") %in% names(df_y)))
model_df_y <- lmer(log_young_modulus ~ species + (1 | base_id), data = df_y, REML = FALSE)
cat("\n[Young] Effets fixes (ML):\n"); print(drop1(model_df_y, test = "Chisq"))
cat("\n[Young] Anova II (ML):\n");     print(car::Anova(model_df_y, type = "II"))
cat("\n[Young] Effet aléatoire (ranova, ML):\n"); print(ranova(model_df_y))

# UTS (log-transformed)
df_u <- ultimate_tensile_strength
stopifnot(all(c("log_ultimate_tensile_strength","species","base_id") %in% names(df_u)))
model_df_u <- lmer(log_ultimate_tensile_strength ~ species + (1 | base_id), data = df_u, REML = FALSE)
cat("\n[UTS] Effets fixes (ML):\n"); print(drop1(model_df_u, test = "Chisq"))
cat("\n[UTS] Anova II (ML):\n");     print(car::Anova(model_df_u, type = "II"))
cat("\n[UTS] Effet aléatoire (ranova, ML):\n"); print(ranova(model_df_u))

# --- Update en REML (modèles finaux pour estimation / post hoc) ---
model_df_d_REML  <- update(model_df_d,  REML = TRUE)
model_gauss_REML <- update(model_gauss, REML = TRUE)
model_df_y_REML  <- update(model_df_y,  REML = TRUE)
model_df_u_REML  <- update(model_df_u,  REML = TRUE)

# Vérif rapide
mods <- list(
  Density = model_df_d_REML,
  Maximal_deformation = model_gauss_REML,
  Young_modulus = model_df_y_REML,
  UTS = model_df_u_REML
)

lapply(names(mods), function(nm) {
  cat("\n=== Summary (REML) —", nm, "===\n")
  print(summary(mods[[nm]]))
})

# Tableau pour le rapport
sjPlot::tab_model(model_df_d_REML, model_gauss_REML, model_df_y_REML, model_df_u_REML)

# ----------------------------------------------------------------------------
# PARTIE 4 — Analyse post-hoc
# ----------------------------------------------------------------------------

# Labels des variables
var_labels <- c(
  "Young_modulus"       = "MOE",
  "UTS"                 = "σmax",
  "Maximal_deformation" = "εmax",
  "Density"             = "ρ"
)

species_labels_chr <- c(
  bacaba     = "italic(Oenocarpus)~italic(bacaba)",
  bataua     = "italic(Oenocarpus)~italic(bataua)",
  oleracea   = "italic(Euterpe)~italic(oleracea)",
  paramaca   = "italic(Astrocaryum)~italic(paramaca)",
  sciophilum = "italic(Astrocaryum)~italic(sciophilum)"
)
species_levels <- names(species_labels_chr)

letters_list <- list(
  Density             = make_letters_df(model_df_d_REML,  "species"),
  Maximal_deformation = make_letters_df(model_gauss_REML, "species"),
  Young_modulus       = make_letters_df(model_df_y_REML,  "species"),
  UTS                 = make_letters_df(model_df_u_REML,  "species")
)

p1 <- make_plot("Density",             model_df_d_REML,  density,                   letters_list$Density,             FALSE, TRUE)
p2 <- make_plot("Maximal_deformation", model_gauss_REML, maximal_deformation,       letters_list$Maximal_deformation, FALSE, TRUE)
p3 <- make_plot("Young_modulus",       model_df_y_REML,  young_modulus,             letters_list$Young_modulus,       FALSE, TRUE)
p4 <- make_plot("UTS",                 model_df_u_REML,  ultimate_tensile_strength, letters_list$UTS,                 TRUE,  TRUE)

aligned <- cowplot::align_plots(p1, p2, p3, p4, align = "v", axis = "l")
g <- cowplot::plot_grid(plotlist = aligned, ncol = 1,
                        rel_heights = c(1, 1, 1, 1.5), labels = NULL)

ggsave(
  filename = file.path(export_dir, "PLOTS_INTERSPECIFIQUES.png"),
  plot     = g,
  width    = 28,     # en pouces
  height   = 26,
  dpi      = 300
)

# ----------------------------------------------------------------------------
# PARTIE 5 — Export tableau
# ----------------------------------------------------------------------------

posthoc_gt <- make_posthoc_table(mods)

gtsave(
  posthoc_gt,
  filename = file.path(export_dir, "POSTHOC_TUKEY_TABLE.png"),
  vwidth  = 800,   # largeur en pixels
  vheight = 2600   # hauteur en pixels
)
