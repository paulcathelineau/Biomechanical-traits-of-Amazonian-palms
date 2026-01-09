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
library(here)

source(here("R", "intraspecific", "prep_data_intraspecific.R"))
source(here("R", "intraspecific", "diagnostic_intraspecific.R"))
source(here("R", "intraspecific", "intraspecific_models_analysis.R"))
source(here("R", "intraspecific", "intraspecific_figures.R"))

# Chemins et dossiers
xls_file     <- here("Data", "2025-10-06 Biomechanics data.xlsx")

diag_out_dir <- here("Data", "intraspe_lmer_diagnostics")

dir.create(diag_out_dir, recursive = TRUE, showWarnings = FALSE)

diag_dir <- here("Out", "intraspe_lmer", "diagnostics")
diag_model_dir <- here("Out", "intraspe_lmer", "model_tests")

dir.create(diag_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(diag_model_dir, recursive = TRUE, showWarnings = FALSE)

# Import et mise en forme des données
prep <- prepare_intraspecific(xls_file)

df      <- prep$df
my_list <- prep$my_list
list_h  <- prep$list_h
counts  <- prep$counts
list2env(my_list, envir = .GlobalEnv)

# SAUVEGARDE DES DONNÉES SIMPLIFIÉES — SANS MODELES, SANS DIAGNOSTICS

# Structure finale du RDS : uniquement les données propres
final_data <- list(
  df_global   = df,         # dataframe complet fusionné
  my_list  = my_list  # df par espèce
)

# Sauvegarde propre
rds_out <- file.path(diag_out_dir, "data_intraspe_clean.rds")
saveRDS(final_data, rds_out)

cat("\n✔ Objet de données SIMPLIFIÉ sauvegardé dans : ", rds_out, "\n")

# Vérification
obj <- readRDS(rds_out)
str(obj, max.level = 2)

# ----------------------------------------------------------------------------
# PARTIE 2 — Modèles + transformations
# ----------------------------------------------------------------------------

responses <- c(
  "ultimate_tensile_strength",
  "maximal_deformation",
  "young_modulus",
  "density"
)

diag_list <- purrr::imap(my_list, function(df_sub, sp_name) {
  purrr::map(responses, function(resp) {
    tryCatch(
      diagnostic_intra(df_sp = df_sub, response = resp, sp_name = sp_name, verbose = FALSE),
      error = function(e) {
        message("[DIAG SKIP] ", resp, " [", sp_name, "] -> ", e$message)
        NULL
      }
    )
  }) |> purrr::compact()
}) |> unlist(recursive = FALSE)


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
purrr::imap(my_list, function(df_sub, sp_name) {
  
  purrr::walk(responses, function(resp) {
    
    # LOGIT spécial
    if (resp == "maximal_deformation") {
      message("\n### LOGIT TRANSFORMATION APPLIED TO maximal_deformation ###\n")
      diagnostic_transformed(df_sub, resp, sp_name, "logit", logit)
    }
    
    # Autres transformations
    purrr::walk(names(transformations), function(t_name) {
      diagnostic_transformed(df_sub, resp, sp_name, t_name, transformations[[t_name]])
    })
  })
})

message("\n📘 FIN DES DIAGNOSTICS TRANSFORMÉS — tous les fichiers sont générés.\n")

# LME avec poids
lme_varident_results <- purrr::imap(my_list, function(df_sub, sp_name) {
  purrr::map(responses, function(resp) {
    run_lme_varident(df_sub, resp, sp_name)
  }) |> purrr::compact()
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

# LMM + AICc + R² + p-values + HEATMAPS + TABLE R² -------------
results_list <- purrr::imap(my_list, function(df_sub, sp_name) {
  
  res_sp <- purrr::map(responses, function(resp) {
    analyze_model(df_sub, sp_name, resp, verbose = TRUE)
  }) |> purrr::keep(~ inherits(.x, "data.frame")) |> bind_rows()
})

# ----- Boucle par espèce pour créer un PNG ----- 
results_by_species <- bind_rows(results_list) %>%
  filter(!is.na(variable))

for (sp in unique(results_by_species$species)) {
  
  tab_sp <- results_by_species %>% filter(species == sp)
  
  # Combiner toutes les tables de modèles
  model_tables <- tab_sp %>%
    dplyr::select(variable, model_table) %>%
    unnest(cols = c(model_table))
  
  # Appliquer la fonction pour structurer le tableau (header + modèles)
  formatted_table <- model_tables %>%
    add_variable_sections(var_col = "variable", model_col = "model")
  
  # Table GT
  gt_table <- gt(formatted_table) %>%
    fmt_markdown(columns = model) %>%
    fmt_missing(
      columns = everything(),
      missing_text = ""
    ) %>%
    tab_style(
      style = list(
        cell_text(weight = "bold"),
        cell_fill(color = "grey90")
      ),
      locations = cells_body(
        rows = is.na(K) & grepl("\\*\\*", model)
      )
    ) %>%
    fmt_number(
      columns = "K",
      decimals = 0
    ) %>%
    fmt_number(
      columns = c(L, AIC, delta_AIC, w, R2m, R2c),
      decimals = 2
    ) %>%
    cols_label(P_LRT_star = "p (LRT)") %>% 
    tab_header(
      title = md(paste0("**Modèles mixtes – Espèce : ", sp, "**"))
    )
  
  # Export PNG
  gtsave(
    gt_table,
    filename = file.path(diag_model_dir, paste0("MODEL_SUMMARY_", sp, ".png"))
  )
  
  message("✅ PNG généré pour l'espèce : ", sp)
}

# Table finale
results <- bind_rows(results_list) |>
  filter(!is.na(variable))

# Sauvegarde des résultats
write_csv(
  results,
  file.path(diag_model_dir, "SUMMARY_pvalues_models.csv")
)

write_csv(
  results |> dplyr::select(species, variable, best_AICc_model, R2m_best, R2c_best, p_model_best),
  file.path(diag_model_dir, "SUMMARY_R2_MODELS.csv")
)

message("📄 Tables p-values et R2 par modèle enregistrées.")

df_tab <- results %>%
  dplyr::select(species, variable, best_AICc_model,
                R2m_best, R2c_best, p_model_best) %>%
  arrange(species, variable)

df_tab <- results %>%
  dplyr::select(species, variable, best_AICc_model,
                R2m_best, R2c_best, p_model_best) %>%
  arrange(species, variable) %>%
  mutate(
    R2m_best     = round(R2m_best, 3),
    R2c_best     = round(R2c_best, 3),
    # Formater p-values avec étoiles directement
    p_model_best = ifelse(
      is.na(p_model_best),
      NA_character_,
      paste0(signif(p_model_best, 3), " ", sapply(p_model_best, add_significance))
    )
  )


# Table complète
table_R2 <- df_tab %>%
  gt() %>%
  tab_header(
    title = md("**R² marginal & conditionnel — meilleur modèle AICc**")
  ) %>%
  cols_label(
    species             = "Espèce",
    variable            = "Variable",
    best_AICc_model     = "Modèle retenu",
    R2m_best            = "R² marginal",
    R2c_best            = "R² conditionnel",
    p_model_best   = "p (LRT)"
  )

gtsave(table_R2, filename = file.path(diag_model_dir, "TABLE_R2_BESTMODELS.png"))

# Table sans modèles 'null'
table_R3 <- df_tab %>%
  filter(best_AICc_model != "null") %>%
  gt() %>%
  tab_header(
    title = md("**R² marginal & conditionnel — meilleur modèle AICc (sans null)**")
  ) %>%
  cols_label(
    species             = "Espèce",
    variable            = "Variable",
    best_AICc_model     = "Modèle retenu",
    R2m_best            = "R² marginal",
    R2c_best            = "R² conditionnel",
    p_model_best   = "p (LRT)"
  )

gtsave(table_R3, filename = file.path(diag_model_dir, "TABLE_R2_BESTMODELS_WO_NULL.png"))


# ----------------------------------------------------------------------------
# PARTIE 4 — Analyse post-hoc
# ----------------------------------------------------------------------------
df <- final_data$df_global

species_vec <- sort(unique(df$species))

list_df <- lapply(species_vec, function(sp) {
  df %>% dplyr::filter(species == sp)
})

names(list_df) <- species_vec

df_all_species <- bind_rows(list_df)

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
  responses = responses,
  results = results,
  add_ont = add_ont,
  species_labels = species_labels,
  diag_model_dir = diag_model_dir
)

cld_final <- out$cld
contrast_final <- out$contrasts

# Sauvegardes
write_csv(cld_final, file.path(diag_model_dir, "CLD_ALLVARS.csv"))
write_csv(contrast_final, file.path(diag_model_dir, "CONTRASTS_ALLVARS.csv"))

message("\n📄 Lettres CLD et contrastes enregistrés.\n")

# TABLE CONTRASTS
contrast_table_df <- format_contrasts_table(contrast_final) 
table_gt <- make_gt_contrast_table(contrast_table_df, diag_model_dir, "TABLE_PAIRWISE_CONTRASTS.png")

contrast_table_df_filtered <- contrast_table_df %>%
  mutate(
    p.value_num = case_when(
      grepl("^<", p.value) ~ as.numeric(sub("^<", "", p.value)),
      TRUE                 ~ suppressWarnings(as.numeric(p.value))
    )
  ) %>%
  filter(p.value_num < 0.05)  # Garde uniquement les lignes significatives

contrast_table_df_filtered <- format_contrasts_table(contrast_table_df_filtered)

if (nrow(contrast_table_df_filtered) == 0) {
  message("⚠️ Aucune comparaison significative (p < 0.05) à afficher.")
} else {
  make_gt_contrast_table(contrast_table_df_filtered, diag_model_dir, "TABLE_PAIRWISE_CONTRASTS_p_LT_0.05.png")
}

# contrast_table_df <- format_contrasts_table(contrast_final) 
# table_gt <- make_gt_contrast_table(contrast_table_df, diag_model_dir, "TABLE_PAIRWISE_CONTRASTS.png")
# 
# contrast_table_df_filtered <- contrast_table_df %>%
#   mutate(
#     p.value_raw = p.value,  # sauvegarde si besoin
#     p.value = case_when(
#       grepl("^<", p.value) ~ as.numeric(sub("^<", "", p.value)),
#       TRUE                 ~ suppressWarnings(as.numeric(p.value))
#     )
#   ) %>%
#   filter(p.value < 0.05)  # Garde uniquement les lignes où p.value >= 0.05
# 
# contrast_table_df_filtered <- format_contrasts_table(contrast_table_df_filtered)
# # Vérification rapide
# if (nrow(contrast_table_df_filtered) == 0) {
#   message("⚠️ Aucune comparaison significative (p < 0.05) à afficher.")
# } else {
#   make_gt_contrast_table(contrast_table_df_filtered, diag_model_dir, "TABLE_PAIRWISE_CONTRASTS_p_LT_0.05.png")
# }


# BOXPLOTS SITE
model_map <- results %>%
  dplyr::select(species, variable, best_AICc_model)
plot_boxplots_site(df_all_species, responses, model_map, cld_final, species_labels, diag_model_dir)

# PARTIE 4 — FIGURES ONTOGENY / BOTH / FULL

# MODELE ONTOGENY (pente unique)

plot_ontogeny(
  results       = results,
  responses     = responses,
  species_labels = species_labels,
  diag_model_dir      = diag_model_dir,
  my_list       = my_list,
  site_colors   = site_colors
)

# MODELE FULL (effets additifs : site + ont) → lignes parallèles

plot_full(
  results        = results,
  responses      = responses,
  species_labels = species_labels,
  diag_model_dir       = diag_model_dir,
  my_list        = my_list,
  site_colors    = site_colors
)
