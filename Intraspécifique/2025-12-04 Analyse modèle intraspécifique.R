# ======================================================================
# Auteur : Paul Cathelineau
# Date   : 2025-12-09
# Objet  : PARTIE 1 Chargement et traitement des données
#          PARTIE 2 Analyse des modèles LMM
#          PARTIE 3 Analyse post-hoc
#          PARTIE 4 Graphique
# ======================================================================

# PARTIE 1 — LIBRAIRIES, DOSSIERS, DONNÉES, FONCTIONS UTILITAIRES ---------
# LIBRAIRIES
libraries <- c(
  "glmmTMB", "DHARMa", "car", "sjPlot", "readr", "dplyr", "lmerTest",
  "emmeans", "multcomp", "multcompView", "ggplot2", "cowplot", "janitor",
  "readxl", "tidyr", "purrr", "MuMIn", "lattice", "gridExtra",
  "performance", "tibble", "gt", "scales", "ggeffects"
)
invisible(lapply(libraries, library, character.only = TRUE))
source("E:/R/04082025_MAIN_QII/R/Analysis_main_QII/utils_analyse.R")

# DOSSIERS
base_dir  <- "E:/R/04082025_MAIN_QII/Data/"
out_dir   <- "E:/R/04082025_MAIN_QII/Out/"
diag_dir  <- file.path(base_dir, "intraspe_lmer_diagnostics")
diag_out  <- file.path(out_dir, "intraspe_lmer")
diag_model_dir <- file.path(diag_out, "diagnostics")

dirs <- c(
  diag_dir,
  diag_out,
  file.path(diag_out, "distributions"),
  file.path(diag_out, "model_tests"),
  diag_model_dir
)
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

# CHARGEMENT DONNÉES 
obj <- readRDS(file.path(diag_dir, "data_intraspe_clean.rds"))
df  <- obj$df_global
str(df, max.level = 1)

# PALETTE
site_colors <- c(
  "NOUR" = "#1b9e77",   # vert
  "GALB" = "#d95f02",   # orange
  "MC87" = "#7570b3"   # violet
)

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


# PARTIE 2 — LMM + AICc + R² + p-values + HEATMAPS + TABLE R² -------------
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


# PARTIE 3 : CLD + CONTRASTS BASÉS SUR LE MEILLEUR MODÈLE ----------------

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

# Ajouter labels d'espèces
species_map <- tibble(
  species_code = names(species_labels),
  species = species_labels
)

cld_final <- left_join(cld_final, species_map, by = "species_code")
contrast_final <- left_join(contrast_final, species_map, by = "species_code")

# Sauvegardes
write_csv(cld_final, file.path(diag_out, "model_tests", "CLD_ALLVARS.csv"))
write_csv(contrast_final, file.path(diag_out, "model_tests", "CONTRASTS_ALLVARS.csv"))

message("\n📄 Lettres CLD et contrastes enregistrés.\n")

# TABLE CONTRASTS
contrast_table_df <- format_contrasts_table(contrast_final)
table_gt <- make_gt_contrast_table(contrast_table_df, diag_out)

# BOXPLOTS SITE
plot_boxplots_site(df_all_species, variables, model_map, cld_final, species_labels, diag_out)

# PARTIE 4 — FIGURES ONTOGENY / BOTH / FULL
# Directories des 3 catégories -------
dir_ont_plot  <- file.path(diag_out, "model_tests", "PLOTS_ONT")
dir_both_plot <- file.path(diag_out, "model_tests", "PLOTS_BOTH")
dir_full_plot <- file.path(diag_out, "model_tests", "PLOTS_FULL")

dir.create(dir_ont_plot,  recursive = TRUE, showWarnings = FALSE)
dir.create(dir_both_plot, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_full_plot, recursive = TRUE, showWarnings = FALSE)

# 1 — MODELE ONTOGENY (pente unique)

for (varname in variables) {
  
  sp_sel <- results %>%
    filter(variable == varname, best_AICc_model == "ontogeny") %>%
    pull(species)
  
  if (length(sp_sel) == 0) next
  
  plot_list <- list()
  
  for (sp_code in sp_sel) {
    
    df_sp2 <- add_ont(list_df[[sp_code]], sp_code) %>%
      filter(!is.na(.data[[varname]]), !is.na(ont))
    
    if (nrow(df_sp2) < 10) next
    
    f_use <- as.formula(paste0(varname, " ~ ont + (1|base_id)"))
    m <- tryCatch(lmer(f_use, df_sp2, REML = TRUE), error = function(e) NULL)
    if (is.null(m)) next
    
    pred <- ggpredict(m, terms = "ont")
    df_pred <- as.data.frame(pred)
    df_pts  <- df_sp2 %>% mutate(response = .data[[varname]])
    
    p <- ggplot() +
      geom_point(data = df_pts,
                 aes(x = ont, y = response, color = site),
                 alpha = 0.6, size = 2.8) +
      geom_ribbon(data = df_pred,
                  aes(x = x, ymin = conf.low, ymax = conf.high),
                  fill = "#1B9E77", alpha = 0.15) +
      geom_line(data = df_pred,
                aes(x = x, y = predicted),
                color = "#1B9E77", linewidth = 1.5) +
      scale_color_manual(values = site_colors) +
      theme_bw(base_size = 22) +
      labs(
        title = species_labels[sp_code],
        subtitle = paste(varname, "— Modèle ONTOGENY (pente unique)"),
        x = "Ontogénie",
        y = varname,
        color = "Site"
      )
    
    plot_list[[length(plot_list)+1]] <- p
  }
  
  ggsave(
    file.path(dir_ont_plot, paste0("PLOT_ONT_", varname, ".png")),
    cowplot::plot_grid(plotlist = plot_list, ncol = 2),
    width = 22, height = 14, dpi = 300
  )
}

# 2 — MODELE BOTH (effets additifs : site + ont) → lignes parallèles

for (varname in variables) {
  
  sp_sel <- results %>%
    filter(variable == varname, best_AICc_model == "both") %>%
    pull(species)
  
  if (length(sp_sel) == 0) next
  
  plot_list <- list()
  
  for (sp_code in sp_sel) {
    
    df_sp2 <- add_ont(list_df[[sp_code]], sp_code) %>%
      filter(!is.na(.data[[varname]]), !is.na(ont))
    
    if (nrow(df_sp2) < 10) next
    
    f_use <- as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
    m <- tryCatch(lmer(f_use, df_sp2, REML = TRUE), error=function(e) NULL)
    if (is.null(m)) next
    
    pred <- ggpredict(m, terms = c("ont", "site"))
    df_pred <- as.data.frame(pred)
    df_pts  <- df_sp2 %>% mutate(response = .data[[varname]])
    
    p <- ggplot() +
      geom_point(data = df_pts, aes(x = ont, y = response, color = site),
                 alpha = 0.6, size = 4) +
      geom_line(data = df_pred,
                aes(x = x, y = predicted, color = group),
                linewidth = 1.4) +
      geom_ribbon(data = df_pred,
                  aes(x = x, ymin = conf.low, ymax = conf.high, fill = group),
                  alpha = 0.15) +
      facet_wrap(~ group) +
      scale_color_manual(values = site_colors) +
      scale_fill_manual(values = site_colors) +
    
      theme_bw(base_size = 22) +
      labs(
        title = species_labels[sp_code],
        subtitle = paste(varname, "— Modèle BOTH (effets additifs)"),
        x = "Ontogénie",
        y = varname,
        color = "Site",
        fill  = "Site"
      )
    
    plot_list[[length(plot_list)+1]] <- p
  }
  
  ggsave(
    file.path(dir_both_plot, paste0("PLOT_BOTH_", varname, ".png")),
    cowplot::plot_grid(plotlist = plot_list, ncol = 2),
    width = 22, height = 14, dpi = 300
  )
}

# 3 — MODELE FULL (interaction site × ont) → pentes différentes

for (varname in variables) {
  
  sp_sel <- results %>%
    filter(variable == varname, best_AICc_model == "full") %>%
    pull(species)
  
  if (length(sp_sel) == 0) next
  
  plot_list <- list()
  
  for (sp_code in sp_sel) {
    
    df_sp2 <- add_ont(list_df[[sp_code]], sp_code) %>%
      filter(!is.na(.data[[varname]]), !is.na(ont))
    
    if (nrow(df_sp2) < 10) next
    
    # === Modèle avec interaction ===
    f_use <- as.formula(paste0(varname, " ~ site * ont + (1|base_id)"))
    m <- tryCatch(lmer(f_use, df_sp2, REML = TRUE), error=function(e) NULL)
    if (is.null(m)) next
    
    pred <- ggpredict(m, terms = c("ont", "site"))
    df_pred <- as.data.frame(pred)
    df_pts  <- df_sp2 %>% mutate(response = .data[[varname]])
    
    # === PLOT FULL SANS FACET ===
    p <- ggplot() +
      
      # POINTS AVEC JITTER
      geom_point(
        data = df_pts,
        aes(x = ont, y = response, color = site),
        alpha = 0.6, size = 4,
        position = position_jitter(width = 0.05, height = 0)
      ) +
      
      # LIGNES DE PRÉDICTION
      geom_line(
        data = df_pred,
        aes(x = x, y = predicted, color = group),
        linewidth = 1.4
      ) +
      
      # BANDES DE CONFIANCE
      geom_ribbon(
        data = df_pred,
        aes(x = x, ymin = conf.low, ymax = conf.high, fill = group),
        alpha = 0.15
      ) +
      
      scale_color_manual(values = site_colors) +
      scale_fill_manual(values = site_colors) +
      
      theme_bw(base_size = 22) +
      theme(
        strip.text = element_text(size = 22, face = "italic"),
        legend.position = "bottom"
      ) +
      
      labs(
        title = species_labels[sp_code],
        subtitle = paste(varname, "— Modèle FULL (interaction site × ont)"),
        x = "Ontogénie",
        y = varname
      )
    
    plot_list[[length(plot_list)+1]] <- p
  }
  
  ggsave(
    file.path(dir_full_plot, paste0("PLOT_FULL_", varname, ".png")),
    cowplot::plot_grid(plotlist = plot_list, ncol = 2),
    width = 22, height = 14, dpi = 300
  )
}

message("\n🎉 Graphiques FULL (sans facet) générés avec succès.\n")
