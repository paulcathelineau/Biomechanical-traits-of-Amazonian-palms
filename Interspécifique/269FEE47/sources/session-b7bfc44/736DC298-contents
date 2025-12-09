# ======================================================================
# PARTIE 1 — LIBRAIRIES, DOSSIERS, DONNÉES, FONCTIONS UTILITAIRES
# ======================================================================

# --- 1) LIBRAIRIES ----------------------------------------------------
libraries <- c(
  "glmmTMB", "DHARMa", "car", "sjPlot", "readr", "dplyr", "lmerTest",
  "emmeans", "multcomp", "multcompView", "ggplot2", "cowplot", "janitor",
  "readxl", "tidyr", "purrr", "MuMIn", "lattice", "gridExtra",
  "performance", "tibble", "gt", "scales", "ggeffects"
)
invisible(lapply(libraries, library, character.only = TRUE))

# --- 2) DOSSIERS ------------------------------------------------------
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

# --- 3) CHARGEMENT DONNÉES --------------------------------------------
obj <- readRDS(file.path(diag_dir, "data_intraspe_clean.rds"))
df  <- obj$df_global
str(df, max.level = 1)

# --- 4) FONCTIONS UTILITAIRES -----------------------------------------
sci <- function(x) ifelse(is.na(x), NA_character_, formatC(x, format = "e", digits = 2))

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


safe_lmer <- function(formula, data, REML = FALSE, contrasts = NULL) {
  tryCatch(
    lmer(formula, data = data, REML = REML, contrasts = contrasts),
    error = function(e) NULL
  )
}

safe_r2 <- function(mod) {
  tryCatch({
    r2 <- performance::r2_nakagawa(mod)
    c(
      R2_marginal    = unname(r2$R2_marginal[1]),
      R2_conditional = unname(r2$R2_conditional[1])
    )
  }, error = function(e) c(R2_marginal = NA_real_, R2_conditional = NA_real_))
}

site_colors <- c(
  "NOUR" = "#1b9e77",   # vert
  "GALB" = "#d95f02",   # orange
  "MC87" = "#7570b3"   # violet
)

# --- 5) SPLIT PAR ESPECE & VARIABLES ----------------------------------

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

# ======================================================================
# PARTIE 2 — LMM + AICc + R² + p-values + HEATMAPS + TABLE R²
# ======================================================================
# --- 8) ANALYSE LMM + AICc + P_value + R² + DIAGNOSTICS -------------------------
analyze_model <- function(df_sp, sp_name, varname) {
  
  # ---- TEMPLATE STANDARD (ligne vide) ----
  empty_row <- tibble(
    species          = sp_name,
    variable         = varname,
    p_model_best     = NA_real_,
    AICc_null        = NA_real_,
    AICc_ontogeny    = NA_real_,
    AICc_site        = NA_real_,
    AICc_both        = NA_real_,
    AICc_full        = NA_real_,
    delta_null        = NA_real_,
    delta_ontogeny    = NA_real_,
    delta_site        = NA_real_,
    delta_both        = NA_real_,
    delta_full        = NA_real_,
    best_AICc_model  = NA_character_,
    modeled          = FALSE,
    R2m_best         = NA_real_,
    R2c_best         = NA_real_
  )
  
  if (!(varname %in% names(df_sp))) return(empty_row)
  
  df2 <- add_ont(df_sp, sp_name)
  if (nrow(df2) < 10) return(empty_row)
  
  # ---- Définition des modèles ----
  f_null     <- as.formula(paste0(varname, " ~ 1 + (1|base_id)"))
  f_ontogeny <- as.formula(paste0(varname, " ~ ont + (1|base_id)"))
  f_site     <- as.formula(paste0(varname, " ~ site + (1|base_id)"))
  f_both     <- as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
  f_full     <- as.formula(paste0(varname, " ~ site * ont + (1|base_id)"))
  
  # ---- Fit ML (AICc) ----
  m_null_ML     <- safe_lmer(f_null,     df2, REML = FALSE)
  m_ontogeny_ML <- safe_lmer(f_ontogeny, df2, REML = FALSE)
  m_site_ML     <- safe_lmer(f_site,     df2, REML = FALSE)
  m_both_ML     <- safe_lmer(f_both,     df2, REML = FALSE)
  m_full_ML     <- safe_lmer(f_full,     df2, REML = FALSE)
  
  mods <- list(
    null     = m_null_ML,
    ontogeny = m_ontogeny_ML,
    site     = m_site_ML,
    both     = m_both_ML,
    full     = m_full_ML
  )
  
  valid <- !vapply(mods, is.null, logical(1))
  aic_vec <- sapply(mods[valid], MuMIn::AICc)
  
  best_name <- names(which.min(aic_vec))
  delta_vec <- aic_vec - min(aic_vec)
  
  cat(sp_name, "-", varname)
  print(best_name)
  print(aic_vec)

  
  # ---- p-value du meilleur modèle (LRT) ----
  best_mod <- mods[[best_name]]
  
  ref_model <- switch(best_name,
                      "null"     = NULL,
                      "ontogeny" = m_null_ML,
                      "site"     = m_null_ML,
                      "both"     = m_null_ML,
                      "full"     = m_both_ML
  )
  
  p_model_best <- tryCatch({
    if (is.null(ref_model)) return(NA_real_)
    an <- anova(ref_model, best_mod, test = "Chisq")
    an$`Pr(>Chisq)`[2]
  }, error = function(e) NA_real_)
  
  # ---- R² du meilleur modèle ----
  r2_best <- safe_r2(best_mod)
  
  # ---- Diagnostics DHARMa ----
  if (!is.null(best_mod)) {
    res_dh <- tryCatch(simulateResiduals(best_mod, n = 1000), error = function(e) NULL)
    
    if (!is.null(res_dh)) {
      diag_txt <- capture.output({
        cat("Diagnostics DHARMa pour", sp_name, "-", varname,
            "| modèle sélectionné :", best_name, "\n\n")
        print(summary(best_mod))
        cat("\n--- Tests DHARMa ---\n")
        print(testDispersion(res_dh))
        print(testUniformity(res_dh))
        print(testResiduals(res_dh))
      })
      
      writeLines(
        diag_txt,
        file.path(diag_model_dir,
                  paste0("DHARMa_", sp_name, "_", varname, "_", best_name, ".txt"))
      )
    }
  }

  # ---- Tibble ----
  tibble(
    species          = sp_name,
    variable         = varname,
    p_model_best     = p_model_best,
    
    AICc_null        = if ("null"     %in% names(aic_vec)) aic_vec["null"]     else NA_real_,
    AICc_ontogeny    = if ("ontogeny" %in% names(aic_vec)) aic_vec["ontogeny"] else NA_real_,
    AICc_site        = if ("site"     %in% names(aic_vec)) aic_vec["site"]     else NA_real_,
    AICc_both        = if ("both"     %in% names(aic_vec)) aic_vec["both"]     else NA_real_,
    AICc_full        = if ("full"     %in% names(aic_vec)) aic_vec["full"]     else NA_real_,
    
    delta_null       = if ("null"     %in% names(delta_vec)) delta_vec["null"]     else NA_real_,
    delta_ontogeny   = if ("ontogeny" %in% names(delta_vec)) delta_vec["ontogeny"] else NA_real_,
    delta_site       = if ("site"     %in% names(delta_vec)) delta_vec["site"]     else NA_real_,
    delta_both       = if ("both"     %in% names(delta_vec)) delta_vec["both"]     else NA_real_,
    delta_full       = if ("full"     %in% names(delta_vec)) delta_vec["full"]     else NA_real_,
    
    best_AICc_model  = best_name,
    modeled          = TRUE,
    R2m_best         = r2_best["R2_marginal"],
    R2c_best         = r2_best["R2_conditional"]
  )
  
}

# --- 9) BOUCLE GLOBALE ESPECE × VARIABLE ------------------------------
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


# ======================================================================
#   PARTIE 3 : CLD + CONTRASTS BASÉS SUR LE MEILLEUR MODÈLE (AICc → ML → REML)
# ======================================================================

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

# ======================================================================
#   CLD + CONTRASTS (corrigé)
# ======================================================================

cld_all <- list()
contrast_all <- list()

for (varname in variables) {
  
  df_var <- df_all_species %>%
    filter(!is.na(.data[[varname]]))
  
  if (nrow(df_var) == 0) next
  
  for (sp_code in unique(df_var$species)) {
    
    # -----------------------------
    # 1) Données pour cette espèce
    # -----------------------------
    df_sp_raw <- df_var %>% filter(species == sp_code)
    
    # Appliquer add_ont() comme dans analyze_model()
    df_sp <- add_ont(df_sp_raw, sp_code) %>%
      filter(!is.na(.data[[varname]]), !is.na(ont))
    
    if (nrow(df_sp) < 10) next
    
    # -----------------------------
    # 2) Meilleur modèle AICc
    # -----------------------------
    res_row <- results %>%
      filter(species == sp_code, variable == varname)
    
    if (nrow(res_row) == 0) next
    
    best_mod <- res_row$best_AICc_model[1]
    p_global <- res_row$p_model_best[1]
    
    # Post hoc uniquement si effet site présent
    if (!(best_mod %in% c("site", "both", "full"))) next
    
    # -----------------------------
    # 3) Formule du modèle REML
    # -----------------------------
    f_use <- switch(
      best_mod,
      site = as.formula(paste0(varname, " ~ site + (1|base_id)")),
      both = as.formula(paste0(varname, " ~ site + ont + (1|base_id)")),
      full = as.formula(paste0(varname, " ~ site * ont + (1|base_id)"))
    )
    
    # Fit REML (post hoc)
    m <- tryCatch(lmer(f_use, df_sp, REML = TRUE), error = function(e) NULL)
    if (is.null(m)) next
    
    # -----------------------------
    # 4) EMMeans par site
    # -----------------------------
    em <- tryCatch(emmeans(m, ~ site), error = function(e) NULL)
    if (is.null(em)) next
    
    # -----------------------------
    # 5) CLD
    # -----------------------------
    cld_df <- as.data.frame(cld(em, Letters = letters))
    cld_df$.group <- gsub(" ", "", cld_df$.group)  # enlever espaces
    
    cld_df$species_code <- sp_code
    cld_df$variable     <- varname
    cld_df$p_global_LRT <- p_global
    cld_df$best_model   <- best_mod
    
    cld_all[[length(cld_all) + 1]] <- cld_df
    
    # -----------------------------
    # 6) CONTRASTES PAIRWISE TUKEY
    # -----------------------------
    cont <- contrast(em, method = "pairwise", adjust = "tukey")
    cont_df <- as.data.frame(cont)
    
    cont_df$species_code <- sp_code
    cont_df$variable     <- varname
    cont_df$p_global_LRT <- p_global
    cont_df$best_model   <- best_mod
    
    contrast_all[[length(contrast_all) + 1]] <- cont_df
  }
}

# -----------------------------
# 7) Fusion finale
# -----------------------------
cld_final <- bind_rows(cld_all)
contrast_final <- bind_rows(contrast_all)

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

# ======================================================================
# TABLE CONTRASTS — style identique à TABLE_R2_BESTMODELS
# ======================================================================

contrast_table_df <- contrast_final %>%
  mutate(
    p.value      = ifelse(p.value < 1e-4, "<1e-4",
                          formatC(p.value, format="e", digits=2)),
    p_global_LRT = ifelse(p_global_LRT < 1e-4, "<1e-4",
                          formatC(p_global_LRT, format="e", digits=2)),
    estimate     = round(estimate, 3),
    SE           = round(SE, 3),
    t.ratio      = round(t.ratio, 3)
  ) %>%
  arrange(species, variable, contrast)

table_contrasts <- contrast_table_df %>%
  dplyr::select(
    species,
    variable,
    contrast,
    estimate,
    SE,
    df,
    t.ratio,
    p.value,
    p_global_LRT,
    best_model
  ) %>%
  gt() %>%
  tab_header(
    title = md("**Contrastes post-hoc (Tukey) entre sites — Modèles mixtes (REML)**")
  ) %>%
  cols_label(
    species      = "Espèce",
    variable     = "Variable",
    contrast     = "Contraste (site1 – site2)",
    estimate     = "Estimate",
    SE           = "SE",
    df           = "df",
    t.ratio      = "t-ratio",
    p.value      = "p (Tukey)",
    p_global_LRT = "p globale (LRT)",
    best_model   = "Modèle retenu"
  ) %>%
  tab_options(
    table.font.size = 14,
    column_labels.font.weight = "bold",
    heading.title.font.size = 18,
    data_row.padding = px(3),
    table.width = pct(100)
  ) %>%
  cols_align(
    align = "left",
    columns = c(species, variable, contrast, best_model)
  ) %>%
  cols_align(
    align = "right",
    columns = c(estimate, SE, df, t.ratio, p.value, p_global_LRT)
  ) %>%
  text_color(
    columns = p.value,
    rows = p.value != "N/A" & as.numeric(gsub("<1e-4", "0.00001", p.value)) < 0.05,
    color = "red"
  )
gtsave(
  table_contrasts,
  filename = file.path(diag_out, "model_tests", "TABLE_PAIRWISE_CONTRASTS.png")
)


#  BOXPLOTS PAR CATÉGORIE DE MODÈLE (site) --------------------------------


dir_site <- file.path(diag_out, "model_tests", "BOXPLOTS_SITE")
dir.create(dir_site, showWarnings = FALSE, recursive = TRUE)

model_map <- results %>%
  dplyr::select(species, variable, best_AICc_model)

for (varname in variables) {
  
  df_var <- df_all_species %>%
    filter(!is.na(.data[[varname]])) %>%
    apply_species_labels()
  
  sp_sel <- model_map %>%
    filter(variable == varname, best_AICc_model == "site") %>%
    pull(species)
  
  df_sel <- df_var %>% filter(species %in% species_labels[sp_sel])
  if (nrow(df_sel) == 0) next
  
  cld_df <- cld_final %>%
    filter(variable == varname,
           species %in% species_labels[sp_sel])
  
  # Max par espèce
  max_df <- df_sel %>%
    group_by(species) %>%
    summarise(y_top = max(.data[[varname]], na.rm = TRUE) * 1.05)
  
  cld_df <- cld_df %>%
    left_join(max_df, by = "species")
  
  p <- ggplot(df_sel, aes(x = site, y = .data[[varname]])) +
    geom_boxplot(fill = "grey85", color = "black", outlier.shape = NA) +
    geom_jitter(width = .15, size = 1.3, alpha = .6) +
    facet_wrap(~species, scales = "free_y") +
    geom_text(data = cld_df,
              aes(x = site, y = y_top, label = .group),
              vjust = -0.3, fontface = "bold") +
    theme_bw(base_size = 22) +
    theme(strip.text = element_text(face = "italic", size = 28),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 26),
          axis.text.y = element_text(size = 26)) +
    labs(title = paste("BOXPLOT — modèle SITE —", varname),
         x = "Site", y = varname)
  
  ggsave(file.path(dir_site, paste0("BOXPLOT_SITE_", varname, ".png")),
         p, width = 22, height = 14, dpi = 300)
}


# ======================================================================
# PARTIE 4 — FIGURES ONTOGENY / BOTH / FULL
# ======================================================================


# Directories des 3 catégories -------
dir_ont_plot  <- file.path(diag_out, "model_tests", "PLOTS_ONT")
dir_both_plot <- file.path(diag_out, "model_tests", "PLOTS_BOTH")
dir_full_plot <- file.path(diag_out, "model_tests", "PLOTS_FULL")

dir.create(dir_ont_plot,  recursive = TRUE, showWarnings = FALSE)
dir.create(dir_both_plot, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_full_plot, recursive = TRUE, showWarnings = FALSE)


# ======================================================================
# 1 — MODELE ONTOGENY (pente unique)
# ======================================================================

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


# ======================================================================
# 2 — MODELE BOTH (effets additifs : site + ont) → lignes parallèles
# ======================================================================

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


# ======================================================================
# 3 — MODELE FULL (interaction site × ont) → pentes différentes
# ======================================================================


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
