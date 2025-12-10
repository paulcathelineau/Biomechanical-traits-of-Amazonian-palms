# ======================================================================
# Auteur : Paul Cathelineau
# Objet  : LMM intra-espèces (RAW)
#          + sélection de modèle AICc
#          + R2 Nakagawa
#          + diagnostics DHARMa
#          + heatmaps p-values
#          + CLD + boxplots par modèle
# ======================================================================

# --- 1) LIBRAIRIES ----------------------------------------------------
libraries <- c(
  "glmmTMB", "DHARMa", "car", "sjPlot", "readr", "dplyr", "lmerTest",
  "emmeans", "multcomp", "multcompView", "ggplot2", "cowplot", "janitor",
  "readxl", "tidyr", "purrr", "MuMIn", "lattice", "gridExtra",
  "sjPlot", "performance", "tibble", "gt", "scales"   # performance pour R2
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
df <- obj$df_global
str(df, max.level = 1)

# --- 5) FONCTIONS UTILITAIRES -----------------------------------------
sci <- function(x) ifelse(is.na(x), NA_character_, formatC(x, format = "e", digits = 2))

add_ont <- function(df_sp, sp_name) {
  if (sp_name == "paramaca") {
    df_sp %>%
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

# --- 6) SPLIT PAR ESPECE ----------------------------------------------
species_vec <- sort(unique(df$species))
list_df <- lapply(species_vec, function(sp) {
  df_sp <- df %>% dplyr::filter(species == sp)
  message(sp, ": ", nrow(df_sp), " lignes\n")
  df_sp
})
names(list_df) <- species_vec

# --- 7) VARIABLES RAW -------------------------------------------------
variables <- c("ultimate_tensile_strength", "young_modulus", "density", "maximal_deformation")
df_all_species <- bind_rows(list_df)

# --- FONCTIONS SAFE ---------------------------------------------------
safe_lmer <- function(formula, data, REML = FALSE, contrasts = NULL) {
  tryCatch(lmer(formula, data = data, REML = REML, contrasts = contrasts),
           error = function(e) NULL)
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

# ======================================================================
#   8) ANALYSE LMM + AICc + R² + DIAGNOSTICS
# ======================================================================
analyze_model <- function(df_sp, sp_name, varname) {
  
  if (!(varname %in% names(df_sp))) return(NULL)
  
  df2 <- add_ont(df_sp, sp_name)
  if (nrow(df2) < 10) return(NULL)
  
  # --- Formules des modèles ---
  f_null     <- as.formula(paste0(varname, " ~ 1 + (1|base_id)"))
  f_ontogeny <- as.formula(paste0(varname, " ~ ont + (1|base_id)"))
  f_site     <- as.formula(paste0(varname, " ~ site + (1|base_id)"))
  f_full     <- as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
  
  # --- Fit ML pour AICc ----------------------------------------
  m_null_ML     <- safe_lmer(f_null,     df2, REML = FALSE)
  m_ontogeny_ML <- safe_lmer(f_ontogeny, df2, REML = FALSE)
  m_site_ML     <- safe_lmer(f_site,     df2, REML = FALSE)
  m_full_ML     <- safe_lmer(f_full,     df2, REML = FALSE)
  
  if (is.null(m_null_ML) || is.null(m_site_ML) || is.null(m_full_ML)) return(NULL)
  
  mods <- list(
    null     = m_null_ML,
    ontogeny = m_ontogeny_ML,
    site     = m_site_ML,
    full     = m_full_ML
  )
  
  valid <- !vapply(mods, is.null, logical(1))
  aic_vec <- sapply(mods[valid], MuMIn::AICc)
  names(aic_vec) <- names(mods)[valid]
  
  best_name <- names(which.min(aic_vec))
  delta_vec <- aic_vec - min(aic_vec)
  
  # --- P-values via modèle full --------------------------------
  p_site <- tryCatch({
    dd <- drop1(m_full_ML, test = "Chisq")
    if ("site" %in% rownames(dd)) dd["site", ncol(dd)] else NA_real_
  }, error = function(e) NA_real_)
  
  p_ontogeny <- tryCatch({
    dd <- drop1(m_full_ML, test = "Chisq")
    if ("ont" %in% rownames(dd)) dd["ont", ncol(dd)] else NA_real_
  }, error = function(e) NA_real_)
  
  p_base_id <- tryCatch({
    m_base <- lmer(as.formula(paste0(varname, " ~ 1 + (1|base_id)")), df2, REML = TRUE)
    rr <- ranova(m_base)
    rn <- rownames(rr)
    rb <- grep("base_id", rn)
    if (length(rb) == 1) rr$`Pr(>Chisq)`[rb] else NA_real_
  }, error = function(e) NA_real_)
  
  cat(varname, sp_name, p_site, p_ontogeny, p_base_id, "\n")
  
  # --- R² UNIQUEMENT POUR LE MEILLEUR MODELE -------------------
  best_mod <- mods[[best_name]]
  
  r2_best <- if (!is.null(best_mod)) safe_r2(best_mod) else 
    c(R2_marginal = NA_real_, R2_conditional = NA_real_)
  
  R2m_best <- r2_best["R2_marginal"]
  R2c_best <- r2_best["R2_conditional"]
  
  # --- Diagnostics DHARMa sur best model -----------------------
  res_dh <- NULL
  if (!is.null(best_mod)) {
    set.seed(123)
    res_dh <- tryCatch(simulateResiduals(best_mod, n = 1000), error = function(e) NULL)
    
    if (!is.null(res_dh)) {
      diag_txt <- capture.output({
        cat("Diagnostics DHARMa pour", sp_name, "-", varname,
            "| modèle sélectionné (AICc) :", best_name, "\n\n")
        print(summary(best_mod))
        cat("\n--- Tests DHARMa ---\n")
        print(testDispersion(res_dh))
        print(testUniformity(res_dh))
        print(testResiduals(res_dh))
      })
      
      out_txt <- file.path(diag_model_dir,
                           paste0("DHARMa_", sp_name, "_", varname, "_", best_name, ".txt"))
      writeLines(diag_txt, out_txt)
    }
  }
  
  # --- Résumé DHARMa global ------------------------------------
  if (!is.null(res_dh)) {
    dh_res <- tibble(
      species = sp_name,
      variable = varname,
      best_model = best_name,
      n_sim = length(res_dh$simulatedResponse),
      KS_uniformity_p = tryCatch(testUniformity(res_dh)$p.value, error = function(e) NA),
      dispersion_p    = tryCatch(testDispersion(res_dh)$p.value,  error = function(e) NA),
      outliers_p      = tryCatch(testOutliers(res_dh)$p.value,    error = function(e) NA)
    )
    
    dh_file <- file.path(diag_model_dir, "DHARMa_summary_ALL.csv")
    if (!file.exists(dh_file)) {
      write_csv(dh_res, dh_file)
    } else {
      write_csv(dh_res, dh_file, append = TRUE)
    }
  }
  
  # --- Summary avec contr.sum pour le modèle full --------------------
  m_full_sum <- safe_lmer(f_full, df2, REML = TRUE,
                          contrasts = list(site = contr.sum))
  if (!is.null(m_full_sum)) {
    coef_txt <- capture.output(summary(m_full_sum))
    writeLines(
      coef_txt,
      file.path(diag_model_dir,
                paste0("COEFS_sumcontr_", sp_name, "_", varname, "_full.txt"))
    )
  }
  
  # --- Résultat résumé pour cette espèce × variable -------------------
  tibble(
    species = sp_name,
    variable = varname,
    p_site = p_site,
    p_ontogeny = p_ontogeny,
    p_base_id = p_base_id,
    AICc_null = aic_vec["null"],
    AICc_ontogeny = aic_vec["ontogeny"],
    AICc_site = aic_vec["site"],
    AICc_full = aic_vec["full"],
    delta_null = delta_vec["null"],
    delta_ontogeny = delta_vec["ontogeny"],
    delta_site = delta_vec["site"],
    delta_full = delta_vec["full"],
    best_AICc_model = best_name,
    modeled = TRUE,
    # --- R² du meilleur modèle ---
    R2m_best = R2m_best,
    R2c_best = R2c_best
  )
}


# --- 9) BOUCLE GLOBALE ESPECE × VARIABLE ------------------------------
results <- bind_rows(
  lapply(names(list_df), function(sp) {
    bind_rows(lapply(variables, function(v) analyze_model(list_df[[sp]], sp, v)))
  })
) %>% filter(!is.na(variable))

# ======================================================================
#   10) P-VALUES + MATRICE HEATMAP
# ======================================================================
results_clean <- results %>%
  mutate(
    site_label      = ifelse(is.na(p_site)      | p_site      > 0.05, "N.S.", sci(p_site)),
    baseid_label    = ifelse(is.na(p_base_id)   | p_base_id   > 0.05, "N.S.", sci(p_base_id)),
    ontogeny_label  = ifelse(is.na(p_ontogeny)  | p_ontogeny  > 0.05, "N.S.", sci(p_ontogeny)),
    modeled = TRUE
  )

heatmap_vars <- variables
all_species <- sort(unique(results_clean$species))
heatmap_grid <- expand.grid(species = all_species, variable = heatmap_vars, stringsAsFactors = FALSE)

results_heatmap <- heatmap_grid %>%
  left_join(results_clean, by = c("species", "variable")) %>%
  mutate(
    modeled = ifelse(is.na(modeled), FALSE, TRUE),
    species = factor(species, levels = all_species),
    variable = factor(variable, levels = heatmap_vars)
  )

# Sauvegardes principales ----------------------------------------------
write_csv(results_clean,
          file.path(diag_out, "model_tests", "SUMMARY_pvalues_models.csv"))

write_csv(results_clean %>% 
            dplyr::select(species, variable, best_AICc_model,
                          starts_with("R2")),
          file.path(diag_out, "model_tests", "SUMMARY_R2_MODELS.csv"))

message("📄 Tables p-values et R2 par modèle enregistrées.")

# === TABLEAU DES R2 DU MEILLEUR MODELE ===
df_tab <- results_clean %>%
  dplyr::select(species, variable, best_AICc_model, R2m_best, R2c_best) %>%
  arrange(species, variable)

table_R2 <- df_tab %>%
  mutate(
    R2m_best = round(R2m_best, 3),
    R2c_best = round(R2c_best, 3)
  ) %>%
  gt() %>%
  tab_header(
    title = md("**R² marginal & conditionnel — meilleur modèle AICc**")
  ) %>%
  cols_label(
    species = "Espèce",
    variable = "Variable",
    best_AICc_model = "Modèle retenu",
    R2m_best = "R² marginal",
    R2c_best = "R² conditionnel"
  ) %>%
  data_color(
    columns = c(R2m_best, R2c_best),
    colors = col_numeric(c("white", "#2166AC"), domain = c(0, 1))
  ) %>%
  tab_options(
    table.font.size = 14,
    column_labels.font.weight = "bold",
    heading.title.font.size = 18
  )

gtsave(
  table_R2,
  filename = file.path(diag_out, "model_tests", "TABLE_R2_BESTMODELS.png")
)
# --- 13) HEATMAP P-VALUES ---------------------------------------------
plot_p_matrix <- function(df, value_col, title_suffix) {
  df_plot <- df %>%
    mutate(
      effect_value = case_when(
        !modeled ~ NA_character_,
        is.na(.data[[value_col]]) ~ "N.S.",
        TRUE ~ as.character(.data[[value_col]])
      ),
      sig = case_when(
        !modeled ~ "NA",
        effect_value == "N.S." ~ "NS",
        TRUE ~ "SIG"
      )
    )
  
  ggplot(df_plot, aes(x = species, y = variable, fill = sig)) +
    geom_tile(color = "white") +
    geom_text(aes(label = ifelse(sig == "NA", "", effect_value), color = sig),
              size = 3.5, fontface = "bold", na.rm = TRUE) +
    scale_fill_manual(values = c("NS" = "white", "SIG" = "#2166ac", "NA" = "grey90"), drop = FALSE) +
    scale_color_manual(values = c("NS" = "black", "SIG" = "white", "NA" = "black"), guide = "none") +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
      axis.text.y = element_text(face = "bold"),
      axis.title = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = 18),
      legend.position = "none"
    ) +
    labs(title = paste("Effet", title_suffix, "par espèce et variable"), x = "Espèce", y = "Variable")
}

p_site_n  <- plot_p_matrix(results_heatmap, "site_label",      "du site")
p_base_n  <- plot_p_matrix(results_heatmap, "baseid_label",    "de l’effet base_id")
p_cov_n   <- plot_p_matrix(results_heatmap, "ontogeny_label",  "de l’ontogénie")

p_grid <- cowplot::plot_grid(p_site_n, p_base_n, p_cov_n, ncol = 3, rel_widths = c(1, 1, 1))
ggsave(file.path(diag_out, "model_tests", "publi_style_effects_matrix.png"),
       p_grid, width = 20, height = 6, dpi = 300)

message("\n🎉 Heatmaps p-values exportés.\n")

# ======================================================================
#   PARTIE 3 : LETTRES CLD BASÉES SUR LE MODÈLE SÉLECTIONNÉ
# ======================================================================

species_labels <- c(
  "sciophilum" = "Astrocaryum sciophilum",
  "paramaca"   = "Astrocaryum paramaca",
  "oleracea"   = "Euterpe oleracea",
  "bacaba"     = "Oenocarpus bacaba",
  "bataua"     = "Oenocarpus bataua"
)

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

cld_all_vars <- list()

for (varname in variables) {
  
  df_var <- df_all_species %>%
    filter(!is.na(.data[[varname]])) %>%
    apply_species_labels()
  
  if (nrow(df_var) == 0) next
  
  cld_list <- list()
  
  for (sp_name in unique(df_var$species)) {
    
    df_sp <- df_var %>% filter(species == sp_name)
    sp_code <- names(species_labels)[species_labels == sp_name]
    
    best_mod <- results_clean %>%
      filter(species == sp_code, variable == varname) %>%
      pull(best_AICc_model)
    
    if (!(best_mod %in% c("site", "full"))) next
    
    f_use <- if (best_mod == "site") {
      as.formula(paste0(varname, " ~ site + (1|base_id)"))
    } else {
      as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
    }
    
    m <- tryCatch(lmer(f_use, df_sp, REML = TRUE), error = function(e) NULL)
    if (is.null(m)) next
    
    em <- tryCatch(emmeans(m, ~ site), error = function(e) NULL)
    if (is.null(em)) next
    
    cld_df <- cld(em, Letters = letters)
    cld_df$species  <- sp_name
    cld_df$variable <- varname
    
    cld_list[[length(cld_list) + 1]] <- cld_df
  }
  
  if (length(cld_list) == 0) next
  
  cld_all_vars[[varname]] <- bind_rows(cld_list)
}

cld_final <- bind_rows(cld_all_vars)
write_csv(cld_final, 
          file.path(diag_out, "model_tests", "CLD_ALLVARS.csv"))

message("\n📄 Lettres CLD enregistrées.\n")

# ============================================================================
#   BOXPLOTS PAR CATÉGORIE DE MODÈLE (site / ontogeny / full)
# ============================================================================

dir_site <- file.path(diag_out, "model_tests", "BOXPLOTS_SITE")
dir_ont  <- file.path(diag_out, "model_tests", "BOXPLOTS_ONT")
dir_full <- file.path(diag_out, "model_tests", "BOXPLOTS_FULL")

dir.create(dir_site, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_ont,  showWarnings = FALSE, recursive = TRUE)
dir.create(dir_full, showWarnings = FALSE, recursive = TRUE)

model_map <- results_clean %>%
  dplyr::select(species, variable, best_AICc_model)

# -------- 1) BOXPLOTS — MODÈLE = "site" --------------------------------
for (varname in variables) {
  
  df_var <- df_all_species %>%
    filter(!is.na(.data[[varname]])) %>%
    apply_species_labels()
  
  if (nrow(df_var) == 0) next
  
  sp_sel <- model_map %>%
    filter(variable == varname, best_AICc_model == "site") %>%
    pull(species)
  
  df_sel <- df_var %>% filter(species %in% species_labels[sp_sel])
  if (nrow(df_sel) == 0) next
  
  cld_df <- cld_final %>%
    filter(variable == varname,
           species %in% species_labels[sp_sel])
  
  p <- ggplot(df_sel, aes(x = site, y = .data[[varname]])) +
    geom_boxplot(fill = "grey85", color = "black", outlier.shape = NA) +
    geom_jitter(width = .15, size = 1.3, alpha = .6) +
    facet_wrap(~species, scales = "free_y") +
    geom_text(data = cld_df,
              aes(x = site,
                  y = max(df_sel[[varname]], na.rm = TRUE),
                  label = .group),
              vjust = -0.4, fontface = "bold") +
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
#   FIGURES ONTOGENY : young_modulus ~ ont  (coloration par site)
# ======================================================================

dir_ont_plot <- file.path(diag_out, "model_tests", "PLOTS_ONT")
dir.create(dir_ont_plot, showWarnings = FALSE, recursive = TRUE)

for (varname in variables) {
  
  # on ne trace que pour les modèles ontogeny
  sp_sel <- model_map %>%
    filter(variable == varname, best_AICc_model == "ontogeny") %>%
    pull(species)
  
  if (length(sp_sel) == 0) next
  
  df_var <- df_all_species %>%
    filter(!is.na(.data[[varname]]),
           species %in% sp_sel) %>%
    apply_species_labels()
  
  # ajout covariate ontogeny
  df_var <- df_var %>%
    group_by(species) %>%
    mutate(ont = if_else(
      species == "Astrocaryum paramaca",
      as.numeric(if_else(length_of_the_longest_rachis_m == "NAP", "0",
                         as.character(length_of_the_longest_rachis_m))),
      as.numeric(if_else(height == "NAP", "0", as.character(height)))
    )) %>%
    ungroup()
  
  p <- ggplot(df_var, aes(x = ont, y = .data[[varname]], color = site)) +
    geom_point(alpha = .7, size = 3) +
    geom_smooth(method = "lm", se = TRUE) +
    facet_wrap(~ species, scales = "free") +
    theme_bw(base_size = 28) +
    scale_color_brewer(palette = "Dark2") +
    labs(
      title = paste("Relation ontogeny —", varname),
      subtitle = "Modèle retenu = ontogeny (AICc)",
      x = "Ontogénie (hauteur ou longueur du rachis)",
      y = varname,
      color = "Site"
    )
  
  ggsave(
    file.path(dir_ont_plot, paste0("PLOT_ONT_", varname, ".png")),
    p, width = 22, height = 14, dpi = 300
  )
}

# ======================================================================
#   FIGURES FULL : Y ~ ont (couleur = site, regression par site)
# ======================================================================

dir_full_plot <- file.path(diag_out, "model_tests", "PLOTS_FULL")
dir.create(dir_full_plot, showWarnings = FALSE, recursive = TRUE)

for (varname in variables) {
  
  # uniquement les modèles retenus = full
  sp_sel <- model_map %>%
    filter(variable == varname, best_AICc_model == "full") %>%
    pull(species)
  
  if (length(sp_sel) == 0) next
  
  df_var <- df_all_species %>%
    filter(!is.na(.data[[varname]]),
           species %in% sp_sel) %>%
    apply_species_labels()
  
  # ajout de l’ontogeny
  df_var <- df_var %>%
    group_by(species) %>%
    mutate(ont = if_else(
      species == "Astrocaryum paramaca",
      as.numeric(if_else(length_of_the_longest_rachis_m == "NAP", "0",
                         as.character(length_of_the_longest_rachis_m))),
      as.numeric(if_else(height == "NAP", "0", as.character(height)))
    )) %>%
    ungroup()
  
  p <- ggplot(df_var, aes(x = ont, y = .data[[varname]], color = site)) +
    geom_point(alpha = .7, size = 3) +
    geom_smooth(method = "lm", se = TRUE) +
    facet_wrap(~ species, scales = "free") +
    theme_bw(base_size = 28) +
    scale_color_brewer(palette = "Dark2") +
    labs(
      title = paste("Relation ontogeny + effet site —", varname),
      subtitle = "Modèle retenu = FULL (site + ontogeny)",
      x = "Ontogénie (hauteur ou longueur du rachis)",
      y = varname,
      color = "Site"
    )
  
  ggsave(
    file.path(dir_full_plot, paste0("PLOT_FULL_", varname, ".png")),
    p, width = 22, height = 14, dpi = 300
  )
}



message("\n🎉 BOXPLOTS séparés par type de modèle générés avec succès.\n")

library(ggeffects)
pred <- ggpredict(model_full, terms = c("ont", "site"))
plot(pred)
