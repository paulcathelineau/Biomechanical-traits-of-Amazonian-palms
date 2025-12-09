# ======================================================================
# Auteur : Paul Cathelineau
# Date   : 29-10-2025
# Objet  : Préparation données + LMM intra-espèces (RAW uniquement) +
#          sélection de modèle + diagnostics + visualisation effets
#
# ======================================================================

# --- 1) LIBRAIRIES ----------------------------------------------------
libraries <- c(
  "glmmTMB", "DHARMa", "car", "sjPlot", "readr", "dplyr", "lmerTest",
  "emmeans", "multcomp", "multcompView", "ggplot2", "cowplot", "janitor",
  "readxl", "tidyr", "purrr", "MuMIn", "lattice", "gridExtra", "sjPlot"
)
invisible(lapply(libraries, library, character.only = TRUE))

# --- 2) DOSSIERS ------------------------------------------------------
base_dir  <- "E:/R/04082025_MAIN_QII/Data/"
out_dir   <- "E:/R/04082025_MAIN_QII/Out/"
diag_dir  <- file.path(base_dir, "intraspe_lmer_diagnostics")
diag_out  <- file.path(out_dir, "intraspe_lmer")
diag_model_dir <- file.path(diag_out, "diagnostics")

# Création des dossiers de sortie
dirs <- c(
  diag_dir,
  diag_out,
  file.path(diag_out, "distributions"),
  file.path(diag_out, "model_tests"),
  diag_model_dir
)
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

# --- 3) CHARGEMENT DES DONNEES BRUTES (RDS) ---------------------------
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

# --- 6) SPLIT PAR ESPECE (PLUS DE LOG / OUTLIERS) ---------------------
species_vec <- sort(unique(df$species))

list_df <- lapply(species_vec, function(sp) {
  df_sp <- df %>% dplyr::filter(species == sp)
  message(sp, ": ", nrow(df_sp), " lignes\n")
  df_sp
})
names(list_df) <- species_vec

# --- 7) VARIABLES POUR ANALYSES (RAW UNIQUEMENT) ----------------------
variables <- c("ultimate_tensile_strength", "young_modulus", "density", "maximal_deformation")

df_all_species <- bind_rows(list_df)

# --- 8) ANALYSE LMM ESPECE × VARIABLE + SELECTION AICc + DIAGNOSTICS ---
analyze_model <- function(df_sp, sp_name, varname) {
  
  # Variable présente ?
  if (!(varname %in% names(df_sp))) return(NULL)
  
  # Ajouter l'ontogénie propre et numérique
  df2 <- add_ont(df_sp, sp_name)
  
  # Pas assez de données
  if (nrow(df2) < 10) return(NULL)
  
  # --- Formules des modèles ---
  f_null     <- as.formula(paste0(varname, " ~ 1 + (1|base_id)"))
  f_ontogeny <- as.formula(paste0(varname, " ~ ont + (1|base_id)"))
  f_site     <- as.formula(paste0(varname, " ~ site + (1|base_id)"))
  f_full     <- as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
  
  # Fonction safe pour éviter les crash
  safe_lmer <- function(formula, data) {
    tryCatch(lmer(formula, data = data, REML = FALSE), error = function(e) NULL)
  }
  
  # Fit
  m_null_ML     <- safe_lmer(f_null,     df2)
  m_ontogeny_ML <- safe_lmer(f_ontogeny, df2)
  m_site_ML     <- safe_lmer(f_site,     df2)
  m_full_ML     <- safe_lmer(f_full,     df2)
  
  # Obligatoire : null + site + full doivent être valides
  if (is.null(m_null_ML) || is.null(m_site_ML) || is.null(m_full_ML)) return(NULL)
  
  # --- Sélection AICc ---
  mods <- list(
    null = m_null_ML, 
    ontogeny = m_ontogeny_ML, 
    site = m_site_ML, 
    full = m_full_ML
  )
  
  valid <- !vapply(mods, is.null, logical(1))
  aic_vec <- sapply(mods[valid], MuMIn::AICc)
  names(aic_vec) <- names(mods)[valid]
  
  best_name <- names(which.min(aic_vec))
  
  # delta AICc sécurisée
  delta_vec <- aic_vec - min(aic_vec)
  full_delta <- rep(NA_real_, length(mods))
  names(full_delta) <- names(mods)
  full_delta[names(delta_vec)] <- delta_vec
  
  # --- P-values ---
  p_site <- tryCatch({
    dd <- drop1(m_full_ML, test = "Chisq")
    if ("site" %in% rownames(dd)) {
      dd["site", ncol(dd)]
    } else {
      NA_real_
    }
  }, error = function(e) NA_real_)
  
  cat(varname, sp_name, p_site)
  
  p_ontogeny <- tryCatch({
    dd <- drop1(m_full_ML, test = "Chisq")
    if ("ont" %in% rownames(dd)) {
      dd["ont", ncol(dd)]
    } else {
      NA_real_
    }
  }, error = function(e) NA_real_)
  cat(varname, sp_name, p_ontogeny)
  
  p_base_id <- tryCatch({
    # modèle minimal pour tester base_id
    m_base <- lmer(as.formula(paste0(varname, " ~ 1 + (1|base_id)")),
                   df2, REML = TRUE)
    
    rr <- ranova(m_base)
    rn <- rownames(rr)
    
    # ligne du terme aléatoire
    rb <- grep("base_id", rn)
    
    if (length(rb) == 1) rr$`Pr(>Chisq)`[rb] else NA_real_
  }, error = function(e) NA_real_)
  cat(varname, sp_name, p_base_id)
  
  # --- Diagnostics DHARMa sur best model ---
  best_mod <- mods[[best_name]]
  
  if (!is.null(best_mod)) {
    set.seed(123)
    res_dh <- tryCatch(simulateResiduals(best_mod, n = 1000), error = function(e) NULL)
    
    if (!is.null(res_dh)) {
      # TXT summary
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
  
  # Résumé DHARMa propre (utile pour analyses)
  dh_res <- tibble(
    species = sp_name,
    variable = varname,
    best_model = best_name,
    n_sim = length(res_dh$simulatedResponse),
    KS_uniformity_p = tryCatch(testUniformity(res_dh)$p.value, error=function(e) NA),
    dispersion_p = tryCatch(testDispersion(res_dh)$p.value, error=function(e) NA),
    outliers_p = tryCatch(testOutliers(res_dh)$p.value, error=function(e) NA)
  )
  
  # append au fichier global
  dh_file <- file.path(diag_model_dir, "DHARMa_summary_ALL.csv")
  
  if (!file.exists(dh_file)) {
    write_csv(dh_res, dh_file)
  } else {
    write_csv(dh_res, dh_file, append=TRUE)
  }
  
  
  # --- Résultat résumé ---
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
    modeled = TRUE
  )
}


# --- 9) BOUCLE GLOBALE ESPECE × VARIABLE ------------------------------
results <- bind_rows(
  lapply(names(list_df), function(sp) {
    bind_rows(lapply(variables, function(v) analyze_model(list_df[[sp]], sp, v)))
  })
) %>% filter(!is.na(variable))

# --- 10) LABELS P-VALUE / N.S. ----------------------------------------
results_clean <- results %>%
  mutate(
    site_label      = ifelse(is.na(p_site)      | p_site      > 0.05, "N.S.", sci(p_site)),
    baseid_label    = ifelse(is.na(p_base_id)   | p_base_id   > 0.05, "N.S.", sci(p_base_id)),
    ontogeny_label  = ifelse(is.na(p_ontogeny)  | p_ontogeny  > 0.05, "N.S.", sci(p_ontogeny)),
    modeled = TRUE
  )

# --- 11) HEATMAP -------------------------------------------------------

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

# --- 12) SAUVEGARDE CSV ------------------------------------------------
write_csv(results_clean, file.path(file.path(diag_out, "model_tests"), "SUMMARY_pvalues_models.csv"))
message("📄 Table des p-values enregistrée dans SUMMARY_pvalues_models.csv")

# --- 13) VISUALISATION EN HEATMAP --------------------------------------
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
ggsave(file.path(file.path(diag_out, "model_tests"), "publi_style_effects_matrix.png"),
       p_grid, width = 20, height = 6, dpi = 300)

message("\n🎉 Script terminé : modèles + p-values + heatmaps + diagnostics DHARMa exportés.\n")

# ======================================================================
#   EFFETS FIXES ET ALEATOIRES POUR CHAQUE VARIABLE RAW
# ======================================================================
# Effets fixes ------------------------------------------------------------
for (sp_name in names(list_df)) {
  df_sp <- list_df[[sp_name]]
  df_sp <- add_ont(df_sp, sp_name)
  
  for (varname in variables) {
    if (!(varname %in% names(df_sp))) next
    
    formulas_fx <- list(
      ont     = as.formula(paste0(varname, " ~ ont + (1|base_id)")),
      site    = as.formula(paste0(varname, " ~ site + (1|base_id)")),
      full    = as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
    )
    
    for (fx in names(formulas_fx)) {
      m <- tryCatch(lmer(formulas_fx[[fx]], data = df_sp, REML = TRUE),
                    error = function(e) NULL)
      if (is.null(m)) next
      
      p <- plot_model(m, type="est", show.value=TRUE) +
        labs(title=paste("Effets fixes –", sp_name, "–", varname, "–", fx),
             y="Coefficient", x="Effet") +
        theme_bw()
      
      ggsave(
        file.path(diag_out, "model_tests",
                  paste0("fixed_effects_", sp_name, "_", varname, "_", fx, ".png")),
        p, width=5, height=8, dpi=300
      )
    }
  }
}

# Effets aléatoires -------------------------------------------------------
for (sp_name in names(list_df)) {
  df_sp <- list_df[[sp_name]]
  df_sp <- add_ont(df_sp, sp_name)
  
  for (varname in variables) {
    if (!(varname %in% names(df_sp))) next
    
    formula <- as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
    
    m <- tryCatch(lmer(formula, data = df_sp, REML = TRUE), error = function(e) NULL)
    if (is.null(m)) next
    
    p_re <- plot_model(m, type="re", show.values=TRUE, sort.est=TRUE) +
      labs(title=paste("Effets aléatoires –", sp_name, "–", varname),
           x="Effet aléatoire", y="base_id") +
      theme_bw()
    
    ggsave(
      file.path(diag_out, "model_tests",
                paste0("random_effects_", sp_name, "_", varname, ".png")),
      p_re, width=5, height=8, dpi=300
    )
  }
}

# ======================================================================
#   ANALYSE POST-HOC (Tukey) SUR SITE – VERSIONS CORRIGÉE POUR MODELES SÉLECTIONNÉS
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

posthoc_list <- list()
all_vars_posthoc <- variables   # RAW uniquement

# ======================================================================
#   PARTIE 1 : POST-HOC SUR LE MODÈLE SÉLECTIONNÉ (AICc)
# ======================================================================

for (i in seq_len(nrow(results_clean))) {
  
  sp_name  <- results_clean$species[i]
  varname  <- results_clean$variable[i]
  p_site   <- results_clean$p_site[i]
  best_mod <- results_clean$best_AICc_model[i]
  
  if (!(varname %in% all_vars_posthoc)) next
  
  # site non significatif -> pas de post-hoc
  if (is.na(p_site) || p_site > 0.05) next
  
  # modèle sélectionné ne contient pas l'effet site -> pas de post-hoc
  if (!(best_mod %in% c("site", "full"))) next
  
  df_sp <- list_df[[sp_name]]
  df_sp <- add_ont(df_sp, sp_name)
  
  # Formule selon modèle sélectionné
  f_use <- switch(
    best_mod,
    "site" = as.formula(paste0(varname, " ~ site + (1|base_id)")),
    "full" = as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
  )
  
  m <- tryCatch(lmer(f_use, df_sp, REML = FALSE), error = function(e) NULL)
  if (is.null(m)) next
  
  em <- tryCatch(emmeans(m, pairwise ~ site), error = function(e) NULL)
  if (is.null(em)) next
  
  ph <- summary(em$contrasts)
  if (nrow(ph) == 0) next
  
  ph$species    <- sp_name
  ph$variable   <- varname
  ph$best_model <- best_mod
  
  posthoc_list[[length(posthoc_list) + 1]] <- ph
  
  message("Post-hoc effectué pour ", sp_name, " – ", varname, 
          " (modèle sélectionné = ", best_mod, ")")
}

posthoc_results <- bind_rows(posthoc_list)
write_csv(posthoc_results,
          file.path(diag_out, "model_tests", "POSTHOC_SITE_ALLVARS.csv"))
message("\n📄 POSTHOC_SITE_ALLVARS.csv exporté.")

# ======================================================================
#   HEATMAP 1 : Effet SITE uniquement (modèles site ou full)
# ======================================================================

results_site_hm <- results_clean %>%
  filter(best_AICc_model %in% c("site", "full")) %>% 
  mutate(
    site_label_show = ifelse(is.na(p_site) | p_site > 0.05, "N.S.", sci(p_site)),
    sig = ifelse(is.na(p_site) | p_site > 0.05, "NS", "SIG")
  )

p_hm_site <- ggplot(results_site_hm,
                    aes(x = species, y = variable, fill = sig)) +
  geom_tile(color = "white") +
  geom_text(aes(label = site_label_show), fontface = "bold", size = 4) +
  scale_fill_manual(values = c("SIG" = "#2166AC", "NS" = "white")) +
  theme_classic(base_size = 16) +
  theme(
    axis.text.x = element_text(angle=45, hjust=1, face="bold"),
    axis.text.y = element_text(face="bold"),
    legend.position = "none"
  ) +
  labs(title="Heatmap — Effet du site (modèles site et full)",
       x="Espèce", y="Variable")

ggsave(
  file.path(diag_out, "model_tests", "HEATMAP_SITE_ONLY.png"),
  p_hm_site, width=10, height=5, dpi=300
)

# ======================================================================
#   HEATMAP 2 : Effet ONTOGENY uniquement (modèles ontogeny ou full)
# ======================================================================

results_ont_hm <- results_clean %>%
  filter(best_AICc_model %in% c("ontogeny", "full")) %>% 
  mutate(
    ont_label_show = ifelse(is.na(p_ontogeny) | p_ontogeny > 0.05, "N.S.", sci(p_ontogeny)),
    sig = ifelse(is.na(p_ontogeny) | p_ontogeny > 0.05, "NS", "SIG")
  )

p_hm_ont <- ggplot(results_ont_hm,
                   aes(x = species, y = variable, fill = sig)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ont_label_show), fontface = "bold", size = 4) +
  scale_fill_manual(values = c("SIG" = "#B2182B", "NS" = "white")) +
  theme_classic(base_size = 16) +
  theme(
    axis.text.x = element_text(angle=45, hjust=1, face="bold"),
    axis.text.y = element_text(face="bold"),
    legend.position = "none"
  ) +
  labs(title="Heatmap — Effet de l’ontogénie (modèles ontogeny et full)",
       x="Espèce", y="Variable")

ggsave(
  file.path(diag_out, "model_tests", "HEATMAP_ONT_ONLY.png"),
  p_hm_ont, width=10, height=5, dpi=300
)
# ======================================================================
#   HEATMAP 3 : Modèle AICc sélectionné (null / site / ontogeny / full)
# ======================================================================

model_colors <- c(
  "null" = "grey80",
  "site" = "#2166AC",
  "ontogeny" = "#B2182B",
  "full" = "#4DAF4A"
)

results_model_hm <- results_clean %>%
  mutate(
    best_AICc_model = factor(best_AICc_model,
                             levels=c("null","site","ontogeny","full"))
  )

p_hm_model <- ggplot(results_model_hm,
                     aes(x = species, y = variable, fill = best_AICc_model)) +
  geom_tile(color = "white") +
  geom_text(aes(label = as.character(best_AICc_model)),
            fontface="bold", size = 4) +
  scale_fill_manual(values=model_colors) +
  theme_classic(base_size = 16) +
  theme(
    axis.text.x = element_text(angle=45, hjust=1, face="bold"),
    axis.text.y = element_text(face="bold"),
    legend.position = "bottom"
  ) +
  labs(title="Heatmap — Modèle sélectionné (AICc)",
       x="Espèce", y="Variable", fill="Modèle")

ggsave(
  file.path(diag_out, "model_tests", "HEATMAP_SELECTED_MODEL.png"),
  p_hm_model, width=10, height=5, dpi=300
)

# ======================================================================
#   PARTIE 3 : LETTRES CLD BASÉES SUR LE MODÈLE SÉLECTIONNÉ
# ======================================================================

cld_all_vars <- list()

for (varname in variables) {
  
  df_var <- df_all_species %>%
    filter(!is.na(.data[[varname]])) %>%
    apply_species_labels()
  
  if (nrow(df_var)==0) next
  
  cld_list <- list()
  
  for (sp_name in unique(df_var$species)) {
    
    df_sp <- df_var %>% filter(species == sp_name)
    sp_code <- names(species_labels)[species_labels == sp_name]
    
    # Récupération du modèle sélectionné
    best_mod <- results_clean %>%
      filter(species == sp_code, variable == varname) %>%
      pull(best_AICc_model)
    
    if (!(best_mod %in% c("site", "full"))) next
    
    # Formule selon modèle sélectionné
    f_use <- if (best_mod == "site") {
      as.formula(paste0(varname, " ~ site + (1|base_id)"))
    } else {
      as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
    }
    
    m <- tryCatch(lmer(f_use, df_sp, REML = TRUE), error=function(e) NULL)
    if (is.null(m)) next
    
    em <- tryCatch(emmeans(m, ~ site), error=function(e) NULL)
    if (is.null(em)) next
    
    cld_df <- cld(em, Letters=letters)
    cld_df$species  <- sp_name
    cld_df$variable <- varname
    
    cld_list[[length(cld_list)+1]] <- cld_df
  }
  
  if (length(cld_list)==0) next
  
  cld_all_vars[[varname]] <- bind_rows(cld_list)
}

# Sauvegarde lettres CLD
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

# --- Données pour filtrage par modèle sélectionné ---
model_map <- results_clean %>%
  dplyr::select(species, variable, best_AICc_model)

# ============================================================================
#   1) BOXPLOTS — MODÈLE = "site"
# ============================================================================

for (varname in variables) {
  
  df_var <- df_all_species %>%
    filter(!is.na(.data[[varname]])) %>%
    apply_species_labels()
  
  if (nrow(df_var)==0) next
  
  # Espèces dont le modèle "site" a été sélectionné
  sp_sel <- model_map %>%
    filter(variable == varname, best_AICc_model == "site") %>%
    pull(species)
  
  df_sel <- df_var %>% filter(species %in% species_labels[sp_sel])
  if (nrow(df_sel)==0) next
  
  # Letters CLD (post-hoc site)
  cld_df <- cld_final %>%
    filter(variable == varname,
           species %in% species_labels[sp_sel])
  
  p <- ggplot(df_sel, aes(x = site, y = .data[[varname]])) +
    geom_boxplot(fill="grey85", color="black", outlier.shape=NA) +
    geom_jitter(width=.15, size=1.3, alpha=.6) +
    facet_wrap(~species, scales="free_y") +
    geom_text(data = cld_df,
              aes(x = site,
                  y = max(df_sel[[varname]], na.rm=TRUE),
                  label = .group),
              vjust = -0.4, fontface="bold") +
    theme_bw(base_size=16) +
    theme(strip.text = element_text(face="italic", size=18),
          axis.text.x = element_text(angle=45, hjust=1)) +
    labs(title=paste("BOXPLOT — modèle SITE —", varname),
         x="Site", y=varname)
  
  ggsave(file.path(dir_site, paste0("BOXPLOT_SITE_", varname, ".png")),
         p, width=22, height=14, dpi=300)
}

# ============================================================================
#   2) BOXPLOTS — MODÈLE = "ontogeny"
# ============================================================================

for (varname in variables) {
  
  df_var <- df_all_species %>%
    filter(!is.na(.data[[varname]])) %>%
    apply_species_labels()
  
  sp_sel <- model_map %>%
    filter(variable == varname, best_AICc_model == "ontogeny") %>%
    pull(species)
  
  df_sel <- df_var %>% filter(species %in% species_labels[sp_sel])
  if (nrow(df_sel)==0) next
  
  # Ici : pas de lettres CLD (site non modélisé)
  p <- ggplot(df_sel, aes(x = site, y = .data[[varname]])) +
    geom_boxplot(fill="grey85", color="black", outlier.shape=NA) +
    geom_jitter(width=.15, size=1.3, alpha=.6) +
    facet_wrap(~species, scales="free_y") +
    theme_bw(base_size=16) +
    theme(strip.text = element_text(face="italic", size=18),
          axis.text.x = element_text(angle=45, hjust=1)) +
    labs(title=paste("BOXPLOT — modèle ONTOGENY —", varname),
         subtitle="(site non inclus dans le modèle → pas de lettres CLD)",
         x="Site", y=varname)
  
  ggsave(file.path(dir_ont, paste0("BOXPLOT_ONT_", varname, ".png")),
         p, width=22, height=14, dpi=300)
}

# ============================================================================
#   3) BOXPLOTS — MODÈLE = "full" (site + ontogeny)
# ============================================================================

for (varname in variables) {
  
  df_var <- df_all_species %>%
    filter(!is.na(.data[[varname]])) %>%
    apply_species_labels()
  
  sp_sel <- model_map %>%
    filter(variable == varname, best_AICc_model == "full") %>%
    pull(species)
  
  df_sel <- df_var %>% filter(species %in% species_labels[sp_sel])
  if (nrow(df_sel)==0) next
  
  cld_df <- cld_final %>%
    filter(variable == varname,
           species %in% species_labels[sp_sel])
  
  p <- ggplot(df_sel, aes(x = site, y = .data[[varname]])) +
    geom_boxplot(fill="grey85", color="black", outlier.shape=NA) +
    geom_jitter(width=.15, size=1.3, alpha=.6) +
    facet_wrap(~species, scales="free_y") +
    geom_text(data = cld_df,
              aes(x = site,
                  y = max(df_sel[[varname]], na.rm=TRUE),
                  label = .group),
              vjust = -0.4, fontface="bold") +
    theme_bw(base_size=16) +
    theme(strip.text = element_text(face="italic", size=18),
          axis.text.x = element_text(angle=45, hjust=1)) +
    labs(title=paste("BOXPLOT — modèle FULL —", varname),
         x="Site", y=varname)
  
  ggsave(file.path(dir_full, paste0("BOXPLOT_FULL_", varname, ".png")),
         p, width=22, height=14, dpi=300)
}

message("\n🎉 BOXPLOTS séparés par type de modèle générés avec succès.\n")
