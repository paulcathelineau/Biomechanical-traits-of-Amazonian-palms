# ======================================================================
# Auteur : Paul Cathelineau
# Date   : 29-10-2025
# Objet  : Préparation données + LMM intra-espèces + visualisation effets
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

# Création des dossiers de sortie
dirs <- c(diag_dir, diag_out,
          file.path(diag_out, "distributions"),
          file.path(diag_out, "distributions_log"),
          file.path(diag_out, "model_tests"))
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

# --- 3) CHARGEMENT DES DONNEES BRUTES (RDS) ---------------------------
obj <- readRDS(file.path(diag_dir, "data_intraspe_clean.rds"))
df <- obj$df_global
str(df, max.level = 1)

# # --- 4) CORRECTION DE height (NAP -> 0, puis numérique) ---------------
# assign_stage <- function(species, height, rachis = NA) {
#   case_when(
#     # --- Sciophilum ---
#     species == "sciophilum" & height == 0           ~ "juvenile",
#     species == "sciophilum" & height <= 2           ~ "subadult",
#     species == "sciophilum" & height >  2           ~ "adult",
#     
#     # --- Paramaca (rachis) ---
#     species == "paramaca" & rachis <  3             ~ "juvenile",
#     species == "paramaca" & rachis <= 5.5           ~ "subadult",
#     species == "paramaca" & rachis >  5.5           ~ "adult",
#     
#     # --- Oleracea ---
#     species == "oleracea" & height < 12             ~ "juvenile",
#     species == "oleracea" & height <= 22            ~ "subadult",
#     species == "oleracea" & height >  22            ~ "adult",
#     
#     # --- Bataua ---
#     species == "bataua" & height <= 1               ~ "juvenile",
#     species == "bataua" & height <= 10              ~ "subadult",
#     species == "bataua" & height >  10              ~ "adult",
#     
#     # --- Bacaba ---
#     species == "bacaba" & height == 0               ~ "juvenile",
#     species == "bacaba" & height < 10               ~ "subadult",
#     species == "bacaba" & height >= 10              ~ "adult",
#     
#     TRUE ~ NA_character_
#   )
# }

# --- 5) FONCTIONS UTILITAIRES -----------------------------------------
safe_log <- function(x) ifelse(is.na(x), NA, ifelse(x > 0, log(x), NA))
sci <- function(x) ifelse(is.na(x), NA_character_, formatC(x, format = "e", digits = 2))

# # --- 6) REGLES PAR ESPECE ---------------------------------------------
# rules <- list(
#   sciophilum = list(log = c("ultimate_tensile_strength", "young_modulus", "density"), outliers = NULL),
#   paramaca   = list(log = NULL, outliers = c("density", "ultimate_tensile_strength")),
#   oleracea   = list(log = c("ultimate_tensile_strength", "young_modulus"), outliers = c("density")),
#   bacaba     = list(log = c("ultimate_tensile_strength", "young_modulus", "density"), outliers = c("young_modulus")),
#   bataua     = list(log = c("ultimate_tensile_strength", "young_modulus", "density"), outliers = NULL)
# )
# 
# # --- 7) FONCTION apply_rules : LOG + OUTLIERS --------------------------
# apply_rules <- function(df_sp, sp_name) {
#   r <- rules[[sp_name]]
#   original_n <- nrow(df_sp)
#   
#   # LOG TRANSFORM
#   if (!is.null(r$log)) {
#     for (v in r$log) {
#       if (v %in% names(df_sp) && v != "maximal_deformation") {
#         new_name <- paste0(v, "_log")
#         df_sp[[new_name]] <- safe_log(df_sp[[v]])
#       }
#     }
#   }
#   
#   # OUTLIERS
#   if (!is.null(r$outliers)) {
#     for (v in r$outliers) {
#       if (v %in% names(df_sp)) {
#         before <- nrow(df_sp)
#         q <- quantile(df_sp[[v]], c(0.25, 0.75), na.rm = TRUE)
#         iqr <- q[2] - q[1]
#         low <- q[1] - 1.5 * iqr
#         high <- q[2] + 1.5 * iqr
#         
#         df_sp <- df_sp %>%
#           filter(.data[[v]] >= low, .data[[v]] <= high)
#         
#         after <- nrow(df_sp)
#         removed <- before - after
#         message("🔎 Espèce: ", sp_name, "| Variable outlier: ", v, "| Retirés: ", removed, " lignes")
#       }
#     }
#   }
#   
#   message("➡️ Total ", sp_name, ": ", original_n - nrow(df_sp), " outliers retirés au total\n")
#   df_sp
# }

# --- 8) SPLIT PAR ESPECE + APPLICATION DES REGLES ----------------------
list_df <- lapply(names(rules), function(sp) {
  df_sp <- df %>% filter(species == sp) %>% apply_rules(sp)
  message(sp, ": ", nrow(df_sp), " lignes\n")
  return(df_sp)
})
names(list_df) <- names(rules)

# --- 9) VARIABLES POUR ANALYSES (raw + log) ----------------------------
df_all_species <- bind_rows(list_df)
base_vars <- c("ultimate_tensile_strength", "young_modulus", "density", "maximal_deformation")
log_vars <- paste0(base_vars[base_vars != "maximal_deformation"], "_log")
all_vars <- c(base_vars, log_vars)

# --- 10) ANALYSE LMM ESPECE × VARIABLE --------------------------------
analyze_model <- function(df_sp, sp_name, varname) {
  if (!(varname %in% names(df_sp))) return(NULL)

  
  # 1) Choix de la covariable (ontogeny)
  if (sp_name == "paramaca") {
    if (!"length_of_the_longest_rachis_m" %in% names(df_sp)) return(NULL)
    df2 <- df_sp %>%
      mutate(
        ont     = length_of_the_longest_rachis_m
      )
  } else {
    if (!"height" %in% names(df_sp)) return(NULL)
    df2 <- df_sp %>%
      mutate(
        ont     = height
      )
  }
  
  if (nrow(df2) < 10) return(NULL)

  
  # --- Formules des modèles ---
  f_null     <- as.formula(paste0(varname, " ~ 1 + (1|base_id)"))
  f_ontogeny <- as.formula(paste0(varname, " ~ ont + (1|base_id)"))
  f_site     <- as.formula(paste0(varname, " ~ site + (1|base_id)"))
  f_full     <- as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
  
  # --- Fit ML ---
  safe_lmer <- function(formula, data) {
    tryCatch(lmer(formula, data = data, REML = FALSE), error = function(e) NULL)
  }
  
  m_null_ML     <- safe_lmer(f_null,     df2)
  m_ontogeny_ML <- safe_lmer(f_ontogeny, df2)
  m_site_ML     <- safe_lmer(f_site,     df2)
  m_full_ML     <- safe_lmer(f_full,     df2)
  
  if (is.null(m_null_ML) || is.null(m_site_ML) || is.null(m_full_ML)) return(NULL)
  
  # --- AICc ---
  mods <- list(null = m_null_ML, ontogeny = m_ontogeny_ML, site = m_site_ML, full = m_full_ML)
  valid <- !vapply(mods, is.null, logical(1))
  aic_vec <- sapply(mods[valid], MuMIn::AICc, simplify = TRUE)
  names(aic_vec) <- names(mods)[valid]
  best_name <- if (length(aic_vec) > 0) names(which.min(aic_vec)) else NA_character_
  delta_vec <- if (length(aic_vec) > 0) aic_vec - min(aic_vec) else rep(NA_real_, length(mods))
  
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
  
  
  # --- Résultat ---
  tibble(
    species = sp_name,
    variable = varname,
    p_site = p_site,
    p_base_id = p_base_id,
    p_ontogeny = p_ontogeny,
    AICc_null = ifelse("null" %in% names(aic_vec), aic_vec["null"], NA_real_),
    AICc_ontogeny = ifelse("ontogeny" %in% names(aic_vec), aic_vec["ontogeny"], NA_real_),
    AICc_site = ifelse("site" %in% names(aic_vec), aic_vec["site"], NA_real_),
    AICc_full = ifelse("full" %in% names(aic_vec), aic_vec["full"], NA_real_),
    delta_null = ifelse("null" %in% names(delta_vec), delta_vec["null"], NA_real_),
    delta_ontogeny = ifelse("ontogeny" %in% names(delta_vec), delta_vec["ontogeny"], NA_real_),
    delta_site = ifelse("site" %in% names(delta_vec), delta_vec["site"], NA_real_),
    delta_full = ifelse("full" %in% names(delta_vec), delta_vec["full"], NA_real_),
    best_AICc_model = best_name,
    modeled = TRUE
  )
}


# --- 11) BOUCLE GLOBALE ESPECE × VARIABLE ------------------------------
results <- bind_rows(
  lapply(names(list_df), function(sp) {
    bind_rows(lapply(all_vars, function(v) analyze_model(list_df[[sp]], sp, v)))
  })
) %>% filter(!is.na(variable))

# --- 12) LABELS P-VALUE / N.S. -----------------------------------------
results_clean <- results %>%
  mutate(
    site_label      = ifelse(is.na(p_site)      | p_site      > 0.05, "N.S.", sci(p_site)),
    baseid_label    = ifelse(is.na(p_base_id)   | p_base_id   > 0.05, "N.S.", sci(p_base_id)),
    ontogeny_label  = ifelse(is.na(p_ontogeny)  | p_ontogeny  > 0.05, "N.S.", sci(p_ontogeny)),
    modeled = TRUE
  )

# --- 13) HEATMAP -------------------------------------------------------
heatmap_vars <- as.vector(rbind(base_vars, paste0(base_vars, "_log")))
all_species <- sort(unique(results_clean$species))
heatmap_grid <- expand.grid(species = all_species, variable = heatmap_vars, stringsAsFactors = FALSE)

results_heatmap <- heatmap_grid %>%
  left_join(results_clean, by = c("species", "variable")) %>%
  mutate(
    modeled = ifelse(is.na(modeled), FALSE, TRUE),
    species = factor(species, levels = all_species),
    variable = factor(variable, levels = heatmap_vars)
  )

# --- 14) SAUVEGARDE CSV -------------------------------------------------
write_csv(results_clean, file.path(file.path(diag_out, "model_tests"), "SUMMARY_pvalues_models.csv"))
message("📄 Table des p-values enregistrée dans SUMMARY_pvalues_models.csv")

# --- 15) VISUALISATION EN HEATMAP --------------------------------------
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

p_grid <- plot_grid(p_site_n, p_base_n, p_cov_n, ncol = 3, rel_widths = c(1, 1, 1))
ggsave(file.path(file.path(diag_out, "model_tests"), "publi_style_effects_matrix.png"),
       p_grid, width = 20, height = 6, dpi = 300)

message("\n🎉 Script terminé : distributions + modèles + p-values + heatmaps exportés.\n")

# Effets fixes et aléatoires ----------------------------------------------

variables <- c("ultimate_tensile_strength", "young_modulus", "density", "maximal_deformation")

for (sp_name in names(list_df)) {
  df_sp <- list_df[[sp_name]]
  
  # Renommage pour paramaca
  if (sp_name == "paramaca" && "length_of_the_longest_rachis_m" %in% names(df_sp)) {
    df_sp <- df_sp %>% mutate(L = length_of_the_longest_rachis_m)
  } else {
    df_sp <- df_sp %>% mutate(H = height)
    
  }
  
  for (varname in variables) {
    if (!(varname %in% names(df_sp))) next
    
    # Formule du modèle
    if (sp_name == "paramaca") {
      formula <- as.formula(paste0(varname, " ~ L + (1|base_id)"))
    } else {
      formula <- as.formula(paste0(varname, " ~ H + (1|base_id)"))
    }
    
    # Modèle
    m <- tryCatch(lmer(formula, data = df_sp, REML = FALSE), error = function(e) NULL)
    if (is.null(m)) next
    
    # ---- PLOT AVEC plot_model() ----
    p_raw <- plot_model(
      m,
      type = "est",
      show.value =TRUE
    )
    
    # ---- MODIFICATION AXE Y ----
    p <- p_raw +
      labs(
        title = paste("Effets fixes –", sp_name, "–", varname),
        y = "Coefficient (valeur)"
      ) +
      theme_bw(base_size = 12) +
      theme(axis.text.y = element_text(size = 10))
    
    # ---- SAUVEGARDE ----
    ggsave(
      file.path(diag_out, "model_tests",
                paste0("fixed_effects_", sp_name, "_", varname, ".png")),
      p, width = 4, height = 8, dpi = 300
    )
    
    message("✅ Plot (valeurs numériques, ordre Y fixé) – ", sp_name, " – ", varname)
  }
}

# ---- BOUCLE EFFETS ALEATOIRES (base_id) ----
for (sp_name in names(list_df)) {
  df_sp <- list_df[[sp_name]]
  
  # Renommage
  if (sp_name == "paramaca" && "length_of_the_longest_rachis_m" %in% names(df_sp)) {
    df_sp <- df_sp %>% mutate(L = length_of_the_longest_rachis_m)
  } else {
    df_sp <- df_sp %>% mutate(H = height)
  }
  
  for (varname in variables) {
    if (!(varname %in% names(df_sp))) next
    
    # Formule
    if (sp_name == "paramaca") {
      formula <- as.formula(paste0(varname, " ~ L + (1|base_id)"))
    } else {
      formula <- as.formula(paste0(varname, " ~ H + (1|base_id)"))
    }
    
    m <- tryCatch(lmer(formula, data = df_sp, REML = FALSE), error = function(e) NULL)
    if (is.null(m)) next
    
    # ---- plot_model() pour effets aléatoires ----
    p_re <- plot_model(
      m,
      type = "re",           # effets aléatoires (random effects)
      show.values = TRUE,    # affiche les valeurs
      sort.est = TRUE        # trie les BLUPs
    ) +
      labs(
        title = paste("Effets aléatoires –", sp_name, "–", varname),
        x = "Effet", y = "base_id"
      ) +
      theme_bw(base_size = 12)
    
    # ---- Sauvegarde ----
    ggsave(
      file.path(
        diag_out, "model_tests",
        paste0("random_effects_", sp_name, "_", varname, ".png")
      ),
      p_re, width = 4, height = 8, dpi = 300
    )
    
    message("📌 Plot effets aléatoires – ", sp_name, " – ", varname)
  }
}

# Analyse post-hoc --------------------------------------------------------
# Comparaison des sites pour la variable m
# --- dictionnaire noms scientifiques complets (pour les strips des facets)
species_labels <- c(
  "sciophilum" = "Astrocaryum sciophilum",
  "paramaca"   = "Astrocaryum paramaca",
  "oleracea"   = "Euterpe oleracea",
  "bacaba"     = "Oenocarpus bacaba",
  "bataua"     = "Oenocarpus bataua"
)

# ---- Fonction utilitaire : applique les noms scientifiques ----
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

all_vars_posthoc <- all_vars   # raw + log

for (i in seq_len(nrow(results_clean))) {
  
  sp_name <- results_clean$species[i]
  varname <- results_clean$variable[i]
  
  if (!(varname %in% all_vars_posthoc)) next
  
  p_site <- results_clean$p_site[i]
  
  # uniquement variables où site est significatif
  if (is.na(p_site) || p_site > 0.05) next
  
  df_sp <- list_df[[sp_name]]
  
  # Covariable ontogeny
  if (sp_name == "paramaca") {
    df_sp <- df_sp %>% dplyr::mutate(ont = length_of_the_longest_rachis_m)
  } else {
    df_sp <- df_sp %>% dplyr::mutate(ont = height)
  }
  
  f_full <- as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
  
  m <- tryCatch(lmer(f_full, df_sp, REML = FALSE),
                error = function(e) NULL)
  if (is.null(m)) next
  
  # POST-HOC Tukey pairwise site
  em <- emmeans(m, pairwise ~ site)
  ph <- summary(em$contrasts)
  
  ph$species  <- sp_name
  ph$variable <- varname
  
  posthoc_list[[length(posthoc_list) + 1]] <- ph
  
  message("Post-hoc effectué pour ", sp_name, " – ", varname)
}

# -----------------------------------------
# Sauvegarde des résultats post-hoc
# -----------------------------------------
posthoc_results <- bind_rows(posthoc_list)
write_csv(posthoc_results,
          file.path(diag_out, "model_tests", "POSTHOC_SITE_ALLVARS.csv"))

message("\n📄 POSTHOC_SITE_ALLVARS.csv exporté.")



# ============================================================================
#   MATRICE PAIRWISE (siteA - siteB) pour heatmap publication
# ============================================================================

pairwise_matrix <- posthoc_results %>%
  dplyr::mutate(
    contrast = gsub(" ", "", contrast),
    p_label  = ifelse(p.value <= 0.05, sci(p.value), NA)
  ) %>%
  tidyr::separate(contrast, into = c("site1", "site2"), sep = "-") %>%
  dplyr::select(species, variable, site1, site2, p_label)

# 🔧 appliquer les labels scientifiques APRÈS la construction
pairwise_matrix <- apply_species_labels(pairwise_matrix)

write_csv(pairwise_matrix,
          file.path(diag_out, "model_tests", "PAIRWISE_MATRIX_sites.csv"))

message("📄 Matrice pairwise enregistrée.")



# ============================================================================
#   HEATMAP PAIRWISE PAR VARIABLE
# ============================================================================

p_pairwise <- ggplot(pairwise_matrix,
                     aes(x = site1, y = site2, fill = is.na(p_label))) +
  geom_tile(color = "white") +
  geom_text(aes(label = p_label), fontface = "bold", size = 3.5) +
  facet_grid(variable ~ species, scales = "free") +
  scale_fill_manual(values = c("TRUE"="grey90", "FALSE"="#2166AC")) +
  theme_minimal(base_size = 16) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face="bold"),
    strip.text = element_text(
      face = "italic",   # texte en italique
      size = 16          # taille du texte (plus gros)
    ),
    legend.position = "none"
  ) +
  labs(title="Comparaisons pairwise entre sites (Tukey)",
       x="Site A", y="Site B")

ggsave(
  file.path(diag_out, "model_tests", "PAIRWISE_heatmap_publi.png"),
  p_pairwise, width=12, height=12, dpi=300
)

# ============================================================================
#   BOXPLOTS PAR VARIABLE (toutes espèces) + lettres compactes (CLD)
# ============================================================================

for (varname in all_vars_posthoc) {
  
  df_var <- df_all_species
  
  # Besoin espèce + site dans même plot
  df_var <- df_var %>% dplyr::filter(!is.na(.data[[varname]]))
  df_var <- apply_species_labels(df_var)
  
  if (nrow(df_var)==0) next
  
  # Lettre CLD par espèce
  cld_list <- list()
  
  for (sp_name in unique(df_var$species)) {
    
    df_sp <- df_var %>% dplyr::filter(species == sp_name)
    
    if (length(unique(df_sp$site)) < 2) next
    
    # modèle simple pour extraction CLD
    m <- tryCatch(lmer(as.formula(paste0(varname," ~ site + (1|base_id)")),
                       df_sp),
                  error=function(e) NULL)
    if (is.null(m)) next
    
    em <- emmeans(m, ~ site)
    cld_df <- cld(em, Letters=letters)
    
    cld_df$species <- sp_name
    cld_df$variable <- varname
    cld_list[[length(cld_list)+1]] <- cld_df
  }
  
  if (length(cld_list)==0) next
  
  cld_all <- bind_rows(cld_list)
  
  # -------------------------
  #  BOXPLOT
  # -------------------------
  
  p_bp <- ggplot(df_var, aes(x = site, y = .data[[varname]], fill = species)) +
    geom_boxplot(fill = "grey85", color = "black", outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1.2, alpha = 0.6, color = "black") +
    facet_wrap(~species, scales="free_y") +
    theme_bw(base_size = 16) +
    labs(
      title = paste("Comparaison des sites –", varname),
      y = varname, x = "Site"
    ) +
    theme(
      strip.text = element_text(face = "italic", size = 18),
      axis.text.x = element_text(angle=45, hjust=1)
    )
  
  # ajout des lettres compactes
  p_bp <- p_bp +
    geom_text(
      data = cld_all,
      aes(x = site, y = max(df_var[[varname]], na.rm=TRUE), label = .group),
      vjust = -0.2, fontface="bold", color="black"
    )
  
  ggsave(
    file.path(diag_out, "model_tests",
              paste0("BOXPLOT_site_CLD_", varname, ".png")),
    p_bp, width=22, height=12, dpi=300
  )
  
  message("📊 Boxplot CLD exporté – ", varname)
}