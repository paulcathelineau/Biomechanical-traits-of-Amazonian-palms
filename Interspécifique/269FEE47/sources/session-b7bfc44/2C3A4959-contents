# ======================================================================
# Auteur : Paul Cathelineau
# Objet  : LMM intra-espèces (RAW) + sélection de modèle AICc
#          + R2 Nakagawa + partition de variance + dominance
#          + diagnostics DHARMa + heatmaps + CLD + boxplots par modèle
# ======================================================================

# --- 1) LIBRAIRIES ----------------------------------------------------
libraries <- c(
  "glmmTMB", "DHARMa", "car", "sjPlot", "readr", "dplyr", "lmerTest",
  "emmeans", "multcomp", "multcompView", "ggplot2", "cowplot", "janitor",
  "readxl", "tidyr", "purrr", "MuMIn", "lattice", "gridExtra",
  "sjPlot", "performance"          # <-- NEW : performance pour r2_nakagawa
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

safe_r2 <- function(mod) {  ### NEW
  tryCatch({
    r2 <- performance::r2_nakagawa(mod)
    c(
      R2_marginal     = unname(r2$R2_marginal[1]),
      R2_conditional  = unname(r2$R2_conditional[1])
    )
  }, error = function(e) c(R2_marginal = NA_real_, R2_conditional = NA_real_))
}

safe_var_pred <- function(mod) {  ### NEW
  tryCatch({
    v <- stats::var(predict(mod, re.form = NA))
    as.numeric(v)
  }, error = function(e) NA_real_)
}

# ======================================================================
#   8) ANALYSE LMM + AICc + R² + PARTITION VARIANCE + DOMINANCE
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
  
  # Fit ML pour AICc et R²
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
  full_delta <- rep(NA_real_, length(mods))
  names(full_delta) <- names(mods)
  full_delta[names(delta_vec)] <- delta_vec
  
  # --- P-values via modèle full (tests FLR) ---------------------------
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
  
  # --- R² Nakagawa pour chaque modèle --------------------------------
  r2_null      <- if (!is.null(m_null_ML))     safe_r2(m_null_ML)     else c(R2_marginal = NA, R2_conditional = NA)
  r2_ontogeny  <- if (!is.null(m_ontogeny_ML)) safe_r2(m_ontogeny_ML) else c(R2_marginal = NA, R2_conditional = NA)
  r2_site      <- if (!is.null(m_site_ML))     safe_r2(m_site_ML)     else c(R2_marginal = NA, R2_conditional = NA)
  r2_full      <- if (!is.null(m_full_ML))     safe_r2(m_full_ML)     else c(R2_marginal = NA, R2_conditional = NA)
  
  # --- Partition variance complète (modèle full) ---------------------
  # R2 partiels de chaque fixed (site, ont)
  sp_full <- tryCatch(performance::r2_semipartial(m_full_ML), error=function(e) NULL)
  
  r2_site_eff <- if (!is.null(sp_full)) sp_full$R2[sp_full$term=="site"] else NA_real_
  r2_ont_eff  <- if (!is.null(sp_full)) sp_full$R2[sp_full$term=="ont"]  else NA_real_
  
  # Variance aléatoire + résiduelle
  vc_full <- tryCatch(as.data.frame(VarCorr(m_full_ML)), error=function(e) NULL)
  var_base <- vc_full$vcov[vc_full$grp=="base_id"]
  var_resid <- vc_full$vcov[vc_full$grp=="Residual"]
  
  # Total = fixed + random + residual
  var_total <- r2_site_eff + r2_ont_eff + var_base + var_resid
  if (!is.finite(var_total) || var_total<=0) var_total <- NA_real_
  
  # Proportions
  prop_site  <- r2_site_eff / var_total
  prop_ont   <- r2_ont_eff  / var_total
  prop_base  <- var_base    / var_total
  prop_resid <- var_resid   / var_total
  
  # Dominante
  dom_comp <- c(prop_site, prop_ont, prop_base, prop_resid)
  names(dom_comp) <- c("Site","Ontogeny","Base_ID","Residual")
  dom_best <- names(which.max(dom_comp))
  dom_best_prop <- max(dom_comp, na.rm=TRUE)
  
  
  # dominance simple : normalisation sur (site_pred + ont_pred + base + resid)
  dom_den <- sum(c(var_pred_site, var_pred_ont, var_base, var_resid), na.rm = TRUE)
  if (!is.finite(dom_den) || dom_den <= 0) dom_den <- NA_real_
  
  dom_site    <- if (!is.na(dom_den)) var_pred_site / dom_den else NA_real_
  dom_ont     <- if (!is.na(dom_den)) var_pred_ont  / dom_den else NA_real_
  dom_base_id <- if (!is.na(dom_den)) var_base      / dom_den else NA_real_
  dom_resid   <- if (!is.na(dom_den)) var_resid     / dom_den else NA_real_
  
  # --- Diagnostics DHARMa sur best model -----------------------------
  best_mod <- mods[[best_name]]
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
  
  # --- Résumé DHARMa global ------------------------------------------
  if (!is.null(res_dh)) {
    dh_res <- tibble(
      species = sp_name,
      variable = varname,
      best_model = best_name,
      n_sim = length(res_dh$simulatedResponse),
      KS_uniformity_p = tryCatch(testUniformity(res_dh)$p.value, error=function(e) NA),
      dispersion_p    = tryCatch(testDispersion(res_dh)$p.value,  error=function(e) NA),
      outliers_p      = tryCatch(testOutliers(res_dh)$p.value,    error=function(e) NA)
    )
    
    dh_file <- file.path(diag_model_dir, "DHARMa_summary_ALL.csv")
    if (!file.exists(dh_file)) {
      write_csv(dh_res, dh_file)
    } else {
      write_csv(dh_res, dh_file, append = TRUE)
    }
  }
  
  # --- Summary avec contr.sum (comparaison à "rien") -----------------  ### NEW
  # On le fait pour le modèle full, qui est le plus riche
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
    # R² Nakagawa
    R2m_null       = r2_null["R2_marginal"],
    R2m_ontogeny   = r2_ontogeny["R2_marginal"],
    R2m_site       = r2_site["R2_marginal"],
    R2m_full       = r2_full["R2_marginal"],
    R2c_full       = r2_full["R2_conditional"],
    # Variances / dominance
    var_pred_site  = var_pred_site,
    var_pred_ont   = var_pred_ont,
    var_base_id    = var_base,
    var_resid      = var_resid,
    dom_site       = dom_site,
    dom_ont        = dom_ont,
    dom_base_id    = dom_base_id,
    dom_resid      = dom_resid,
    prop_site = prop_site,
    prop_ont = prop_ont,
    prop_base = prop_base,
    prop_resid = prop_resid,
    dom_component = dom_best,
    dom_prop = dom_best_prop
  )
}

# --- 9) BOUCLE GLOBALE ESPECE × VARIABLE ------------------------------
results <- bind_rows(
  lapply(names(list_df), function(sp) {
    bind_rows(lapply(variables, function(v) analyze_model(list_df[[sp]], sp, v)))
  })
) %>% filter(!is.na(variable))

# ======================================================================
#   10) P-VALUES + MATRICE HEATMAP + DOMINANCE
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

write_csv(results_clean,
          file.path(diag_out, "model_tests", "SUMMARY_pvalues_models.csv"))
write_csv(results_clean %>% 
            dplyr::select(species, variable, best_AICc_model,
                   starts_with("R2"), starts_with("dom_")),
          file.path(diag_out, "model_tests", "SUMMARY_R2_DOMINANCE.csv"))

message("📄 Tables p-values et R2/dominance enregistrées.")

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

# --- 13bis) HEATMAP DOMINANCE ----------------------------------------- 
# --- Heatmap dominance + R² -------------------------------------

dom_plot_df <- results_clean %>%
  mutate(
    dominant = dom_component,
    pct = scales::percent(dom_prop, accuracy = 1),
    r2_label = paste0("R²m=", round(R2m_full,2), "\nR²c=", round(R2c_full,2))
  )

p_dom_r2 <- ggplot(dom_plot_df,
                   aes(x = species, y = variable, fill = dominant)) +
  geom_tile(color="white") +
  geom_text(aes(label=pct), fontface="bold", size=3.5) +
  geom_text(aes(label=r2_label),
            hjust=1.1, vjust=1.1, size=3, color="black",
            fontface="italic") +
  scale_fill_manual(values=c(
    "Site"="#2166AC",
    "Ontogeny"="#B2182B",
    "Base_ID"="#4DAF4A",
    "Residual"="grey70"
  )) +
  theme_classic(base_size=14) +
  theme(axis.text.x = element_text(angle=45,hjust=1,face="bold"),
        axis.text.y = element_text(face="bold")) +
  labs(title="Dominance + R²", x="Espèce", y="Variable")

ggsave(file.path(diag_out,"model_tests","HEATMAP_DOMINANCE_R2.png"),
       p_dom_r2, width=10, height=5, dpi=300)

message("\n🎉 Modèles + p-values + R2 + dominance + heatmaps exportés.\n")

# --- Dendrogramme des espèces selon la partition variance ----------
dom_mat <- results_clean %>%
  dplyr::select(species, variable, prop_site, prop_ont, prop_base, prop_resid) %>%
  pivot_longer(cols = starts_with("prop_"), names_to="component", values_to="value") %>%
  mutate(component=gsub("prop_","",component)) %>%
  pivot_wider(names_from=component, values_from=value) %>%
  group_by(species) %>%
  summarise(across(Site:Resid, mean, na.rm=TRUE)) %>%
  column_to_rownames("species") %>%
  as.matrix()

dist_mat <- dist(dom_mat)
tree <- hclust(dist_mat, method="ward.D2")

png(file.path(diag_out,"model_tests","DENDROGRAM_DOMINANCE.png"),
    width=1200, height=800, res=150)
plot(tree, main="Clustering des espèces selon la structure de variance",
     xlab="", sub="")
dev.off()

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

