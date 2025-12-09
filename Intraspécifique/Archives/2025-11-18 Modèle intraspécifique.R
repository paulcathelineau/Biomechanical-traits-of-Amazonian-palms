# ======================================================================
# Auteur : Paul Cathelineau
# Date   : 29-10-2025
# Objet  : Préparation données + LMM intra-espèces + visualisation effets
# ======================================================================

# --- 1) LIBRAIRIES ----------------------------------------------------
library(glmmTMB)
library(DHARMa)
library(car)
library(sjPlot)
library(readr)
library(dplyr)
library(lmerTest)     # lmer + ranova
library(emmeans)
library(multcomp)
library(multcompView)
library(ggplot2)
library(cowplot)
library(janitor)
library(readxl)
library(tidyr)
library(purrr)
library(MuMIn) 

# --- 2) DOSSIERS ------------------------------------------------------
base_dir  <- "E:/R/04082025_MAIN_QII/Data/"
out_dir   <- "E:/R/04082025_MAIN_QII/Out/"

diag_dir  <- file.path(base_dir, "intraspe_lmer_diagnostics")
diag_out  <- file.path(out_dir, "intraspe_lmer")

dir.create(diag_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(diag_out, recursive = TRUE, showWarnings = FALSE)

out_dir_dist      <- file.path(diag_out, "distributions")
out_dir_log       <- file.path(diag_out, "distributions_log")
analysis_out      <- file.path(diag_out, "model_tests")

dir.create(out_dir_dist, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir_log,  recursive = TRUE, showWarnings = FALSE)
dir.create(analysis_out, recursive = TRUE, showWarnings = FALSE)

# --- 3) CHARGEMENT DES DONNEES BRUTES (RDS) ---------------------------
# RDS créé auparavant : list(df_global, by_species)
obj <- readRDS(file.path(diag_dir, "data_intraspe_clean.rds"))

df <- obj$df_global
str(df, max.level = 1)

# --- 4) CORRECTION DE height (NAP -> 0, puis numérique) ---------------
assign_stage <- function(species, height, rachis = NA) {
  case_when(
    
    # --- Sciophilum ---
    species == "sciophilum" & height == 0           ~ "juvenile",
    species == "sciophilum" & height <= 2           ~ "subadult",
    species == "sciophilum" & height >  2           ~ "adult",
    
    # --- Paramaca (rachis) ---
    species == "paramaca" & rachis <  3             ~ "juvenile",
    species == "paramaca" & rachis <= 5.5           ~ "subadult",
    species == "paramaca" & rachis >  5.5           ~ "adult",
    
    # --- Oleracea ---
    species == "oleracea" & height < 12             ~ "juvenile",
    species == "oleracea" & height <= 22            ~ "subadult",
    species == "oleracea" & height >  22            ~ "adult",
    
    # --- Bataua ---
    species == "bataua" & height <= 1               ~ "juvenile",
    species == "bataua" & height <= 10              ~ "subadult",
    species == "bataua" & height >  10              ~ "adult",
    
    # --- Bacaba ---
    species == "bacaba" & height == 0               ~ "juvenile",
    species == "bacaba" & height < 10               ~ "subadult",
    species == "bacaba" & height >= 10              ~ "adult",
    
    TRUE ~ NA_character_
  )
}

df <- df %>% mutate(
  stage = assign_stage(species, height, length_of_the_longest_rachis_m),
  stage = factor(stage, levels = c("juvenile","subadult","adult"))
)

# --- 5) FONCTION DE LOG SECURISEE -------------------------------------
safe_log <- function(x) ifelse(is.na(x), NA, ifelse(x > 0, log(x), NA))

sci <- function(x){
  ifelse(is.na(x), NA_character_,
         formatC(x, format = "e", digits = 2))
}

# --- 6) REGLES PAR ESPECE ---------------------------------------------
rules <- list(
  sciophilum = list(
    log      = c("ultimate_tensile_strength", "young_modulus", "density"),
    outliers = NULL
  ),
  paramaca = list(
    log      = NULL,
    outliers = c("density", "ultimate_tensile_strength")
  ),
  oleracea = list(
    log      = c("ultimate_tensile_strength", "young_modulus"),
    outliers = c("density")
  ),
  bacaba = list(
    log      = c("ultimate_tensile_strength", "young_modulus", "density"),
    outliers = c("young_modulus")
  ),
  bataua = list(
    log      = c("ultimate_tensile_strength", "young_modulus", "density"),
    outliers = NULL
  )
)

# --- 7) FONCTION apply_rules : LOG + OUTLIERS --------------------------
apply_rules <- function(df_sp, sp_name) {
  
  r <- rules[[sp_name]]
  original_n <- nrow(df_sp)
  
  # LOG TRANSFORM : on crée des colonnes *_log sans écraser l'originale
  if (!is.null(r$log)) {
    for (v in r$log) {
      if (v %in% names(df_sp) && v != "maximal_deformation") {
        new_name <- paste0(v, "_log")
        df_sp[[new_name]] <- safe_log(df_sp[[v]])
      }
    }
  }
  
  # OUTLIERS : sur la variable ORIGINALE
  if (!is.null(r$outliers)) {
    for (v in r$outliers) {
      if (v %in% names(df_sp)) {
        before <- nrow(df_sp)
        q   <- quantile(df_sp[[v]], c(0.25, 0.75), na.rm = TRUE)
        iqr <- q[2] - q[1]
        low  <- q[1] - 1.5 * iqr
        high <- q[2] + 1.5 * iqr
        
        df_sp <- df_sp %>%
          filter(.data[[v]] >= low, .data[[v]] <= high)
        
        after   <- nrow(df_sp)
        removed <- before - after
        
        cat("🔎 Espèce:", sp_name,
            "| Variable outlier:", v,
            "| Retirés :", removed, "lignes\n")
      }
    }
  }
  
  cat("➡️ Total", sp_name, ":",
      original_n - nrow(df_sp), "outliers retirés au total\n\n")
  
  df_sp
}

# --- 8) SPLIT PAR ESPECE + APPLICATION DES REGLES ----------------------
df_as   <- df %>% filter(species == "sciophilum") %>% apply_rules("sciophilum")
df_ap   <- df %>% filter(species == "paramaca")   %>% apply_rules("paramaca")
df_eo   <- df %>% filter(species == "oleracea")   %>% apply_rules("oleracea")
df_obac <- df %>% filter(species == "bacaba")     %>% apply_rules("bacaba")
df_obat <- df %>% filter(species == "bataua")     %>% apply_rules("bataua")

cat("sciophilum :", nrow(df_as),   "\n")
cat("paramaca   :", nrow(df_ap),   "\n")
cat("oleracea   :", nrow(df_eo),   "\n")
cat("bacaba     :", nrow(df_obac), "\n")
cat("bataua     :", nrow(df_obat), "\n")

# Liste pour boucles
list_df <- list(
  sciophilum = df_as,
  paramaca   = df_ap,
  oleracea   = df_eo,
  bacaba     = df_obac,
  bataua     = df_obat
)

# --- 9) VARIABLES POUR ANALYSES (raw + log) ----------------------------
df_all_species <- bind_rows(list_df)

base_vars <- c(
  "ultimate_tensile_strength",
  "young_modulus",
  "density",
  "maximal_deformation"
)

log_vars <- paste0(base_vars[base_vars != "maximal_deformation"], "_log")

all_vars <- c(base_vars, log_vars)

# ============================================================
# 10) ANALYSE LMM ESPECE × VARIABLE
# ============================================================

analyze_model <- function(df_sp, sp_name, varname) {
  
  if (!(varname %in% names(df_sp))) {
    return(NULL)   # variable absente → non modélisée
  }
  
  # Filtre NA
  df_sp <- df_sp %>% filter(
    !is.na(.data[[varname]]),
    !is.na(site),
    !is.na(base_id),
    !is.na(stage)
  )
  
  # --- Formules des 4 modèles ML ---
  f_null     <- as.formula(paste0(varname, " ~ 1 + (1|base_id)"))
  f_ontogeny <- as.formula(paste0(varname, " ~ 1 + (1|base_id) + (1|stage)"))
  f_site     <- as.formula(paste0(varname, " ~ site + (1|base_id)"))
  f_full     <- as.formula(paste0(varname, " ~ site + (1|base_id) + (1|stage)"))
  
  # --- Fit ML ---
  m_null_ML     <- tryCatch(lmer(f_null,     df_sp, REML=FALSE), error=function(e) NULL)
  m_ontogeny_ML <- tryCatch(lmer(f_ontogeny, df_sp, REML=FALSE), error=function(e) NULL)
  m_site_ML     <- tryCatch(lmer(f_site,     df_sp, REML=FALSE), error=function(e) NULL)
  m_full_ML     <- tryCatch(lmer(f_full,     df_sp, REML=FALSE), error=function(e) NULL)
  
  if (is.null(m_null_ML) || is.null(m_site_ML) || is.null(m_full_ML)) {
    return(NULL)
  }
  
  # --- AICc ---
  mods <- list(
    null     = m_null_ML,
    ontogeny = m_ontogeny_ML,
    site     = m_site_ML,
    full     = m_full_ML
  )
  
  valid <- !vapply(mods, is.null, logical(1))
  
  aic_vec <- rep(NA_real_, length(mods))
  names(aic_vec) <- names(mods)
  aic_vec[valid] <- sapply(mods[valid], MuMIn::AICc)
  
  best_name <- names(which.min(aic_vec[valid]))
  delta_vec <- aic_vec - min(aic_vec[valid])
  
  # --- P-values sur modèle FULL ---
  m_full_REML <- tryCatch(update(m_full_ML, REML=TRUE), error=function(e) NULL)
  if (is.null(m_full_REML)) return(NULL)
  
  # Effet fixe site (LRT ML)
  p_site <- tryCatch({
    dd <- drop1(m_full_ML, test = "Chisq")
    if ("site" %in% rownames(dd)) {
      dd["site", ncol(dd)]
    } else {
      NA_real_
    }
  }, error = function(e) NA_real_)
  
  p_base_id <- NA_real_
  p_covar   <- NA_real_
  
  try({
    rr <- ranova(m_full_REML)
    rn <- rownames(rr)
    
    rb <- grep("base_id", rn)
    if (length(rb) == 1) {
      p_base_id <- rr$`Pr(>Chisq)`[rb]
    }
    
    rc <- grep("covar_fac", rn)
    if (length(rc) == 1) {
      p_covar <- rr$`Pr(>Chisq)`[rc]
    }
  }, silent = TRUE)
  
  tibble(
    species = sp_name,
    variable = varname,
    p_site = p_site,
    p_base_id = p_base_id,
    p_covar = p_covar,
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

# --- 12) BOUCLE GLOBALE ESPECE × VARIABLE ------------------------------
results <- bind_rows(
  lapply(names(list_df), function(sp) {
    bind_rows(
      lapply(all_vars, function(v) analyze_model(list_df[[sp]], sp, v))
    )
  })
)

results <- results %>% filter(!is.na(variable))


# --- 13) LABELS P-VALUE / N.S. -----------------------------------------
results_clean <- results %>%
  mutate(
    site_label   = ifelse(is.na(p_site)    | p_site    > 0.05, "N.S.", sci(p_site)),
    baseid_label = ifelse(is.na(p_base_id) | p_base_id > 0.05, "N.S.", sci(p_base_id)),
    covar_label  = ifelse(is.na(p_covar)   | p_covar   > 0.05, "N.S.", sci(p_covar)),
    modeled = TRUE
  )

# --- Construction tableau heatmap avec distinction NA transformation ---
heatmap_vars <- as.vector(rbind(base_vars, paste0(base_vars, "_log")))
all_species  <- sort(unique(results_clean$species))

heatmap_grid <- expand.grid(
  species  = all_species,
  variable = heatmap_vars,
  stringsAsFactors = FALSE
)

# Jointure (laisse les NA si non modélisées)
results_heatmap <- heatmap_grid %>%
  left_join(results_clean, by = c("species", "variable")) %>%
  mutate(
    modeled = ifelse(is.na(modeled), FALSE, TRUE),
    species  = factor(species,  levels = all_species),
    variable = factor(variable, levels = heatmap_vars)
  )


# Sauvegarde CSV
write_csv(results_clean, file.path(analysis_out, "SUMMARY_pvalues_models.csv"))
message("📄 Table des p-values enregistrée dans SUMMARY_pvalues_models.csv")

# --- 14) VISUALISATION EN HEATMAP (type synthèse) ----------------------
plot_p_matrix <- function(df, value_col, title_suffix) {
  
  df_plot <- df %>%
    mutate(
      # Valeur affichée
      effect_value = case_when(
        !modeled ~ NA_character_,             # Variable non modélisée → NA transformation
        is.na(.data[[value_col]]) ~ "N.S.",    # Modèle OK mais p-value manquante → N.S.
        TRUE ~ as.character(.data[[value_col]])
      ),
      
      # Couleur : SIG / NS / NA (transformation)
      sig = case_when(
        !modeled ~ "NA",                       # Transformation → gris
        effect_value == "N.S." ~ "NS",         # Non significatif → blanc
        TRUE ~ "SIG"                           # Significatif → bleu
      )
    )
  
  ggplot(df_plot, aes(x = species, y = variable, fill = sig)) +
    geom_tile(color = "white") +
    geom_text(
      aes(label = ifelse(sig == "NA", "", effect_value),
          color = sig),
      size = 3.5, fontface = "bold", na.rm = TRUE
    ) +
    scale_fill_manual(
      values = c(
        "NS" = "white",
        "SIG" = "#2166ac",
        "NA"  = "grey90"
      ),
      drop = FALSE
    ) +
    scale_color_manual(
      values = c(
        "NS" = "black",
        "SIG" = "white",
        "NA"  = "black"
      ),
      guide = "none"
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x  = element_text(angle = 45, hjust = 1, face = "bold"),
      axis.text.y  = element_text(face = "bold"),
      axis.title   = element_text(face = "bold"),
      plot.title   = element_text(face = "bold", size = 18),
      legend.position = "none"
    ) +
    labs(
      title = paste("Effet", title_suffix, "par espèce et variable"),
      x = "Espèce",
      y = "Variable"
    )
}

p_site_n <- plot_p_matrix(results_heatmap, "site_label",   "du site") 
p_base_n <- plot_p_matrix(results_heatmap, "baseid_label", "de l’effet base_id")
p_cov_n  <- plot_p_matrix(results_heatmap, "covar_label",  "de l’ontogénie")

p_grid <- plot_grid(p_site_n, p_base_n, p_cov_n,
                    ncol = 3, rel_widths = c(1, 1, 1))

ggsave(file.path(analysis_out, "publi_style_effects_matrix.png"),
       p_grid, width = 20, height = 6, dpi = 300)

message("\n🎉 Script terminé : distributions + modèles + p-values + heatmaps exportés.\n")
