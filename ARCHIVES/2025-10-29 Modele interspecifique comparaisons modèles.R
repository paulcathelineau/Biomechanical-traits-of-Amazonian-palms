# --- Librairies minimales ---
library(glmmTMB)
library(DHARMa)
library(car)
library(sjPlot)
library(readr)
library(dplyr)
library(lmerTest)     # ranova(), Satterthwaite/KR
library(emmeans)
library(multcomp)
library(multcompView)
library(ggplot2)
library(cowplot)

# --- Données ---
setwd("E:/R/04082025_MAIN_QII/Out/")

files <- c(
  maximal_deformation =
    "E:/R/04082025_MAIN_QII/Outliers/maximal_deformation_lmer_model_20251030-150506_DF_CLEAN_20251030-160820.rds",
  density =
    "E:/R/04082025_MAIN_QII/Outliers/density_lmer_model_20251030-150513_DF_CLEAN_20251030-160822.rds",
  young_modulus =
    "E:/R/04082025_MAIN_QII/Outliers/young_modulus_lmer_model_20251030-150508_DF_CLEAN_20251030-160825.rds",
  ultimate_tensile_strength =
    "E:/R/04082025_MAIN_QII/Outliers/ultimate_tensile_strength_lmer_model_20251030-150504_DF_CLEAN_20251030-160829.rds"
)

missing <- names(files)[!file.exists(files)]
if (length(missing) > 0) stop(sprintf("Fichiers manquants pour: %s", paste(missing, collapse = ", ")))

dfs <- setNames(lapply(files, readRDS), names(files))
list2env(dfs, envir = .GlobalEnv)

# -------------------------------------------------------------------------
# 1) Modèles ML (tests) puis update en REML pour estimation finale
# -------------------------------------------------------------------------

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

# Tableau joli pour le rapport
sjPlot::tab_model(model_df_d_REML, model_gauss_REML, model_df_y_REML, model_df_u_REML)


# Test post-hoc -----------------------------------------------------------

mods_REML <- list(
  Density             = model_df_d_REML,
  Maximal_deformation = model_gauss_REML,
  Young_modulus       = model_df_y_REML,
  UTS                 = model_df_u_REML
)

# --- Post-hoc propre (échelle du modèle, pas de type="response") ---
emmeans_results <- list()
for (nm in names(mods_REML)) {
  emm <- emmeans::emmeans(mods_REML[[nm]], ~ species)
  
  # IMPORTANT : pas d'objet 'letters' utilisateur ; on garde l'alphabet de base
  cld_tab <- as.data.frame(cld(emm, adjust = "tukey", Letters = base::letters))
  cld_tab$species <- as.character(cld_tab$species)
  cld_tab$cld <- trimws(gsub("\\s+", "", cld_tab$.group))
  
  emmeans_results[[nm]] <- list(emm = emm, cld = cld_tab)
}

# --- Tracé : on consomme les lettres, on NE les recalcule PAS ---
make_plot <- function(nm, emm_obj, cld_tab, raw_df, show_x_text = FALSE) {
  emm_df <- as.data.frame(emm_obj)
  levs   <- as.character(emm_df$species)
  
  raw_df <- switch(nm,
                   "Density"             = transform(raw_df, response = log_density),
                   "Young_modulus"       = transform(raw_df, response = log_young_modulus),
                   "UTS"                 = transform(raw_df, response = log_ultimate_tensile_strength),
                   "Maximal_deformation" = transform(raw_df, response = maximal_deformation),
                   raw_df
  )
  raw_df$species <- factor(as.character(raw_df$species), levels = levs, ordered = TRUE)
  
  cld_tab <- subset(cld_tab, species %in% levs)
  cld_tab$species <- factor(cld_tab$species, levels = levs, ordered = TRUE)
  
  ymax_by_species <- tapply(raw_df$response, raw_df$species, max, na.rm = TRUE)
  rng  <- diff(range(raw_df$response, na.rm = TRUE))
  step <- if (is.finite(rng) && rng > 0) 0.06 * rng else 0.06 * max(raw_df$response, na.rm = TRUE)
  cld_tab$ypos <- ymax_by_species[as.character(cld_tab$species)] + step
  
  ggpubr::ggboxplot(raw_df, x = "species", y = "response",
                    color = "black", fill = NA, width = 0.22,
                    outlier.shape = 16, lwd = 0.5) +
    geom_text(data = cld_tab, aes(x = species, y = ypos, label = cld),
              inherit.aes = FALSE, size = 4, fontface = "bold", vjust = 0) +
    labs(x = NULL, y = nm) +
    scale_x_discrete(limits = levs, drop = FALSE) +
    coord_cartesian(xlim = c(0.5, length(levs) + 0.5), clip = "off") +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "none",
      panel.grid = element_blank(),
      axis.title.y = element_text(size = 11, face = "bold"),
      axis.text.y  = element_text(size = 10),
      axis.text.x  = if (show_x_text) element_text(size = 10) else element_blank(),
      axis.ticks.x = if (show_x_text) element_line() else element_blank(),
      plot.margin  = margin(t = 5, r = 5, b = if (show_x_text) 12 else 2, l = 5),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6)
    )
}


# ---------- Appels : on passe la table de lettres stockée ----------
plots <- list(
  make_plot("Density",             emmeans_results$Density$emm,             emmeans_results$Density$cld,             density,                show_x_text = FALSE),
  make_plot("Maximal_deformation", emmeans_results$Maximal_deformation$emm, emmeans_results$Maximal_deformation$cld, maximal_deformation,    show_x_text = FALSE),
  make_plot("Young_modulus",       emmeans_results$Young_modulus$emm,       emmeans_results$Young_modulus$cld,       young_modulus,          show_x_text = FALSE),
  make_plot("UTS",                 emmeans_results$UTS$emm,                 emmeans_results$UTS$cld,                 ultimate_tensile_strength, show_x_text = TRUE)
)

summary(emmeans_results$Density$emm, infer = TRUE)
pairs(emmeans_results$Density$emm, adjust = "tukey")
