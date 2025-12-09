

# Librairies --------------------------------------------------------------
library(lme4)
library(nlme)
library(lmerTest)      # ok à charger, mais on évite de forcer la conversion
library(DHARMa)
library(MuMIn)
library(performance)
library(pbkrtest)
library(emmeans)
library(broom.mixed)
library(ggplot2)
library(dplyr)
library(readr)
library(purrr)
set.seed(42)

# Directory ---------------------------------------------------------------
root_dir <- "E:/R/04082025_MAIN_QII"
out_dir  <- file.path(root_dir, "Out/GLMM/results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fig_dir  <- file.path(out_dir, "figs"); dir.create(fig_dir, showWarnings = FALSE)

files <- c(
  maximal_deformation =
    "E:/R/04082025_MAIN_QII/Out/GLMM/Outliers/maximal_deformation_lmer_model_20251029-112053_DF_CLEAN_20251029-165526.rds",
  density =
    "E:/R/04082025_MAIN_QII/Out/GLMM/Outliers/density_lmer_model_20251029-112100_DF_CLEAN_20251029-165528.rds",
  young_modulus =
    "E:/R/04082025_MAIN_QII/Out/GLMM/Outliers/young_modulus_lmer_model_20251029-112055_DF_CLEAN_20251029-165530.rds",
  ultimate_tensile_strength =
    "E:/R/04082025_MAIN_QII/Out/GLMM/Outliers/ultimate_tensile_strength_lmer_model_20251029-112050_DF_CLEAN_20251029-165532.rds"
)

# 1) Check files and load
missing <- names(files)[!file.exists(files)]
if (length(missing) > 0) {
  stop(sprintf("Fichiers manquants pour: %s", paste(missing, collapse = ", ")))
}

responses <- names(files)
dfs <- setNames(lapply(files, readRDS), responses)
cat("Chargés:", paste(sprintf("%s (n=%d)", responses, vapply(dfs, nrow, 0L)), collapse = " | "), "\n")

list2env(dfs, envir = .GlobalEnv)

# Models ------------------------------------------------------------------

# D (Density)
D_m0 <- lmer(log_density ~ 1 + (1|base_id), data=density, REML = FALSE)
D_m1 <- lmer(log_density ~ species + (1|base_id), data=density, REML = FALSE)

# YM (Young Modulus)
YM_m0 <- lmer(log_young_modulus ~ 1 + (1|base_id), data=young_modulus, REML = FALSE)
YM_m1 <- lmer(log_young_modulus ~ species + (1|base_id), data=young_modulus, REML = FALSE)

# UTS (Ultimate Tensile Strenght)
UTS_m0 <- lmer(ultimate_tensile_strength ~ 1 + (1|base_id), data=ultimate_tensile_strength, REML = FALSE)
UTS_m1 <- lmer(ultimate_tensile_strength ~ species + (1|base_id), data=ultimate_tensile_strength, REML = FALSE)

# MD (Maximal Deformation) heteroscedastic model
MD_m0 <- nlme::lme(fixed = maximal_deformation ~ 1, 
                   random = ~1 | base_id,
                   data = maximal_deformation,
                   method = "ML",
                   weights = varIdent(form = ~ 1 | species))
MD_m1 <- nlme::lme(fixed = maximal_deformation ~ species, 
                   random = ~1 | base_id,
                   data = maximal_deformation,
                   method = "ML",
                   weights = varIdent(form = ~ 1 | species))

models <- list(
  density = D_m1,
  young_modulus = YM_m1,
  ultimate_tensile_strength = UTS_m1,
  maximal_deformation = MD_m1
)

names(models)

# Diagnostic --------------------------------------------------------------

for (m_name in names(models)) {
  cat("\n====================\n")
  cat("Modèle :", m_name, "\n")
  cat("====================\n")
  
  m <- models[[m_name]]
  
  print(summary(m))
  # Les fonctions ci-dessous ne s’appliquent qu’aux objets lmerMod (pas nlme)
  if (inherits(m, "lmerMod")) {
    cat("\nSingularité :", isSingular(m), "\n")
    print(VarCorr(m))
  } else if (inherits(m, "lme")) {
    cat("\n--- Modèle nlme ---\n")
    print(summary(m)$modelStruct$reStruct)
  }
}

# LRT (Likelihood Ratio Test) with ML (Maximum Likelihood) ----------------
# Test to assess only the overall species effect
# LRT directs (2 modèles chacun)
cmp_D   <- stats::anova(D_m0,  D_m1)
cmp_YM  <- stats::anova(YM_m0, YM_m1)
cmp_UTS <- stats::anova(UTS_m0, UTS_m1)
cmp_MD  <- stats::anova(MD_m0, MD_m1)

print(cmp_D);  print(cmp_YM);  print(cmp_UTS);  print(cmp_MD)
