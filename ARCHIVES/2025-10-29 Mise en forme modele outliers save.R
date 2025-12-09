# --- Packages ---
library(lme4)
library(DHARMa)
library(dplyr)
library(readr)

# --- Dossiers ---
setwd("E:/R/04082025_MAIN_QII/")
diag_out_dir <- file.path(getwd(), "Outliers")
dir.create(diag_out_dir, recursive = TRUE, showWarnings = FALSE)

# --- Paramètres globaux ---
alpha <- 0.005
lower <- alpha / 2
upper <- 1 - alpha / 2
set.seed(42)

# --- Fonction principale ---
run_dharma_diag_to_txt <- function(model_rds_path,
                                   response_name = "young_modulus",
                                   transform = c("log", "none")) {
  
  transform <- match.arg(transform)
  ts_stamp <- format(Sys.time(), "%Y%m%d-%H%M%S")
  base_label <- tools::file_path_sans_ext(basename(model_rds_path))
  
  # Fichiers de sortie
  txt_path  <- file.path(diag_out_dir, paste0(base_label, "_DHARMa_diag_", ts_stamp, ".txt"))
  png_raw   <- file.path(diag_out_dir, paste0(base_label, "_DHARMa_residuals_", ts_stamp, ".png"))
  png_clean <- file.path(diag_out_dir, paste0(base_label, "_DHARMa_residuals_CLEAN_", ts_stamp, ".png"))
  rds_clean <- file.path(diag_out_dir, paste0(base_label, "_DF_CLEAN_", ts_stamp, ".rds"))
  
  # Charge modèle et données
  m0   <- readRDS(model_rds_path)
  df_y <- model.frame(m0)
  
  # Transformation éventuelle
  if (transform == "log") {
    if (!response_name %in% names(df_y)) stop("Variable ", response_name, " introuvable.")
    df_y <- df_y %>% mutate(!!paste0("log_", response_name) := log(.data[[response_name]]))
    resp_col <- paste0("log_", response_name)
    formula1 <- as.formula(paste0(resp_col, " ~ species + (1 | base_id)"))
  } else {
    resp_col <- response_name
    formula1 <- as.formula(paste0(resp_col, " ~ species + (1 | base_id)"))
  }
  
  # Modèle et résidus
  m1 <- lmer(formula1, data = df_y)
  res1 <- simulateResiduals(m1)
  r <- as.numeric(res1$scaledResiduals)
  idx_out <- which(r < lower | r > upper)
  
  cols_keep <- intersect(c("sample_id","base_id","species", response_name, resp_col), names(df_y))
  df_out <- df_y %>%
    mutate(.row = dplyr::row_number(), DHARMa_residual = r) %>%
    filter(DHARMa_residual < lower | DHARMa_residual > upper) %>%
    arrange(DHARMa_residual) %>%
    select(.row, any_of(cols_keep), DHARMa_residual)
  
  # Rapport texte
  con <- file(txt_path, open = "wt", encoding = "UTF-8")
  sink(con); on.exit({sink(NULL); close(con)}, add = TRUE)
  
  cat("=== DHARMa GLMM Diagnostic Report ===\n")
  cat("Timestamp :", ts_stamp, "\n")
  cat("Model :", model_rds_path, "\n")
  cat("Response :", resp_col, "(transform =", transform, ")\n\n")
  
  cat("---- Ajustement ----\n")
  print(summary(m1)); cat("\n")
  
  cat("---- Tests DHARMa ----\n")
  print(testUniformity(res1)); print(testDispersion(res1)); print(testOutliers(res1)); cat("\n")
  
  try({
    png(png_raw, width = 1200, height = 900, res = 150)
    plot(res1); dev.off()
  }, silent = TRUE)
  
  cat("Nombre d'outliers :", length(idx_out), "\n")
  if (nrow(df_out) > 0) print(df_out)
  
  if (length(idx_out) > 0) {
    cat("\n---- Refit sans outliers ----\n")
    df_clean <- df_y[-idx_out, ]
    m2 <- lmer(formula1, data = df_clean)
    res2 <- simulateResiduals(m2)
    print(summary(m2)); cat("\n")
    print(testUniformity(res2)); print(testDispersion(res2)); print(testOutliers(res2))
    
    try({
      png(png_clean, width = 1200, height = 900, res = 150)
      plot(res2); dev.off()
    }, silent = TRUE)
    
    # Enregistre uniquement le df sans outliers
    saveRDS(df_clean, rds_clean)
    cat("\nDataFrame sans outliers sauvegardé :", rds_clean, "\n")
  }
  
  cat("\n=== Fin du rapport ===\n")
  invisible(txt_path)
}

# --- Boucle sur les 5 fichiers ---
files <- c(
  "E:/R/04082025_MAIN_QII/Out/GLMM/specific_modulus/specific_modulus_lmer_model_20251030-150511.rds",
  "E:/R/04082025_MAIN_QII/Out/GLMM/maximal_deformation/maximal_deformation_lmer_model_20251030-150506.rds",
  "E:/R/04082025_MAIN_QII/Out/GLMM/density/density_lmer_model_20251030-150513.rds",
  "E:/R/04082025_MAIN_QII/Out/GLMM/young_modulus/young_modulus_lmer_model_20251030-150508.rds",
  "E:/R/04082025_MAIN_QII/Out/GLMM/ultimate_tensile_strength/ultimate_tensile_strength_lmer_model_20251030-150504.rds"
)
responses  <- c("specific_modulus","maximal_deformation","density","young_modulus", "ultimate_tensile_strength")
transforms <- c("log","none","log","log","log")

invisible(mapply(function(f, r, t) {
  run_dharma_diag_to_txt(model_rds_path = f,
                         response_name = r,
                         transform = t)
}, files, responses, transforms))
