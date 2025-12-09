# ------------------------------ #
# Gamma-eligibility from RDS     #
# Date: 2025-10-29               #
# ------------------------------ #

suppressPackageStartupMessages({
  library(tidyverse)
  library(janitor)
  library(glmmTMB)
  library(DHARMa)
  library(lme4)
  library(moments)
  library(readr)
})

# === Répertoires / chemins ==============================================
out_dir <- "E:/R/04082025_MAIN_QII/Out/gamma_eligibility"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Variables à évaluer
variables <- c("young_modulus", "specific_modulus", "density", "ultimate_tensile_strength")

# === Overrides explicites ===============================================
explicit_rds <- c(
  young_modulus = "E:/R/04082025_MAIN_QII/Out/GLMM/young_modulus/young_modulus_lmer_model_20251029-112055.rds",
  specific_modulus = "E:/R/04082025_MAIN_QII/Out/GLMM/specific_modulus/specific_modulus_lmer_model_20251029-112058.rds",
  density = "E:/R/04082025_MAIN_QII/Out/GLMM/density/density_lmer_model_20251029-112100.rds",
  ultimate_tensile_strength = "E:/R/04082025_MAIN_QII/Out/GLMM/ultimate_tensile_strength/ultimate_tensile_strength_lmer_model_20251029-112050.rds"
)
explicit_rds <- gsub("\\\\", "/", explicit_rds)

# === Fonctions utilitaires ==============================================

`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0 && !all(is.na(a))) a else b

standardize_df <- function(x, var_name) {
  # Accepte data.frame, tibble, liste, numeric, merMod (lme4) ou glmmTMB
  if (inherits(x, "merMod") || inherits(x, "glmmTMB")) {
    df <- model.frame(x)  # <-- au lieu de getME(..., "frame")
  } else if (is.list(x) && !is.data.frame(x)) {
    df <- as_tibble(x)
  } else if (is.numeric(x)) {
    df <- tibble(value = as.numeric(x))
  } else {
    df <- as_tibble(x)
  }
  
  nm <- names(df)
  # Colonne valeur : le nom exact de la variable si présent, sinon "value", sinon 1ère numérique
  value_col <- if (var_name %in% nm) {
    var_name
  } else if ("value" %in% nm) {
    "value"
  } else {
    num_cols <- nm[vapply(df, is.numeric, logical(1))]
    if (length(num_cols) == 0) stop("Aucune colonne numérique pour 'value'.")
    num_cols[1]
  }
  
  species_col <- nm[grepl("^species$", nm, ignore.case = TRUE)] %||% NA_character_
  base_id_col <- nm[grepl("^(base_id|id|palm_id|non_redundant_palm_id)$", nm, ignore.case = TRUE)] %||% NA_character_
  sample_col  <- nm[grepl("^(sample_id|id_sample|sample)$", nm, ignore.case = TRUE)] %||% NA_character_
  
  out <- tibble(
    value     = as.numeric(df[[value_col]]),
    species   = if (!is.na(species_col)) factor(df[[species_col]]) else factor("unk"),
    base_id   = if (!is.na(base_id_col)) factor(df[[base_id_col]]) else factor(seq_len(nrow(df))),
    sample_id = if (!is.na(sample_col))  as.character(df[[sample_col]]) else as.character(seq_len(nrow(df)))
  ) |>
    dplyr::filter(is.finite(value)) |>
    mutate(species = droplevels(species), base_id = droplevels(base_id))
  
  out
}

fit_gamma_glmm <- function(df) {
  glmmTMB(
    value ~ species + (1 | base_id),
    data = df,
    family = Gamma(link = "log"),
    REML = FALSE
  )
}

assess_gamma <- function(df, var_name) {
  pos_ok <- all(df$value > 0, na.rm = TRUE)
  skew   <- suppressWarnings(moments::skewness(df$value, na.rm = TRUE))
  
  fit <- tryCatch(fit_gamma_glmm(df), error = function(e) e)
  if (inherits(fit, "error")) {
    return(tibble(
      variable = var_name,
      n = nrow(df),
      positive_only = pos_ok,
      skewness = skew,
      dharma_uniformity_p = NA_real_,
      dharma_dispersion_p = NA_real_,
      dharma_outliers_p   = NA_real_,
      eligible_gamma = FALSE,
      note = paste("Échec fit:", fit$message)
    ))
  }
  
  set.seed(123)
  res <- simulateResiduals(fit, n = 1000, refit = FALSE)
  t_uni <- tryCatch(testUniformity(res), error = function(e) NULL)
  t_dis <- tryCatch(testDispersion(res), error = function(e) NULL)
  t_out <- tryCatch(testOutliers(res),   error = function(e) NULL)
  
  p_uni <- as.numeric(t_uni$p.value %||% NA_real_)
  p_dis <- as.numeric(t_dis$p.value %||% NA_real_)
  p_out <- as.numeric(t_out$p.value %||% NA_real_)
  
  eligible <- isTRUE(pos_ok) &&
    !is.na(p_uni) && !is.na(p_dis) && !is.na(p_out) &&
    p_uni >= 0.05 && p_dis >= 0.05 && p_out >= 0.05
  
  tibble(
    variable = var_name,
    n = nrow(df),
    positive_only = pos_ok,
    skewness = skew,
    dharma_uniformity_p = p_uni,
    dharma_dispersion_p = p_dis,
    dharma_outliers_p   = p_out,
    eligible_gamma = eligible,
    note = NA_character_
  )
}

# === Boucle principale ===================================================
results <- list()

for (v in variables) {
  cat("\n——— Variable:", v, "———\n")
  rds_path <- explicit_rds[[v]]
  if (!file.exists(rds_path)) {
    warning(sprintf("Fichier manquant pour '%s' : %s", v, rds_path))
    next
  }
  cat("• Lecture :", rds_path, "\n")
  
  obj <- tryCatch(readRDS(rds_path), error = function(e) e)
  if (inherits(obj, "error")) {
    warning(sprintf("Lecture échouée pour '%s' : %s", v, obj$message))
    next
  }
  
  df_std <- standardize_df(obj, v)
  if (nrow(df_std) < 10) warning(sprintf("[%s] <10 observations valides.", v))
  
  res <- assess_gamma(df_std, v)
  results[[v]] <- res
  
  # mini-histogramme
  png(file.path(out_dir, paste0(v, "_hist.png")), width = 1200, height = 800, res = 140)
  par(mar = c(5,4,3,1))
  hist(df_std$value, breaks = "FD", col = "grey80", border = "white",
       main = sprintf("%s — Histogramme", v), xlab = "Value")
  mtext(ifelse(res$eligible_gamma, "Éligible Gamma", "Non éligible Gamma"),
        side = 3, line = 0.5, col = ifelse(res$eligible_gamma, "darkgreen", "red"), font = 2)
  dev.off()
}

elig_tbl <- bind_rows(results)
stamp <- format(Sys.time(), "%Y%m%d-%H%M%S")
csv_path <- file.path(out_dir, paste0("gamma_eligibility_", stamp, ".csv"))
write_csv(elig_tbl, csv_path)

print(elig_tbl)

# === Graphique synthèse =================================================
elig_plot <- elig_tbl |>
  mutate(status = ifelse(eligible_gamma, "Éligible", "Non éligible")) |>
  ggplot(aes(x = reorder(variable, eligible_gamma), y = 1, fill = status)) +
  geom_col(width = 0.6, color = "black") +
  geom_text(aes(label = status), vjust = -0.3, size = 5) +
  scale_fill_manual(values = c("Éligible" = "#2E7D32", "Non éligible" = "#C62828")) +
  coord_cartesian(ylim = c(0, 1.1)) +
  labs(x = NULL, y = NULL,
       title = "Éligibilité au modèle Gamma (GLMM, lien log)",
       subtitle = "Critères : valeurs > 0 & DHARMa (Uniformité, Dispersion, Outliers) p ≥ 0.05") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        axis.text.y = element_blank())

gg_path <- file.path(out_dir, paste0("gamma_eligibility_plot_", stamp, ".png"))
ggsave(gg_path, elig_plot, width = 8, height = 3, dpi = 160)

cat("\n✅ Fini.\n- Résultats : ", csv_path,
    "\n- Plot      : ", gg_path,
    "\n- Histogrammes individuels dans : ", out_dir, "\n", sep = "")
