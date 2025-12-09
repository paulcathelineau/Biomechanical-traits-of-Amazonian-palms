# Librairies --------------------------------------------------------------
library(lme4)
library(DHARMa)
library(dplyr)
library(readr)
library(ggplot2)
library(tools)

# Directory ---------------------------------------------------------------
setwd("E:/R/04082025_MAIN_QII/")
diag_out_dir <- file.path(getwd(), "Outliers")
dir.create(diag_out_dir, recursive = TRUE, showWarnings = FALSE)

# Definitions -------------------------------------------------------------
alpha <- 0.005
lower <- alpha / 2
upper <- 1 - alpha / 2

# Distribution ------------------------------------------------------------
save_distribution_plot <- function(df, var, path_png, facet_by = NULL, add_log_version = FALSE) {
  stopifnot(var %in% names(df))
  
  # plot brut
  p <- ggplot(df, aes(x = .data[[var]])) +
    geom_histogram(aes(y = after_stat(density)), bins = 30, alpha = 0.6) +
    geom_density(linewidth = 1) +
    labs(title = paste("Distribution de", var), x = var, y = "Densité") +
    theme_bw()
  if (!is.null(facet_by) && facet_by %in% names(df)) {
    p <- p + facet_wrap(as.formula(paste("~", facet_by)), scales = "free_y")
  }
  ggsave(path_png, p, width = 8, height = 5, dpi = 150)
  
  # version log (sur valeurs finies & >0)
  if (add_log_version) {
    newvar <- paste0("log_", var)
    df2 <- df %>% filter(is.finite(.data[[var]]), .data[[var]] > 0) %>%
      mutate("{newvar}" := log(.data[[var]]))
    p2 <- ggplot(df2, aes(x = .data[[newvar]])) +
      geom_histogram(aes(y = after_stat(density)), bins = 30, alpha = 0.6) +
      geom_density(linewidth = 1) +
      labs(title = paste("Distribution de", newvar), x = newvar, y = "Densité") +
      theme_bw()
    if (!is.null(facet_by) && facet_by %in% names(df2)) {
      p2 <- p2 + facet_wrap(as.formula(paste("~", facet_by)), scales = "free_y")
    }
    ggsave(sub("\\.png$", "_LOG.png", path_png), p2, width = 8, height = 5, dpi = 150)
  }
}

# Main function -----------------------------------------------------------
run_dharma_diag_to_txt <- function(model_rds_path,
                                   response_name = "young_modulus",
                                   transform = c("log", "none"),
                                   weight_col = NULL) {
  set.seed(42)
  transform <- match.arg(transform)
  ts_stamp <- format(Sys.time(), "%Y%m%d-%H%M%S")
  base_label <- tools::file_path_sans_ext(basename(model_rds_path))
  
  # filenames
  txt_path  <- file.path(diag_out_dir, paste0(base_label, "_DHARMa_diag_", ts_stamp, ".txt"))
  png_raw   <- file.path(diag_out_dir, paste0(base_label, "_DHARMa_residuals_", ts_stamp, ".png"))
  png_clean <- file.path(diag_out_dir, paste0(base_label, "_DHARMa_residuals_CLEAN_", ts_stamp, ".png"))
  rds_clean <- file.path(diag_out_dir, paste0(base_label, "_DF_CLEAN_", ts_stamp, ".rds"))
  png_dist  <- file.path(diag_out_dir, paste0(base_label, "_DIST_", ts_stamp, ".png"))
  
  # Load model and data
  m0   <- readRDS(model_rds_path)
  df_y <- model.frame(m0)
  
  # Graph distrib (et version log si demandé)
  add_log_flag <- identical(transform, "log")
  facet_var <- if ("species" %in% names(df_y)) "species" else NULL
  save_distribution_plot(df_y, response_name, png_dist, facet_by = facet_var, add_log_version = add_log_flag)
  
  # Transformation si besoin (filtrer avant log)
  if (transform == "log") {
    if (!response_name %in% names(df_y)) stop("Variable ", response_name, " introuvable.")
    n0 <- nrow(df_y)
    df_y <- df_y %>% filter(is.finite(.data[[response_name]]), .data[[response_name]] > 0)
    n1 <- nrow(df_y)
    message("[", response_name, "] log-transform: ", n1, "/", n0, " lignes conservées (", n0 - n1, " exclues).")
    df_y <- df_y %>% mutate(!!paste0("log_", response_name) := log(.data[[response_name]]))
    resp_col <- paste0("log_", response_name)
    formula1 <- as.formula(paste0(resp_col, " ~ species + (1 | base_id)"))
  } else {
    resp_col <- response_name
    formula1 <- as.formula(paste0(resp_col, " ~ species + (1 | base_id)"))
  }
  
  # Modèle et résidus -----------------------------------------------------
  m1 <- lmer(formula1, data = df_y)
  
  # Lignes effectivement utilisées (indices de lignes via rownames(mf))
  mf <- model.frame(m1)
  used_ids <- as.integer(rownames(mf))
  if (any(is.na(used_ids))) {
    # secours : si rownames manquants, on tente un matching par clé explicite
    df_y <- df_y %>% mutate(.row_id_tmp = dplyr::row_number())
    m1 <- lmer(formula1, data = df_y)
    mf <- model.frame(m1)
    used_ids <- mf$.row_id_tmp
  }
  
  # DHARMa
  res1 <- simulateResiduals(m1, refit = FALSE)
  r    <- as.numeric(res1$scaledResiduals)
  
  # Outliers sur l'espace modèle
  is_out  <- (r < lower | r > upper)
  out_ids <- used_ids[is_out]
  
  # Tableau outliers (optionnel) ------------------------------------------
  cols_keep <- intersect(c("sample_id","base_id","species", response_name, resp_col), names(df_y))
  df_out <- if (length(out_ids)) {
    o <- data.frame(row_id = out_ids,
                    DHARMa_residual = r[is_out])
    bind_cols(
      o,
      df_y[out_ids, intersect(cols_keep, names(df_y)), drop = FALSE]
    )
  } else {
    tibble::tibble()
  }
  
  # Rapport texte ---------------------------------------------------------
  con <- file(txt_path, open = "wt", encoding = "UTF-8")
  on.exit({ try(sink(NULL), silent = TRUE); close(con) }, add = TRUE)
  sink(con)
  
  cat("=== DHARMa GLMM Diagnostic Report ===\n")
  cat("Timestamp :", ts_stamp, "\n")
  cat("Model :", model_rds_path, "\n")
  cat("Response :", resp_col, "(transform =", transform, ")\n\n")
  cat("Distribution plot(s) sauvegardé(s) :", png_dist,
      if (add_log_flag) paste0(" & ", sub("\\.png$", "_LOG.png", png_dist)) else "", "\n\n")
  
  cat("---- Ajustement ----\n")
  print(summary(m1)); cat("\n")
  
  cat("---- Tests DHARMa ----\n")
  print(testUniformity(res1)); print(testDispersion(res1)); print(testOutliers(res1)); cat("\n")
  
  # Graphiques DHARMa (avec retour d'erreur visible)
  ok <- try({
    png(png_raw, width = 1200, height = 900, res = 150)
    plot(res1)
    dev.off()
    TRUE
  }, silent = TRUE)
  if (inherits(ok, "try-error")) message("Plot DHARMa échoué: ", ok)
  
  cat("Nombre d'outliers :", length(out_ids), "\n")
  if (nrow(df_out) > 0) print(df_out)
  
  # Refit sans outliers ---------------------------------------------------
  if (length(out_ids) > 0) {
    cat("\n---- Refit sans outliers ----\n")
    df_clean <- df_y[-out_ids, , drop = FALSE]
    
    m2 <- lmer(formula1, data = df_clean)
    res2 <- simulateResiduals(m2, refit = FALSE)
    print(summary(m2)); cat("\n")
    print(testUniformity(res2)); print(testDispersion(res2)); print(testOutliers(res2))
    
    ok2 <- try({
      png(png_clean, width = 1200, height = 900, res = 150)
      plot(res2)
      dev.off()
      TRUE
    }, silent = TRUE)
    if (inherits(ok2, "try-error")) message("Plot DHARMa (CLEAN) échoué: ", ok2)
    
    saveRDS(df_clean, rds_clean)
    cat("\nDataFrame sans outliers sauvegardé :", rds_clean, "\n")
  }
  
  cat("\n=== Fin du rapport ===\n")
  invisible(txt_path)
}

# Main code ---------------------------------------------------------------
files <- c(
  "E:/R/04082025_MAIN_QII/Out/GLMM/specific_modulus/specific_modulus_lmer_model_20251030-150511.rds",
  "E:/R/04082025_MAIN_QII/Out/GLMM/maximal_deformation/maximal_deformation_lmer_model_20251030-150506.rds",
  "E:/R/04082025_MAIN_QII/Out/GLMM/density/density_lmer_model_20251030-150513.rds",
  "E:/R/04082025_MAIN_QII/Out/GLMM/young_modulus/young_modulus_lmer_model_20251030-150508.rds",
  "E:/R/04082025_MAIN_QII/Out/GLMM/ultimate_tensile_strength/ultimate_tensile_strength_lmer_model_20251030-150504.rds"
)
responses  <- c("specific_modulus","maximal_deformation","density","young_modulus","ultimate_tensile_strength")
transforms <- c("log","none","log","log","log")

invisible(mapply(function(f, r, t) {
  run_dharma_diag_to_txt(model_rds_path = f,
                         response_name = r,
                         transform = t)
}, files, responses, transforms))
