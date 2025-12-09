# ----------------------------------------------------------------------------
# Auteur : Paul Cathelineau
# Date : 29-10-2025
# Objectifs :
#   - Analyser les données biomécaniques
#   - Analyse des modèles LMM :
#     - Outliers 
#     - Homoscédasticité
#     - Sauvegarde modele global rds
# ----------------------------------------------------------------------------


################################################################################
# Librairies et répertoire de travail
################################################################################
library(tidyverse)
library(readxl)
library(janitor)
library(lme4)
library(DHARMa)
library(influence.ME)
library(readr)

# Chemins et dossiers
setwd("E:/R/04082025_MAIN_QII/Data/")
xls_file <- "2025-10-06 Biomechanics data.xlsx"
diag_out_dir <- file.path(getwd(), "interspe_lmer_diagnostics")
dir.create(diag_out_dir, recursive = TRUE, showWarnings = FALSE)

################################################################################
# Import et mise en forme des données
################################################################################

morpho <- read_excel(xls_file, sheet = 1) |> clean_names()
biomech <- read_excel(xls_file, sheet = 2) |> clean_names()

# Nettoyage des identifiants
morpho2 <- morpho |>
  mutate(base_id = gsub("-", "_", non_redundant_palm_id, fixed = TRUE))

biomech2 <- biomech |>
  mutate(
    base_id = sub("_(\\d+)$", "", sample_id),
    replica = as.integer(sub(".*_(\\d+)$", "\\1", sample_id))
  )

# Fusion des données
df <- biomech2 |>
  left_join(morpho2, by = "base_id", suffix = c("_bio", "_morpho")) |>
  mutate(
    base_id = factor(base_id),
    species = factor(species),
    site = factor(site)
  ) |>
  dplyr::select(sample_id, base_id, replica, everything())

################################################################################
# Fonctions utilitaires
################################################################################
`%||%` <- function(a, b) if (!is.null(a)) a else b

.cooks_threshold <- function(n_groups) {
  ifelse(is.na(n_groups) || n_groups <= 0, Inf, 4/n_groups)
}

################################################################################
# Diagnostic LMM : plot combiné, homoscédasticité, outliers
################################################################################

diagnostic <- function(df_all, response, out_dir = diag_out_dir) {
  stopifnot(response %in% names(df_all))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # 1) Filtrage des données (local, pas de <<-)
  data_local <- df_all |>
    dplyr::filter(!is.na(.data[[response]]), is.finite(.data[[response]])) |>
    droplevels()
  
  # 2) Vérifications
  if (!all(c("species", "base_id") %in% names(data_local))) {
    stop("Colonnes requises manquantes : 'species' et/ou 'base_id'.")
  }
  if (nrow(data_local) < 10 || nlevels(data_local$species) < 2) {
    stop(sprintf("'%s' : pas assez de données ou <2 niveaux 'species'.", response))
  }
  
  # 3) Modèle
  fm <- as.formula(paste(response, "~ species + (1|base_id)"))
  m1 <- lmer(fm, data = data_local, control = lmerControl(optCtrl = list(maxfun = 2e5)))
  
  # 4) DHARMa
  set.seed(123)
  res_dh <- simulateResiduals(m1, n = 1000, refit = FALSE)
  t_disp <- DHARMa::testDispersion(res_dh)
  t_out  <- DHARMa::testOutliers(res_dh)
  
  # 5) Cook's distance par base_id
  cooks_tbl <- tryCatch({
    infl <- influence.ME::influence(m1, group = "base_id")
    cd   <- influence.ME::cooks.distance(infl)
    tibble(base_id = names(cd), cooks_distance = as.numeric(cd)) |>
      arrange(desc(cooks_distance))
  }, error = function(e) tibble(base_id = character(0), cooks_distance = numeric(0)))
  
  thr <- .cooks_threshold(dplyr::n_distinct(data_local$base_id))
  cooks_tbl <- cooks_tbl |>
    mutate(flag_influential = cooks_distance > thr)
  
  # 6) Pré-calculs pour plots
  f_all <- fitted(m1)
  r_all <- residuals(m1)
  keep_fr <- is.finite(f_all) & is.finite(r_all)
  f <- f_all[keep_fr]
  r <- r_all[keep_fr]
  
  # Résidus de Pearson (définir AVANT de s’en servir)
  r_pear_all <- residuals(m1, type = "pearson")
  keep_fp <- is.finite(f_all) & is.finite(r_pear_all)
  f_p <- f_all[keep_fp]
  r_p <- r_pear_all[keep_fp]
  
  # Indices influents
  mf <- tryCatch(lme4::getME(m1, "frame"), error = function(e) NULL)
  idx_influential <- integer(0)
  if (!is.null(mf) && nrow(cooks_tbl) > 0) {
    inf_ids <- cooks_tbl$base_id[cooks_tbl$flag_influential]
    if (length(inf_ids)) {
      idx_influential <- which(mf$base_id %in% inf_ids)
      idx_influential <- idx_influential[idx_influential <= length(f_all)]
    }
  }
  
  # 7) Fichiers de sortie
  stamp  <- format(Sys.time(), "%Y%m%d-%H%M%S")
  subdir <- file.path(out_dir, response)
  dir.create(subdir, recursive = TRUE, showWarnings = FALSE)
  
  fig_comb   <- file.path(subdir, paste0(response, "_lmer_DIAG_COMBINED_", stamp, ".png"))
  tests_csv  <- file.path(subdir, paste0(response, "_DHARMa_tests_", stamp, ".csv"))
  cooks_csv  <- file.path(subdir, paste0(response, "_cooks_distance_", stamp, ".csv"))
  report_txt <- file.path(subdir, paste0(response, "_lmer_report_", stamp, ".txt"))
  fig_cooks  <- file.path(subdir, paste0(response, "_CooksDistance_", stamp, ".png"))
  fig_stud   <- file.path(subdir, paste0(response, "_PearsonResiduals_", stamp, ".png"))
  
  # 8) Exports CSV
  write_csv(tibble(
    test      = c("Dispersion", "Outliers"),
    statistic = c(as.numeric(t_disp$statistic %||% NA), as.numeric(t_out$statistic %||% NA)),
    p_value   = c(as.numeric(t_disp$p.value %||% NA),   as.numeric(t_out$p.value %||% NA)),
    method    = c(as.character(t_disp$method %||% NA),  as.character(t_out$method %||% NA))
  ), tests_csv)
  write_csv(cooks_tbl, cooks_csv)
  
  # 9) Plot combiné
  png(fig_comb, width = 1800, height = 600, res = 150)
  op <- par(no.readonly = TRUE); on.exit({ par(op); dev.off() }, add = TRUE)
  par(mfrow = c(1, 3), mar = c(5, 4, 3, 1))
  
  # (1) Residuals vs Fitted
  if (length(f) >= 3) {
    plot(f, r, pch = 16, cex = 0.7,
         main = "Residuals vs Fitted", xlab = "Fitted", ylab = "Residuals")
    lines(lowess(f, r), col = "red", lwd = 2)
    abline(h = 0, col = "grey60", lty = 2)
    if (length(idx_influential) > 0) {
      ki <- keep_fr
      points(f_all[idx_influential & ki], r_all[idx_influential & ki],
             pch = 1, cex = 1.1, col = "red")
      legend("topleft", bty = "n",
             legend = sprintf("Cook's > %.3f", thr), text.col = "red")
    }
  } else {
    plot.new(); title("Residuals vs Fitted\n(pas assez de points valides)")
  }
  
  # (2) Scale–Location
  sr <- sqrt(abs(r))
  if (length(sr) >= 3) {
    plot(f, sr, pch = 16, cex = 0.7,
         main = "Scale–Location", xlab = "Fitted", ylab = "sqrt(|Residuals|)")
    lines(lowess(f, sr), col = "red", lwd = 2)
  } else {
    plot.new(); title("Scale–Location\n(pas assez de points valides)")
  }
  
  # (3) DHARMa QQ-uniform
  ok_dh <- TRUE
  tryCatch({ DHARMa::plotQQunif(res_dh, main = "DHARMa QQ-uniform") },
           error = function(e) { ok_dh <<- FALSE })
  if (!ok_dh) { plot.new(); title("DHARMa QQ-uniform\n(plot indisponible)") }
  dev.off()
  
  # 10) Plot Cook's distance
  png(fig_cooks, width = 1200, height = 800, res = 140)
  if (nrow(cooks_tbl) > 0) {
    many_groups <- nrow(cooks_tbl) > 40
    cooks_plot_tbl <- if (many_groups) dplyr::slice_head(cooks_tbl, n = 20) else cooks_tbl
    bar_cols <- ifelse(cooks_plot_tbl$flag_influential, "red", "grey70")
    barplot(cooks_plot_tbl$cooks_distance,
            names.arg = cooks_plot_tbl$base_id,
            las = 2, cex.names = if (many_groups) 0.7 else 0.8,
            col = bar_cols, border = NA,
            main = sprintf("Cook's Distance by base_id — %s", response),
            ylab = "Cook's distance")
    abline(h = thr, col = "red", lty = 2)
    legend("topright",
           legend = c(sprintf("Threshold = %.3f", thr), "Influential > threshold"),
           text.col = c("red", "red"), bty = "n")
    if (many_groups) {
      mtext("Top 20 groupes les plus influents (triés décroissant)", side = 3, line = 0.5, cex = 0.9)
    }
  } else {
    plot.new(); title("Cook's Distance\n(non disponible / tous NA)")
  }
  dev.off()
  
  # 11) Plot résidus de Pearson
  png(fig_stud, width = 1200, height = 800, res = 140)
  if (length(f_p) >= 3) {
    plot(f_p, r_p, pch = 16, cex = 0.7,
         main = sprintf("Pearson Residuals — %s", response),
         xlab = "Fitted values", ylab = "Pearson residuals")
    abline(h = 0, col = "grey60", lty = 2)
    abline(h = c(-2, 2), col = "orange", lty = 2)
    abline(h = c(-3, 3), col = "red", lty = 2)
    lab_idx <- which(abs(r_p) > 3)
    if (length(lab_idx) && !is.null(mf) && "sample_id" %in% names(mf)) {
      labs <- mf$sample_id[keep_fp][lab_idx]
      text(f_p[lab_idx], r_p[lab_idx], labels = labs, pos = 3, cex = 0.7, col = "red")
    }
    legend("topright", legend = c("|r|>2", "|r|>3"), col = c("orange", "red"), lty = 2, bty = "n")
  } else {
    plot.new(); title("Pearson residuals\n(pas assez de points)")
  }
  dev.off()
  
  # 12) Rapport texte
  capture.output({
    cat("###############################\n")
    cat("# lmer DIAGNOSTIC (step 1)\n")
    cat("###############################\n")
    cat("Date/heure : ", stamp, "\n")
    cat("Response   : ", response, "\n\n")
    cat("---- Summary(lmer) ----\n"); print(summary(m1))
    cat("\n---- DHARMa ----\n")
    cat("Dispersion  : stat=", as.numeric(t_disp$statistic %||% NA),
        " p=", as.numeric(t_disp$p.value %||% NA), "\n", sep = "")
    cat("Outliers    : stat=", as.numeric(t_out$statistic %||% NA),
        " p=", as.numeric(t_out$p.value %||% NA), "\n", sep = "")
    cat("\nCook's distance : seuil indicatif = ", sprintf("%.3f", thr), "\n", sep = "")
    cat("Top influents (si > seuil) :\n")
    print(cooks_tbl |> dplyr::filter(flag_influential) |> head(10))
    cat("\nFichiers :\n")
    cat(" - Figure     : ", fig_comb,   "\n", sep = "")
    cat(" - DHARMa CSV : ", tests_csv,  "\n", sep = "")
    cat(" - Cook's CSV : ", cooks_csv,  "\n", sep = "")
    cat(" - Cooks fig  : ", fig_cooks,  "\n", sep = "")
    cat(" - Stud fig   : ", fig_stud,   "\n", sep = "")
  }, file = report_txt)
  
  # 13) Messages console
  t_uni <- tryCatch(DHARMa::testUniformity(res_dh), error = function(e) NULL)
  
  message("\n📊 Diagnostic pour ", response, ":")
  if (!is.null(t_uni)) {
    message("  → DHARMa KS Uniformité  p = ", round(as.numeric(t_uni$p.value), 4))
  }
  message("  → DHARMa Dispersion     p = ", round(as.numeric(t_disp$p.value), 4))
  message("  → DHARMa Outliers        p = ", round(as.numeric(t_out$p.value), 4))
  message("  → Seuil Cook’s = ", sprintf("%.3f", thr),
          " | Groupes influents : ", sum(cooks_tbl$flag_influential))
  message("------------------------------------------------------------")
  
  # 14) Sauvegarde & retour
  invisible(list(
    response   = response,
    model      = m1,
    fig_comb   = fig_comb,
    fig_cooks  = fig_cooks,
    fig_stud   = fig_stud,
    dharma_csv = tests_csv,
    cooks_csv  = cooks_csv,
    report_txt = report_txt
  ))
}


################################################################################
# Boucle sur les variables réponse
################################################################################
responses <- c(
  "ultimate_tensile_strength",
  "maximal_deformation",
  "young_modulus",
  "specific_modulus",
  "density"
)

diag_index <- purrr::map(responses, function(resp) {
  tryCatch(diagnostic(df, resp), error = function(e) {
    message("[DIAG SKIP] ", resp, " -> ", e$message)
    NULL
  })
}) |> purrr::compact()

diag_tbl <- purrr::map_df(diag_index, function(x) {
  tibble::tibble(
    response   = x$response,
    fig_comb   = x$fig_comb,
    dharma_csv = x$dharma_csv,
    cooks_csv  = x$cooks_csv,
    report_txt = x$report_txt
  )
})


diag_index_csv <- file.path(diag_out_dir, "lmer_diagnostic_index.csv")
readr::write_csv(diag_tbl, diag_index_csv)
print(diag_tbl)
cat("\nIndex écrit dans : ", diag_index_csv, "\n", sep = "")

################################################################################
# RDS GLOBAL : tous les modèles lmer dans un seul fichier
################################################################################

# Récupérer les modèles dans une liste
all_models <- purrr::map(diag_index, "model")
names(all_models) <- purrr::map_chr(diag_index, "response")

# Objet global contenant :
#  - models : liste des modèles lmer par variable réponse
#  - diag_index : table des chemins de figures / CSV / rapports
global_object <- list(
  models     = all_models,
  diag_index = diag_tbl
)

global_rds <- file.path(diag_out_dir, "interspe_lmer_models.rds")
saveRDS(global_object, global_rds)

cat("✅ Fichier RDS global écrit dans : ", global_rds, "\n", sep = "")
