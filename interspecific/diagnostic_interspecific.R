# diagnostic_interspecific.R ---------------------------------------------------------------

library(tidyverse)
library(lme4)
library(DHARMa)
library(influence.ME)
library(janitor)
library(readxl)

# ----------------------------------------------------------------------
# 2 : Fonction de diagnostic LMM interspécifique
# ----------------------------------------------------------------------

diagnostic_inter <- function(df_all, response, out_dir = diag_out_dir, verbose = FALSE) {
  
  stopifnot(response %in% names(df_all))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # 1) Filtrage
  data_local <- df_all %>%
    filter(!is.na(.data[[response]]), is.finite(.data[[response]])) %>%
    droplevels()
  
  # 2) Vérifications minimales
  if (!("species" %in% names(data_local) && "base_id" %in% names(data_local))) {
    stop("Colonnes requises manquantes : species / base_id")
  }
  if (nrow(data_local) < 10 || nlevels(data_local$species) < 2) {
    stop(sprintf("'%s' : pas assez de données ou < 2 niveaux species", response))
  }
  
  # 3) Modèle
  fm <- as.formula(paste(response, "~ species + (1|base_id)"))
  m1 <- lmer(fm, data = data_local,
             control = lmerControl(optCtrl = list(maxfun = 2e5)))
  
  # 4) DHARMa
  set.seed(123)
  res_dh <- simulateResiduals(m1, n = 1000, refit = FALSE)
  t_disp <- DHARMa::testDispersion(res_dh)
  t_out  <- DHARMa::testOutliers(res_dh)
  
  # 5) Résidus
  f_all <- fitted(m1)
  r_all <- residuals(m1)
  keep_fr <- is.finite(f_all) & is.finite(r_all)
  f <- f_all[keep_fr]
  r <- r_all[keep_fr]
  
  r_pear <- residuals(m1, type = "pearson")
  keep_fp <- is.finite(f_all) & is.finite(r_pear)
  f_p <- f_all[keep_fp]
  r_p <- r_pear[keep_fp]
  
  # 6) Sorties
  stamp  <- format(Sys.time(), "%Y%m%d-%H%M%S")
  subdir <- file.path(out_dir, response)
  dir.create(subdir, TRUE, FALSE)
  
  fig_comb   <- file.path(subdir, paste0(response, "_DIAG_", stamp, ".png"))
  tests_csv  <- file.path(subdir, paste0(response, "_DHARMa_tests_", stamp, ".csv"))
  report_txt <- file.path(subdir, paste0(response, "_report_", stamp, ".txt"))
  fig_stud   <- file.path(subdir, paste0(response, "_Pearson_", stamp, ".png"))
  
  # 7) Enregistrement tests DHARMa
  write_csv(tibble(
    test      = c("Dispersion", "Outliers"),
    statistic = c(as.numeric(t_disp$statistic %||% NA),
                  as.numeric(t_out$statistic %||% NA)),
    p_value   = c(as.numeric(t_disp$p.value %||% NA),
                  as.numeric(t_out$p.value %||% NA)),
    method    = c(as.character(t_disp$method %||% NA),
                  as.character(t_out$method %||% NA))
  ), tests_csv)
  
  # ------------------------------
  # 8) PLOT combiné (3 graphes)
  # ------------------------------
  png(fig_comb, width = 1800, height = 600, res = 150)
  op <- par(no.readonly = TRUE); on.exit({ par(op); dev.off() }, add = TRUE)
  par(mfrow = c(1,3), mar = c(5,4,3,1))
  
  # A) Residuals vs Fitted
  if (length(f) >= 3) {
    plot(f, r, pch = 16, cex = 0.7,
         main = paste("Residuals vs Fitted\nVariable :", response),
         xlab = "Fitted", ylab = "Residuals")
    lines(lowess(f, r), col = "red", lwd = 2)
    abline(h = 0, col = "grey60", lty = 2)
  } else { plot.new(); title("Residuals vs Fitted\n(Insuffisant)") }
  
  # B) Scale-location
  sr <- sqrt(abs(r))
  if (length(sr) >= 3) {
    plot(f, sr, pch = 16, cex = 0.7,
         main = paste("Scale–Location\nVariable :", response),
         xlab = "Fitted", ylab = "sqrt(|Residuals|)")
    lines(lowess(f, sr), col = "red", lwd = 2)
  } else { plot.new(); title("Scale–Location\n(Insuffisant)") }
  
  # C) DHARMa QQ-uniform
  tryCatch(
    DHARMa::plotQQunif(res_dh,
                       main = paste("DHARMa QQ-uniform\nVariable :", response)),
    error = function(e) { plot.new(); title("QQ-uniform indisponible") }
  )
  dev.off()
  
  # ------------------------------
  # 9) Résidus de Pearson
  # ------------------------------
  png(fig_stud, width = 1200, height = 800, res = 140)
  if (length(f_p) >= 3) {
    plot(f_p, r_p, pch = 16, cex = 0.7,
         main = paste("Pearson residuals\nVariable :", response),
         xlab = "Fitted values", ylab = "Pearson residuals")
    abline(h = 0, col = "grey60",  lty = 2)
    abline(h = c(-2,2), col = "orange", lty = 2)
    abline(h = c(-3,3), col = "red",    lty = 2)
  } else {
    plot.new(); title("Pearson residuals\n(Insuffisant)")
  }
  dev.off()
  
  # ------------------------------
  # 10) Rapport texte
  # ------------------------------
  capture.output({
    cat("### DIAGNOSTIC LMER (INTERSPECIFIQUE) ###\n")
    cat("Variable :", response, "\n")
    cat("Date :", stamp, "\n\n")
    print(summary(m1))
    cat("\n--- Tests DHARMa ---\n")
    print(t_disp); print(t_out)
    cat("\nFichiers :\n -", fig_comb, "\n -", fig_stud, "\n -", tests_csv, "\n")
  }, file = report_txt)
  
  # ------------------------------
  # 11) Sortie console (si verbose)
  # ------------------------------
  if (verbose) {
    t_uni <- tryCatch(DHARMa::testUniformity(res_dh), error = function(e) NULL)
    message("\n📊 Variable :", response)
    if (!is.null(t_uni)) message("  → Uniformité :", round(t_uni$p.value, 4))
    message("  → Dispersion :", round(t_disp$p.value, 4))
    message("  → Outliers   :", round(t_out$p.value, 4))
    message("-------------------------------------------")
  }
  
  invisible(list(
    response   = response,
    model      = m1,
    fig_comb   = fig_comb,
    fig_stud   = fig_stud,
    dharma_csv = tests_csv,
    report_txt = report_txt
  ))
}
