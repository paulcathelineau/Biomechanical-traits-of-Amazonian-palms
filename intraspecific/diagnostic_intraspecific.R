# diagnostic_intraspecific.R ---------------------------------------------------------------

library(tidyverse)
library(lme4)
library(DHARMa)
library(influence.ME)
library(janitor)
library(readxl)

# ----------------------------------------------------------------------
# 3 : Fonction de diagnostic LMM intraspécifique
# ----------------------------------------------------------------------
diagnostic_intra <- function(df_all, response, df_label = NULL,
                             out_dir = diag_out_dir, verbose = TRUE) {
  
  stopifnot(response %in% names(df_all))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # Nom d'espèce pour affichage
  if (!is.null(df_label)) {
    species_title <- df_label
  } else if ("species" %in% names(df_all)) {
    species_title <- paste(unique(df_all$species), collapse = ", ")
  } else {
    species_title <- "Espèce inconnue"
  }
  
  # -----------------------------
  # 1) Filtrage des données
  # -----------------------------
  data_local <- df_all %>%
    filter(!is.na(.data[[response]]), is.finite(.data[[response]])) %>%
    droplevels()
  
  if (!("base_id" %in% names(data_local))) stop("Colonne 'base_id' manquante.")
  if (nrow(data_local) < 10) stop(sprintf("'%s' : pas assez de données pour modéliser.", response))
  
  # -----------------------------
  # 2) Modèle
  # -----------------------------
  fm <- as.formula(paste(response, "~ site + (1|base_id)"))
  m1 <- lmer(fm, data = data_local,
             control = lmerControl(optCtrl = list(maxfun = 2e5)))
  
  # -----------------------------
  # 3) DHARMa
  # -----------------------------
  set.seed(123)
  res_dh <- simulateResiduals(m1, n = 1000, refit = FALSE)
  t_disp <- DHARMa::testDispersion(res_dh)
  t_out  <- DHARMa::testOutliers(res_dh)
  
  # -----------------------------
  # 4) Résidus
  # -----------------------------
  f_all <- fitted(m1)
  r_all <- residuals(m1)
  keep_fr <- is.finite(f_all) & is.finite(r_all)
  f <- f_all[keep_fr]
  r <- r_all[keep_fr]
  
  r_p <- residuals(m1, type = "pearson")
  keep_fp <- is.finite(f_all) & is.finite(r_p)
  f_p <- f_all[keep_fp]
  r_p <- r_p[keep_fp]
  
  # -----------------------------
  # 5) Fichiers de sortie
  # -----------------------------
  stamp  <- format(Sys.time(), "%Y%m%d-%H%M%S")
  subdir <- file.path(out_dir, response)
  dir.create(subdir, recursive = TRUE, showWarnings = FALSE)
  
  fig_comb   <- file.path(subdir, paste0(response, "_DIAG_COMBINED_", stamp, ".png"))
  tests_csv  <- file.path(subdir, paste0(response, "_DHARMa_tests_", stamp, ".csv"))
  report_txt <- file.path(subdir, paste0(response, "_lmer_report_", stamp, ".txt"))
  
  # Export DHARMa tests
  write_csv(tibble(
    test      = c("Dispersion", "Outliers"),
    statistic = c(as.numeric(t_disp$statistic %||% NA), as.numeric(t_out$statistic %||% NA)),
    p_value   = c(as.numeric(t_disp$p.value %||% NA),   as.numeric(t_out$p.value %||% NA)),
    method    = c(as.character(t_disp$method %||% NA),  as.character(t_out$method %||% NA))
  ), tests_csv)
  
  # -----------------------------
  # 6) PLOT COMBINÉ (3 PANELS)
  # -----------------------------
  png(fig_comb, width = 1800, height = 600, res = 150)
  op <- par(no.readonly = TRUE); on.exit({ par(op); dev.off() }, add = TRUE)
  par(mfrow = c(1, 3), mar = c(5, 4, 3, 1))
  
  # (A) Residuals vs Fitted
  if (length(f) >= 3) {
    plot(f, r, pch = 16, cex = 0.7,
         main = paste("Residuals vs Fitted —", response,
                      "\n(Espèce :", species_title, ")"),
         xlab = "Fitted", ylab = "Residuals")
    lines(lowess(f, r), col = "red", lwd = 2)
    abline(h = 0, col = "grey60", lty = 2)
  } else {
    plot.new(); title("Residuals vs Fitted\n(pas assez de points)")
  }
  
  # (B) Scale–Location
  sr <- sqrt(abs(r))
  if (length(sr) >= 3) {
    plot(f, sr, pch = 16, cex = 0.7,
         main = paste("Scale–Location —", response,
                      "\n(Espèce :", species_title, ")"))
    lines(lowess(f, sr), col = "red", lwd = 2)
  } else {
    plot.new(); title("Scale–Location\n(pas assez de points)")
  }
  
  # (C) QQ-uniform DHARMa
  ok_dh <- TRUE
  tryCatch({
    DHARMa::plotQQunif(res_dh,
                       main = paste("DHARMa QQ-uniform —", response,
                                    "\n(Espèce :", species_title, ")"))
  }, error = function(e) ok_dh <<- FALSE)
  if (!ok_dh) plot.new()
  dev.off()
  
  # -----------------------------
  # 7) Rapport texte minimal
  # -----------------------------
  capture.output({
    cat("###############################\n")
    cat("# lmer DIAGNOSTIC\n")
    cat("###############################\n")
    cat("Date : ", stamp, "\n")
    cat("Variable : ", response, "\n")
    cat("Espèce : ", species_title, "\n\n")
    
    cat("---- Summary(lmer) ----\n")
    print(summary(m1))
    
    cat("\n---- DHARMa ----\n")
    cat("Dispersion p = ", as.numeric(t_disp$p.value %||% NA), "\n", sep="")
    cat("Outliers   p = ", as.numeric(t_out$p.value %||% NA), "\n", sep="")
    
    cat("\nFigure combinée : ", fig_comb, "\n")
    cat("DHARMa tests CSV : ", tests_csv, "\n")
  }, file = report_txt)
  
  # -----------------------------
  # 8) Messages console réduits
  # -----------------------------
  if (verbose) {
    t_uni <- tryCatch(DHARMa::testUniformity(res_dh), error=function(e) NULL)
    
    message("\n📊 Diagnostic ", response, " — espèce : ", species_title)
    message("  → Dispersion p = ", round(as.numeric(t_disp$p.value), 4))
    message("  → Outliers   p = ", round(as.numeric(t_out$p.value), 4))
    
    if (!is.null(t_uni))
      message("  → Uniformité KS p = ", round(as.numeric(t_uni$p.value), 4))
    
    message("------------------------------------------------------------")
  }
  
  invisible(list(
    response   = response,
    model      = m1,
    fig_comb   = fig_comb,
    dharma_csv = tests_csv,
    report_txt = report_txt
  ))
}

# ----------------------------------------------------------------------
# 4 : Fonction de diagnostic LMM sur variable transformée
# ----------------------------------------------------------------------

diagnostic_transformed <- function(df_sub, response, df_name, transf_name, transf_fun) {
  
  new_response <- paste0(response, "_", transf_name)
  
  df_t <- df_sub |> mutate("{new_response}" := transf_fun(.data[[response]]))
  
  tryCatch({
    diagnostic_intra(
      df_all   = df_t,
      response = new_response,
      df_label = paste0(df_name, "_", transf_name),
      verbose  = FALSE        # 🔇 pas de sorties console
    )
  }, error = function(e) {
    message("[TRANSF SKIP] ", new_response, " -> ", e$message)
    NULL
  })
}


# ----------------------------------------------------------------------
# 5 : Fonction de diagnostic LME sur variable transformée avec poids 
# ----------------------------------------------------------------------

run_lme_varident <- function(df_sub, resp, df_name) {
  if (!resp %in% names(df_sub)) return(NULL)
  
  data_local <- df_sub |> 
    filter(!is.na(.data[[resp]])) |> 
    droplevels()
  
  if (nrow(data_local) < 10) {
    message("Skip ", resp, " [", df_name, "] : insufficient data")
    return(NULL)
  }
  
  # Covariate
  high_species <- c("sciophilum","oleracea","bacaba","bataua")
  use_high <- all(na.omit(unique(data_local$species)) %in% high_species)
  
  if (use_high) {
    fm_fixed <- as.formula(paste(resp, "~ site + height"))
  } else {
    data_local <- data_local |> mutate(length_r = length_of_the_longest_rachis_m)
    fm_fixed <- as.formula(paste(resp, "~ site + length_r"))
  }
  
  # M0 = modèle simple
  M0 <- tryCatch(
    lme(fixed = fm_fixed, random = ~1|base_id, data = data_local),
    error = function(e) NULL
  )
  
  # M1 = modèle avec variances différentes par site
  M1 <- tryCatch(
    lme(
      fixed   = fm_fixed,
      random  = ~1|base_id,
      weights = varIdent(form = ~1|site),
      data    = data_local
    ),
    error = function(e) NULL
  )
  
  if (is.null(M1)) {
    message("❌ varIdent failed for ", resp, " [", df_name, "]")
    return(NULL)
  }
  
  # Comparison AIC
  a0 <- AIC(M0)
  a1 <- AIC(M1)
  
  message("\n📌 LME varIdent — ", resp, " [", df_name, "]")
  message("AIC(M0) = ", a0)
  message("AIC(M1 varIdent) = ", a1)
  message(ifelse(a1 < a0, "✔ varIdent improves model", "✖ no improvement"))
  
  # Diagnostic plots
  out_dir <- file.path(diag_out_dir, "LME_varIdent", df_name, resp)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  png(file.path(out_dir, "residuals_vs_fitted.png"), 1200, 900)
  plot(fitted(M1), resid(M1), pch=16, main="Residuals vs Fitted (LME varIdent)")
  abline(h=0,lty=2)
  dev.off()
  
  png(file.path(out_dir, "qqplot.png"), 1200, 900)
  qqnorm(resid(M1), main="QQplot residuals (LME varIdent)")
  qqline(resid(M1))
  dev.off()
  
  png(file.path(out_dir, "var_by_site.png"), 1200, 900)
  boxplot(resid(M1) ~ data_local$site, main="Residual spread by site")
  dev.off()
  
  return(list(
    df = df_name,
    response = resp,
    M0 = M0,
    M1 = M1,
    AIC_M0 = a0,
    AIC_M1 = a1
  ))
}