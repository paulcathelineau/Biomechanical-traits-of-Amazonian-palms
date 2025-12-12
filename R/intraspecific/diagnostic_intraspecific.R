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
diagnostic_intra <- function(df_sp, response, sp_name,
                             out_dir = diag_out_dir, verbose = TRUE) {
  
  stopifnot(response %in% names(df_sp))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # -----------------------------
  # 1) Ajout de l'ontogénie via add_ont()
  # -----------------------------
  df2 <- add_ont(df_sp, sp_name)
  
  # Filtrage
  df2 <- df2 %>%
    filter(
      !is.na(.data[[response]]),
      is.finite(.data[[response]]),
      !is.na(ont),
      is.finite(ont)
    )
  
  if (nrow(df2) < 10) {
    stop("Pas assez de données pour modéliser ", response)
  }
  
  # -----------------------------
  # 2) Modèle FULL : site * ont
  # -----------------------------
  fm <- as.formula(paste(response, "~ site * ont + (1|base_id)"))
  
  m1 <- lmer(
    fm,
    data = df2,
    control = lmerControl(optCtrl = list(maxfun = 2e5))
  )
  
  # -----------------------------
  # 3) DHARMa
  # -----------------------------
  set.seed(123)
  res_dh <- simulateResiduals(m1, n = 1000, refit = FALSE)
  t_disp <- DHARMa::testDispersion(res_dh)
  t_out  <- DHARMa::testOutliers(res_dh)
  t_uni  <- tryCatch(DHARMa::testUniformity(res_dh), error = function(e) NULL)
  
  # -----------------------------
  # 4) Résidus
  # -----------------------------
  f <- fitted(m1)
  r <- resid(m1)
  
  # -----------------------------
  # 5) Fichier sortie
  # -----------------------------
  stamp <- format(Sys.time(), "%Y%m%d-%H%M%S")
  subdir <- file.path(out_dir, response)
  dir.create(subdir, TRUE, FALSE)
  
  fig_comb <- file.path(subdir, paste0(response, "_DIAG_", stamp, ".png"))
  tests_csv <- file.path(subdir, paste0(response, "_DHARMa_tests_", stamp, ".csv"))
  report_txt <- file.path(subdir, paste0(response, "_report_", stamp, ".txt"))
  
  # Sauvegarde test DHARMa
  write_csv(
    tibble(
      test = c("Dispersion", "Outliers", "Uniformity"),
      statistic = c(
        as.numeric(t_disp$statistic %||% NA),
        as.numeric(t_out$statistic %||% NA),
        as.numeric(t_uni$statistic %||% NA)
      ),
      p_value = c(
        as.numeric(t_disp$p.value %||% NA),
        as.numeric(t_out$p.value %||% NA),
        as.numeric(t_uni$p.value %||% NA)
      )
    ),
    tests_csv
  )
  
  # -----------------------------
  # 6) PLot combiné
  # -----------------------------
  png(fig_comb, width = 1800, height = 600, res = 150)
  par(mfrow = c(1, 3), mar = c(5,4,3,1))
  
  plot(f, r, pch = 16, cex = .7,
       main = paste("Residuals vs Fitted —", response, "-", sp_name),
       xlab = "Fitted", ylab = "Residuals")
  abline(h=0, col="grey70")
  lines(lowess(f, r), col="red", lwd=2)
  
  sr <- sqrt(abs(r))
  plot(f, sr, pch = 16, cex = .7,
       main = paste("Scale–Location —", response, "-", sp_name),
       xlab="Fitted", ylab="sqrt(|Residuals|)")
  lines(lowess(f, sr), col="red", lwd=2)
  
  DHARMa::plotQQunif(res_dh,
                     main = paste("DHARMa QQ-uniform —", response, "-", sp_name))
  
  dev.off()
  
  # -----------------------------
  # 7) Rapport minimal
  # -----------------------------
  capture.output({
    cat("### DIAGNOSTIC LMM ###\n")
    cat("Espèce :", sp_name, "\n")
    cat("Variable :", response, "\n\n")
    cat("\n--- Summary ---\n")
    print(summary(m1))
    
    cat("\n--- DHARMa ---\n")
    print(t_disp)
    print(t_out)
    print(t_uni)
    
  }, file = report_txt)
  
  # -----------------------------
  # 8) Message console
  # -----------------------------
  if (verbose) {
    message("\n📊 Diagnostic ", response, " — ", sp_name)
    message("  Dispersion p=", round(t_disp$p.value, 4))
    message("  Outliers   p=", round(t_out$p.value, 4))
    if (!is.null(t_uni))
      message("  Uniformity p=", round(t_uni$p.value, 4))
    message("----------------------------------------")
  }
  
  invisible(list(
    model = m1,
    df = df2,
    fig = fig_comb,
    tests = tests_csv
  ))
}


# ----------------------------------------------------------------------
# 4 : Fonction de diagnostic LMM sur variable transformée
# ----------------------------------------------------------------------

diagnostic_transformed <- function(df_sp, response, sp_name,
                                   transf_name, transf_fun) {
  
  # Nouveau nom de variable
  new_response <- paste0(response, "_", transf_name)
  
  # Application de la transformation
  df_t <- df_sp %>%
    mutate("{new_response}" := transf_fun(.data[[response]]))
  
  # Appel du vrai diagnostic
  tryCatch({
    diagnostic_intra(
      df_sp   = df_t,
      response = new_response,
      sp_name = paste0(sp_name, "_", transf_name),
      verbose  = FALSE
    )
  }, error = function(e) {
    message("[TRANSF SKIP] ", new_response, " (", sp_name, ") → ", e$message)
    NULL
  })
}



# ----------------------------------------------------------------------
# 5 : Fonction de diagnostic LME sur variable transformée avec poids 
# ----------------------------------------------------------------------

run_lme_varident <- function(df_sp, resp, sp_name) {
  
  # 1) Vérifications ---------------------------------------------------------
  if (!resp %in% names(df_sp)) return(NULL)
  
  data_local <- df_sp %>%
    filter(!is.na(.data[[resp]])) %>%
    droplevels()
  
  if (nrow(data_local) < 10) {
    message("⏭ Skip ", resp, " [", sp_name, "] : insufficient data")
    return(NULL)
  }
  
  # 2) Ajouter la variable ontogénie (hauteur OU longueur rachis) ------------
  data_local <- add_ont(data_local, sp_name)
  
  if (!("ont" %in% names(data_local))) {
    message("⚠ ont not found after add_ont() for ", sp_name)
    return(NULL)
  }
  
  # 3) Formules des modèles --------------------------------------------------
  # M0 = LME simple sans structure de variance
  f_fixed <- as.formula(paste0(resp, " ~ site * ont"))
  
  M0 <- tryCatch(
    nlme::lme(
      fixed = f_fixed,
      random = ~1 | base_id,
      data = data_local,
      control = nlme::lmeControl(opt = "optim")
    ),
    error = function(e) {
      message("❌ M0 failed for ", resp, " [", sp_name, "]: ", e$message)
      return(NULL)
    }
  )
  
  # M1 = modèle avec hétéroscédasticité par site
  M1 <- tryCatch(
    nlme::lme(
      fixed = f_fixed,
      random = ~1 | base_id,
      weights = nlme::varIdent(form = ~1 | site),
      data = data_local,
      control = nlme::lmeControl(opt = "optim")
    ),
    error = function(e) {
      message("❌ varIdent failed for ", resp, " [", sp_name, "]: ", e$message)
      return(NULL)
    }
  )
  
  # 4) Comparaison AIC -------------------------------------------------------
  a0 <- AIC(M0)
  a1 <- AIC(M1)
  delta <- a1 - a0
  
  message("\n📌 LME varIdent — ", resp, " [", sp_name, "]")
  message("AIC(M0)           = ", round(a0, 2))
  message("AIC(M1 varIdent)  = ", round(a1, 2))
  message("ΔAIC = ", round(delta, 2), 
          ifelse(delta < 0, " ✔ varIdent improves the model", " ✖ no improvement"))
  
  # 5) Diagnostic plots ------------------------------------------------------
  out_dir <- file.path(diag_out_dir, "LME_varIdent", sp_name, resp)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # Plot Residuals vs Fitted
  png(file.path(out_dir, "residuals_vs_fitted.png"), 1200, 900)
  plot(fitted(M1), resid(M1), pch = 16,
       main = paste("Residuals vs Fitted — LME varIdent", "-", sp_name),
       xlab = "Fitted", ylab = "Residuals")
  abline(h = 0, lty = 2)
  dev.off()
  
  # Plot QQplot
  png(file.path(out_dir, "qqplot.png"), 1200, 900)
  qqnorm(resid(M1), main = paste("QQplot residuals — LME varIdent", "-", sp_name))
  qqline(resid(M1))
  dev.off()
  
  # Plot variance by site
  png(file.path(out_dir, "var_by_site.png"), 1200, 900)
  boxplot(resid(M1) ~ data_local$site,
          main = paste("Residual spread by site — LME varIdent", "-", sp_name))
  dev.off()
  
  # 6) Sortie clean ----------------------------------------------------------
  return(list(
    species = sp_name,
    response = resp,
    M0 = M0,
    M1 = M1,
    AIC_M0 = a0,
    AIC_M1 = a1,
    deltaAIC = delta
  ))
}
