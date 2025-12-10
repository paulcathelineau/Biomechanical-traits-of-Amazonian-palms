# intraspecific_models_analysis.R ---------------------------------------------------------------

# Formatage écriture scientifique
sci <- function(x) ifelse(is.na(x), NA_character_, formatC(x, format = "e", digits = 2))


# Création de la variable ont (Ontogénie)
add_ont <- function(df_sp, sp_name) {
  
  if (sp_name == "paramaca") {
    
    df_sp %>%
      filter(!length_of_the_longest_rachis_m %in% c("NA", "NACC", "", " ")) %>%
      mutate(
        length_of_the_longest_rachis_m = case_when(
          length_of_the_longest_rachis_m == "NAP" ~ "0",
          TRUE ~ as.character(length_of_the_longest_rachis_m)
        ),
        length_of_the_longest_rachis_m = as.numeric(length_of_the_longest_rachis_m),
        ont = length_of_the_longest_rachis_m
      )
    
  } else {
    
    df_sp %>%
      filter(!height %in% c("NA", "NACC", "", " ")) %>%
      mutate(
        height = case_when(
          height == "NAP" ~ "0",
          TRUE ~ as.character(height)
        ),
        height = as.numeric(height),
        ont = height
      )
  }
}


# Appel et gestion des erreurs lmer et R² Nakagawa
safe_lmer <- function(formula, data, REML = FALSE, contrasts = NULL) {
  tryCatch(
    lmer(formula, data = data, REML = REML, contrasts = contrasts), # Code à exécuter
    error = function(e) NULL                                        # Code à exécuter si une erreur survient
  )
}

safe_r2 <- function(mod) {
  tryCatch({
    r2 <- performance::r2_nakagawa(mod)
    c(
      R2_marginal    = unname(r2$R2_marginal[1]),
      R2_conditional = unname(r2$R2_conditional[1])
    )
  }, error = function(e) c(R2_marginal = NA_real_, R2_conditional = NA_real_))
}

# ----------------------------------------------------------------------
# 6 : Sélection des modèles via AIC + P-value + R² Nakagawa + table
# ----------------------------------------------------------------------

analyze_model <- function(df_sp, sp_name, varname, verbose = FALSE) {
  
  # ---- TEMPLATE STANDARD ----
  empty_row <- tibble(
    species          = sp_name,
    variable         = varname,
    p_model_best     = NA_real_,
    AICc_null        = NA_real_,
    AICc_ontogeny    = NA_real_,
    AICc_site        = NA_real_,
    AICc_both        = NA_real_,
    AICc_full        = NA_real_,
    delta_null       = NA_real_,
    delta_ontogeny   = NA_real_,
    delta_site       = NA_real_,
    delta_both       = NA_real_,
    delta_full       = NA_real_,
    best_AICc_model  = NA_character_,
    modeled          = FALSE,
    R2m_best         = NA_real_,
    R2c_best         = NA_real_
  )
  
  # ---- Vérifications ----
  if (!(varname %in% names(df_sp))) return(empty_row)
  
  df2 <- add_ont(df_sp, sp_name)
  if (nrow(df2) < 10) return(empty_row)
  
  # ---- Définition des modèles ----
  f_null     <- as.formula(paste0(varname, " ~ 1 + (1|base_id)"))
  f_ontogeny <- as.formula(paste0(varname, " ~ ont + (1|base_id)"))
  f_site     <- as.formula(paste0(varname, " ~ site + (1|base_id)"))
  f_both     <- as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
  f_full     <- as.formula(paste0(varname, " ~ site * ont + (1|base_id)"))
  
  # ---- Fit ML pour AICc ----
  m_null_ML     <- safe_lmer(f_null, df2, REML = FALSE)
  m_ontogeny_ML <- safe_lmer(f_ontogeny, df2, REML = FALSE)
  m_site_ML     <- safe_lmer(f_site, df2, REML = FALSE)
  m_both_ML     <- safe_lmer(f_both, df2, REML = FALSE)
  m_full_ML     <- safe_lmer(f_full, df2, REML = FALSE)
  
  mods <- list(
    null     = m_null_ML,
    ontogeny = m_ontogeny_ML,
    site     = m_site_ML,
    both     = m_both_ML,
    full     = m_full_ML
  )
  
  valid <- !vapply(mods, is.null, logical(1))
  if (!any(valid)) return(empty_row)
  
  aic_vec <- sapply(mods[valid], MuMIn::AICc)
  
  best_name <- names(which.min(aic_vec))
  delta_vec <- aic_vec - min(aic_vec)
  
  if (verbose) {
    message("→ ", sp_name, " / ", varname, " | best model : ", best_name)
  }
  
  # ---- p-value vs modèle réduit ----
  best_mod <- mods[[best_name]]
  
  ref_model <- switch(best_name,
                      "null"     = NULL,
                      "ontogeny" = m_null_ML,
                      "site"     = m_null_ML,
                      "both"     = m_null_ML,
                      "full"     = m_both_ML
  )
  
  p_model_best <- tryCatch({
    if (is.null(ref_model)) return(NA_real_)
    an <- anova(ref_model, best_mod, test = "Chisq")
    an$`Pr(>Chisq)`[2]
  }, error = function(e) NA_real_)
  
  # ---- R² marginal & conditionnel ----
  r2_best <- safe_r2(best_mod)
  
  # ---- Diagnostics DHARMa texte (silencieux et propre) ----
  if (!is.null(best_mod)) {
    res_dh <- tryCatch(simulateResiduals(best_mod, n = 400), error = function(e) NULL)
    
    if (!is.null(res_dh)) {
      diag_txt <- capture.output({
        cat("DHARMa diagnostics – ", sp_name, " / ", varname,
            " | modèle : ", best_name, "\n\n")
        
        print(summary(best_mod))
        
        cat("\n--- DHARMa ---\n")
        print(testDispersion(res_dh))
        print(testUniformity(res_dh))
        print(testResiduals(res_dh))
      })
      
      writeLines(
        diag_txt,
        file.path(diag_model_dir,
                  paste0("DHARMa_", sp_name, "_", varname, "_", best_name, ".txt"))
      )
    }
  }
  
  # ---- Tibble résultat ----
  tibble(
    species          = sp_name,
    variable         = varname,
    p_model_best     = p_model_best,
    
    AICc_null        = aic_vec["null"]     %||% NA_real_,
    AICc_ontogeny    = aic_vec["ontogeny"] %||% NA_real_,
    AICc_site        = aic_vec["site"]     %||% NA_real_,
    AICc_both        = aic_vec["both"]     %||% NA_real_,
    AICc_full        = aic_vec["full"]     %||% NA_real_,
    
    delta_null       = delta_vec["null"]     %||% NA_real_,
    delta_ontogeny   = delta_vec["ontogeny"] %||% NA_real_,
    delta_site       = delta_vec["site"]     %||% NA_real_,
    delta_both       = delta_vec["both"]     %||% NA_real_,
    delta_full       = delta_vec["full"]     %||% NA_real_,
    
    best_AICc_model  = best_name,
    modeled          = TRUE,
    R2m_best         = r2_best["R2_marginal"],
    R2c_best         = r2_best["R2_conditional"]
  )
}
