# intraspecific_models_analysis.R ---------------------------------------------------------------

# Formatage écriture scientifique
sci <- function(x) ifelse(is.na(x), NA_character_, formatC(x, format = "e", digits = 2))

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

add_significance <- function(p_value) {
  if (is.na(p_value)) {
    return(NA_character_)
  } else if (p_value < 0.001) {
    return("***")
  } else if (p_value < 0.01) {
    return("**")
  } else if (p_value < 0.05) {
    return("*")
  } else {
    return("ns")
  }
}

add_variable_sections <- function(df,
                                  var_col = "variable",
                                  model_col = "model") {
  
  model_levels <- c("null", "site", "ontogeny", "full")
  
  df2 <- df %>%
    mutate(
      !!sym(var_col)   := as.character(!!sym(var_col)),
      !!sym(model_col) := factor(!!sym(model_col), levels = model_levels)
    ) %>%
    arrange(!!sym(var_col), !!sym(model_col))
  
  # ---- Création des sections ----
  out <- purrr::map_dfr(unique(df2[[var_col]]), function(v) {
    
    # Header par variable
    header <- tibble(
      model    = paste0("**", v, "**"),
      K        = NA_real_,
      L        = NA_real_,
      AIC      = NA_real_,
      delta_AIC= NA_real_,
      w        = NA_real_,
      R2m      = NA_real_,
      R2c      = NA_real_,
      P_LRT_star = NA_character_
    )
    
    # Lignes des modèles
    models <- df2 %>%
      filter(.data[[var_col]] == v) %>%
      dplyr::select(model, K, L, AIC, delta_AIC, w, R2m, R2c, P_LRT_star)
    
    bind_rows(header, models)
  })
  
  out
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
    AICc_full        = NA_real_,
    delta_null       = NA_real_,
    delta_ontogeny   = NA_real_,
    delta_site       = NA_real_,
    delta_full       = NA_real_,
    w_null     = NA_real_,
    w_ontogeny = NA_real_,
    w_site     = NA_real_,
    w_full     = NA_real_,
    w_best     = NA_real_,
    best_AICc_model  = NA_character_,
    modeled          = FALSE,
    R2m_best         = NA_real_,
    R2c_best         = NA_real_,
    model_table      = list()
  )
  
  # ---- Vérifications ----
  if (!(varname %in% names(df_sp))) { 
    message(sp_name, " - ", varname, ": variable manquante") 
    return(empty_row) 
  }
  
  df2 <- add_ont(df_sp, sp_name)
  if (nrow(df2) < 10) { 
    message(sp_name, " - ", varname, ": trop peu de données (<10)") 
    return(empty_row) 
  }
  
  # ---- Définition des modèles ----
  f_null     <- as.formula(paste0(varname, " ~ 1 + (1|base_id)"))
  f_ontogeny <- as.formula(paste0(varname, " ~ ont + (1|base_id)"))
  f_site     <- as.formula(paste0(varname, " ~ site + (1|base_id)"))
  f_full     <- as.formula(paste0(varname, " ~ site + ont + (1|base_id)"))
  
  # ---- Fit ML pour AICc ----
  m_null_ML     <- safe_lmer(f_null, df2, REML = FALSE)
  m_ontogeny_ML <- safe_lmer(f_ontogeny, df2, REML = FALSE)
  m_site_ML     <- safe_lmer(f_site, df2, REML = FALSE)
  m_full_ML     <- safe_lmer(f_full, df2, REML = FALSE)
  
  mods <- list(
    null     = m_null_ML,
    ontogeny = m_ontogeny_ML,
    site     = m_site_ML,
    full     = m_full_ML
  )
  
  valid <- !vapply(mods, is.null, logical(1))
  if (!any(valid)) return(empty_row)
  
  # ---- Extraire AIC, delta, poids Akaike, K, L, R2 ----
  model_table <- lapply(mods, function(mod) {
    if (is.null(mod)) return(tibble(
      K = NA_real_, L = NA_real_, AIC = NA_real_, delta_AIC = NA_real_,
      w = NA_real_, R2m = NA_real_, R2c = NA_real_, p_LRT = NA_real_, p_LRT_all = NA_real_
    ))
    
    aic <- MuMIn::AICc(mod)
    K <- length(lme4::fixef(mod)) + length(lme4::VarCorr(mod)) # approximation
    L <- as.numeric(logLik(mod))
    r2 <- safe_r2(mod)
    
    tibble(
      K = K, L = L, AIC = aic, delta_AIC = NA_real_, w = NA_real_,
      R2m = r2["R2_marginal"], R2c = r2["R2_conditional"], 
      p_LRT = NA_real_, p_LRT_all = NA_real_
    )
  }) |> bind_rows(.id = "model")
  
  # Calcul delta AIC et poids Akaike
  model_table$delta_AIC <- model_table$AIC - min(model_table$AIC, na.rm = TRUE)
  w_vec <- exp(-0.5 * model_table$delta_AIC)
  model_table$w <- w_vec / sum(w_vec, na.rm = TRUE)
  
  # ---- Choix du meilleur modèle ----
  best_name <- model_table$model[which.min(model_table$AIC)]
  best_mod <- mods[[best_name]]
  
  # ---- p-values LRT pour le meilleur modèle vs null ----
  p_model_best <- if (best_name == "null") {
    1
  } else {
    tryCatch({
      an <- anova(m_null_ML, best_mod, test = "Chisq")
      an$`Pr(>Chisq)`[2]
    }, error = function(e) NA_real_)
  }
  
  # ---- p-values LRT pour tous les modèles vs null ----
  p_LRT_all_vec <- sapply(names(mods), function(mn) {
    if (mn == "null" || is.null(mods[[mn]])) {
      NA_real_
    } else {
      tryCatch({
        an <- anova(m_null_ML, mods[[mn]], test = "Chisq")
        an$`Pr(>Chisq)`[2]
      }, error = function(e) NA_real_)
    }
  })
  
  # # Injection dans model_table
  # model_table <- model_table %>%
  #   mutate(
  #     p_LRT_all = p_LRT_all_vec[model],
  #     p_LRT     = if_else(model == best_name, p_model_best, NA_real_)
  #   )
  # Injection dans model_table
  model_table <- model_table %>%
    mutate(
      p_LRT_all = p_LRT_all_vec[model],
      p_LRT     = if_else(model == best_name, p_model_best, NA_real_),
      P_LRT_star = ifelse(
        !is.na(p_LRT_all),
        paste0(sci(p_LRT_all), " ", sapply(p_LRT_all, add_significance)),
        NA_character_
      )
    )
  
  
  # ---- Verbose ----
  if (verbose) message("→ ", sp_name, " / ", varname, " | best model : ", best_name)
  
  # ---- Tibble final ----
  tibble(
    species          = sp_name,
    variable         = varname,
    p_model_best     = p_model_best,
    
    AICc_null        = model_table$AIC[model_table$model == "null"],
    AICc_ontogeny    = model_table$AIC[model_table$model == "ontogeny"],
    AICc_site        = model_table$AIC[model_table$model == "site"],
    AICc_full        = model_table$AIC[model_table$model == "full"],
    
    delta_null       = model_table$delta_AIC[model_table$model == "null"],
    delta_ontogeny   = model_table$delta_AIC[model_table$model == "ontogeny"],
    delta_site       = model_table$delta_AIC[model_table$model == "site"],
    delta_full       = model_table$delta_AIC[model_table$model == "full"],
    
    w_null           = model_table$w[model_table$model == "null"],
    w_ontogeny       = model_table$w[model_table$model == "ontogeny"],
    w_site           = model_table$w[model_table$model == "site"],
    w_full           = model_table$w[model_table$model == "full"],
    
    w_best           = model_table$w[model_table$model == best_name],
    best_AICc_model  = best_name,
    modeled          = TRUE,
    R2m_best         = model_table$R2m[model_table$model == best_name],
    R2c_best         = model_table$R2c[model_table$model == best_name],
    model_table      = list(model_table)
  )
}
