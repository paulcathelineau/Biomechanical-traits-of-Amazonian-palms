# ============================================================================
# intraspecific_models_analysis.R
# ----------------------------------------------------------------------------
# ROLE   : Per-species model selection (site / ontogeny effects).
#          Library sourced by main_intraspecific.R (PART 3).
# PROVIDES
#   analyze_model(df_sp, sp_name, varname_raw, varname_model, verbose)
#       Fit the 4 candidate LMMs (null, ontogeny, site, full) on the cleaned,
#       transformed data, rank them by AICc, compute Akaike weights, Nakagawa
#       R2 (REML refit) and partial LRT p-values (site | ontogeny and
#       ontogeny | site).
#   add_variable_sections()  arrange a model table with per-variable headers
#   safe_lmer(), safe_r2(), add_significance(), sci()  small helpers
#
# NOTES
#   Models are fitted on the CLEANED data (df_clean from diagnostic_intra,
#   after DHARMa outlier removal) and on the TRANSFORMED response
#   (response_model, e.g. "log_density"). The raw name is kept only for
#   display. AICc and LRT use ML fits (required to compare nested models with
#   different fixed effects); Nakagawa R2 uses the REML refit of each model.
# REQUIRES : tidyverse, lme4, MuMIn, performance.
# ============================================================================

# Scientific-notation formatting
sci <- function(x) ifelse(is.na(x), NA_character_, formatC(x, format = "e", digits = 2))

# lmer wrapper with error handling
safe_lmer <- function(formula, data, REML = FALSE, contrasts = NULL) {
  tryCatch(
    lmer(formula, data = data, REML = REML, contrasts = contrasts),
    error = function(e) NULL
  )
}

# Nakagawa R2 wrapper with error handling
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

  # ---- Build the per-variable sections ----
  out <- purrr::map_dfr(unique(df2[[var_col]]), function(v) {

    # Header row per variable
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

    # Model rows
    models <- df2 %>%
      filter(.data[[var_col]] == v) %>%
      dplyr::select(model, K, L, AIC, delta_AIC, w, R2m, R2c, P_LRT_star)

    bind_rows(header, models)
  })

  out
}

# ----------------------------------------------------------------------
# Model selection via AICc + LRT p-values + Nakagawa R2
# ----------------------------------------------------------------------
# Arguments:
#   df_sp         : ALREADY CLEANED data.frame (df_clean) that ALREADY has the
#                    `ont` column (both produced by diagnostic_intra() upstream,
#                    so add_ont() is not repeated here).
#   varname_raw   : name of the RAW variable (e.g. "density"), used only for
#                    display / tables / the "variable" column.
#   varname_model : name of the TRANSFORMED variable actually modelled
#                    (e.g. "log_density"), used in the lmer formulas. May equal
#                    varname_raw when no transformation is applied
#                    (maximum_strain case).
analyze_model <- function(df_sp, sp_name, varname_raw, varname_model, verbose = FALSE) {

  # ---- STANDARD TEMPLATE ----
  empty_row <- tibble(
    species          = sp_name,
    variable         = varname_raw,
    variable_model   = varname_model,
    p_model_best     = NA_real_,
    p_site_effect        = NA_real_,
    p_site_effect_test   = NA_character_,
    p_ontogeny_effect        = NA_real_,
    p_ontogeny_effect_test   = NA_character_,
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

  # ---- Checks ----
  if (!is.data.frame(df_sp) || nrow(df_sp) == 0) {
    message(sp_name, " - ", varname_raw, ": df_sp empty or invalid")
    return(empty_row)
  }

  if (!(varname_model %in% names(df_sp))) {
    message(
      sp_name, " - ", varname_raw,
      ": modelled variable '", varname_model, "' absent from the cleaned data"
    )
    return(empty_row)
  }

  if (!("ont" %in% names(df_sp))) {
    message(sp_name, " - ", varname_raw, ": 'ont' column missing (expected from diagnostic_intra())")
    return(empty_row)
  }

  df2 <- df_sp

  if (nrow(df2) < 10) {
    message(sp_name, " - ", varname_raw, ": too few cleaned observations (<10)")
    return(empty_row)
  }

  # ---- Model definitions (on the TRANSFORMED variable) ----
  f_null     <- as.formula(paste0(varname_model, " ~ 1 + (1|base_id)"))
  f_ontogeny <- as.formula(paste0(varname_model, " ~ ont + (1|base_id)"))
  f_site     <- as.formula(paste0(varname_model, " ~ site + (1|base_id)"))
  f_full     <- as.formula(paste0(varname_model, " ~ site + ont + (1|base_id)"))

  # ---- ML fits for AICc ----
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

  # ---- REML refit of the 4 models, ONLY for R2 --------------------------
  # AICc and LRT must be computed on ML fits (required to compare nested
  # models with different fixed effects). But ML variance components are
  # biased low (especially at small n) -> Nakagawa R2 is computed on the
  # REML refit of each model.
  mods_REML <- list(
    null     = if (!is.null(m_null_ML))     safe_lmer(f_null,     df2, REML = TRUE) else NULL,
    ontogeny = if (!is.null(m_ontogeny_ML)) safe_lmer(f_ontogeny, df2, REML = TRUE) else NULL,
    site     = if (!is.null(m_site_ML))     safe_lmer(f_site,     df2, REML = TRUE) else NULL,
    full     = if (!is.null(m_full_ML))     safe_lmer(f_full,     df2, REML = TRUE) else NULL
  )

  # ---- Extract AIC (ML), delta, Akaike weights, K, L (ML) / R2 (REML) ---
  model_table <- purrr::imap(mods, function(mod, mn) {
    if (is.null(mod)) return(tibble(
      K = NA_real_, L = NA_real_, AIC = NA_real_, delta_AIC = NA_real_,
      w = NA_real_, R2m = NA_real_, R2c = NA_real_, p_LRT = NA_real_, p_LRT_all = NA_real_
    ))

    aic <- MuMIn::AICc(mod)
    K <- length(lme4::fixef(mod)) + length(lme4::VarCorr(mod)) # approximation
    L <- as.numeric(logLik(mod))

    # R2 from the corresponding REML model (fallback on ML if the REML refit
    # failed, so the row is not lost)
    mod_for_r2 <- if (!is.null(mods_REML[[mn]])) mods_REML[[mn]] else mod
    r2 <- safe_r2(mod_for_r2)

    tibble(
      K = K, L = L, AIC = aic, delta_AIC = NA_real_, w = NA_real_,
      R2m = r2["R2_marginal"], R2c = r2["R2_conditional"],
      p_LRT = NA_real_, p_LRT_all = NA_real_
    )
  }) |> bind_rows(.id = "model")

  # Delta AIC and Akaike weights
  model_table$delta_AIC <- model_table$AIC - min(model_table$AIC, na.rm = TRUE)
  w_vec <- exp(-0.5 * model_table$delta_AIC)
  model_table$w <- w_vec / sum(w_vec, na.rm = TRUE)

  # ---- Best model ----
  best_name <- model_table$model[which.min(model_table$AIC)]
  best_mod <- mods[[best_name]]

  # ---- LRT p-value for the best model vs null ----
  p_model_best <- if (best_name == "null") {
    1
  } else {
    tryCatch({
      an <- anova(m_null_ML, best_mod, test = "Chisq")
      an$`Pr(>Chisq)`[2]
    }, error = function(e) NA_real_)
  }

  # ---- LRT p-values for all models vs null ----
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

  # --------------------------------------------------------------------
  # PARTIAL LRT p-values for the SITE and ONTOGENY effects
  # --------------------------------------------------------------------
  # These are the p-values to report for the significance of the site effect
  # in text (e.g. "Site effects were significant in O. bacaba (p = ...)"),
  # because they isolate the site contribution AFTER accounting for ontogeny
  # (and vice-versa), rather than comparing a raw "site" model to the null
  # (which confounds potentially correlated site and ontogeny effects).
  #
  # p_site_effect     : full (site+ont) vs ontogeny  -> site effect given ontogeny
  # p_ontogeny_effect : full (site+ont) vs site      -> ontogeny effect given site
  #
  # If "full" or one of the nested models failed to converge, fall back on the
  # comparison to the null model (site vs null / ontogeny vs null), recorded
  # in *_test.

  p_site_effect <- NA_real_
  p_site_effect_test <- NA_character_

  if (!is.null(m_full_ML) && !is.null(m_ontogeny_ML)) {
    p_site_effect <- tryCatch({
      an <- anova(m_ontogeny_ML, m_full_ML, test = "Chisq")
      an$`Pr(>Chisq)`[2]
    }, error = function(e) NA_real_)
    p_site_effect_test <- "full_vs_ontogeny"
  } else if (!is.null(m_site_ML)) {
    p_site_effect <- p_LRT_all_vec[["site"]]
    p_site_effect_test <- "site_vs_null (fallback)"
  }

  p_ontogeny_effect <- NA_real_
  p_ontogeny_effect_test <- NA_character_

  if (!is.null(m_full_ML) && !is.null(m_site_ML)) {
    p_ontogeny_effect <- tryCatch({
      an <- anova(m_site_ML, m_full_ML, test = "Chisq")
      an$`Pr(>Chisq)`[2]
    }, error = function(e) NA_real_)
    p_ontogeny_effect_test <- "full_vs_site"
  } else if (!is.null(m_ontogeny_ML)) {
    p_ontogeny_effect <- p_LRT_all_vec[["ontogeny"]]
    p_ontogeny_effect_test <- "ontogeny_vs_null (fallback)"
  }

  # Inject into model_table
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
  if (verbose) {
    message(
      "-> ", sp_name, " / ", varname_raw,
      " (modelled on ", varname_model, ")",
      " | n = ", nrow(df2),
      " | best model: ", best_name
    )
  }

  # ---- Final tibble ----
  tibble(
    species          = sp_name,
    variable         = varname_raw,
    variable_model   = varname_model,
    p_model_best     = p_model_best,

    # p-values for the significance of the site / ontogeny effects
    p_site_effect        = p_site_effect,
    p_site_effect_test   = p_site_effect_test,
    p_ontogeny_effect        = p_ontogeny_effect,
    p_ontogeny_effect_test   = p_ontogeny_effect_test,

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
