# ============================================================================
# interspecific_variance_test.R
# ----------------------------------------------------------------------------
# ROLE   : Address the co-author's comment on the a priori variance assumptions
#          of the interspecific model.
#
#          The main pipeline (PART 3 of main_interspecific.R) fits
#              trait ~ species + (1 | base_id)          [lme4::lmer]
#          which imposes a SINGLE residual variance common to all species
#          (homoscedasticity across species). This is an *assumption*, not a
#          tested fact.
#
#          Here we fit, for each trait, the same fixed/random structure in
#          nlme::lme and add a model that lets the RESIDUAL variance differ by
#          species (weights = varIdent(~1|species)), then:
#            (1) compare the two by a REML likelihood-ratio test + AIC/BIC
#                (valid because the fixed part is identical: we only change the
#                 variance structure);
#            (2) report the estimated per-species residual SD;
#            (3) re-run the species fixed-effect test (F, marginal) under BOTH
#                structures, to show whether the species conclusion is robust;
#            (4) recompute Tukey post-hoc letters (emmeans) under the RETAINED
#                structure.
#
#          NOTE ON NESTING: base_id is a globally unique palm identifier, so
#          (1|base_id) already nests individual within species (implicit
#          nesting); no (1|species/individual) term is needed. This script only
#          addresses the *variance* axis, which nesting does not touch.
#
# PROVIDES
#   compare_species_variance(spec)                 one trait -> list of results
#   run_species_variance_comparison(lmm_specs,     loop over all traits,
#                                   export_dir)     print + write CSVs
#
# USAGE (run in local, AFTER PART 3 of main_interspecific.R so that `lmm_specs`
#        exists in the workspace):
#   source(here::here("R","interspecific","interspecific_variance_test.R"))
#   var_res <- run_species_variance_comparison(
#                lmm_specs,
#                export_dir = here::here("Out","interspe_lmer"))
#
# REQUIRES : nlme, emmeans, multcomp, dplyr, tibble, purrr, readr
# ============================================================================

suppressPackageStartupMessages({
  library(nlme)
  library(emmeans)
})

# ----------------------------------------------------------------------------
# One trait: homoscedastic vs heteroscedastic (species) residual variance
# ----------------------------------------------------------------------------
compare_species_variance <- function(spec) {

  label <- spec$label
  resp  <- spec$response
  d     <- spec$data

  # --- housekeeping -----------------------------------------------------------
  d <- d[stats::complete.cases(d[, c(resp, "species", "base_id")]), , drop = FALSE]
  d$species <- droplevels(as.factor(d$species))
  d$base_id <- as.factor(d$base_id)

  if (nlevels(d$species) < 2) {
    message("[SKIP] ", label, ": < 2 species after cleaning.")
    return(NULL)
  }

  f_fixed <- stats::as.formula(paste(resp, "~ species"))

  # --- (A) homoscedastic model (nlme equivalent of the lmer full model) -------
  #     Fitted by REML; reproduces trait ~ species + (1|base_id).
  m_homo <- tryCatch(
    nlme::lme(fixed  = f_fixed,
              random = ~ 1 | base_id,
              data   = d,
              method = "REML",
              control = nlme::lmeControl(opt = "optim", maxIter = 200,
                                         msMaxIter = 200)),
    error = function(e) { message("[", label, "] homo fit failed: ", e$message); NULL }
  )

  # --- (B) heteroscedastic model: one residual variance per species -----------
  m_het <- tryCatch(
    nlme::lme(fixed   = f_fixed,
              random  = ~ 1 | base_id,
              weights = nlme::varIdent(form = ~ 1 | species),
              data    = d,
              method  = "REML",
              control = nlme::lmeControl(opt = "optim", maxIter = 200,
                                         msMaxIter = 200)),
    error = function(e) { message("[", label, "] het fit failed: ", e$message); NULL }
  )

  if (is.null(m_homo) || is.null(m_het)) return(NULL)

  # --- (1) REML LRT + information criteria ------------------------------------
  #     Same fixed effects, nested variance structures -> valid REML LRT.
  cmp <- anova(m_homo, m_het)               # nlme::anova.lme
  lrt_chisq <- cmp[["L.Ratio"]][2]
  lrt_df    <- cmp[["df"]][2] - cmp[["df"]][1]
  lrt_p     <- cmp[["p-value"]][2]

  retained <- if (!is.na(lrt_p) && lrt_p < 0.05) "heteroscedastic" else "homoscedastic"
  m_ret    <- if (retained == "heteroscedastic") m_het else m_homo

  # --- (2) estimated per-species residual SD (from the het model) -------------
  #     varIdent stores SD ratios relative to the reference level (=1);
  #     absolute per-species SD = sigma(m_het) * ratio.
  ratios <- tryCatch(
    coef(m_het$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE),
    error = function(e) NULL
  )
  sd_tbl <- if (!is.null(ratios)) {
    tibble::tibble(
      Trait   = label,
      species = names(ratios),
      sd_resid = as.numeric(sigma(m_het) * ratios),
      ratio_to_ref = as.numeric(ratios)
    )
  } else tibble::tibble()

  # --- (3) species fixed-effect test under BOTH structures --------------------
  #     Marginal F-test for the species term; shows robustness of the species
  #     conclusion to the variance assumption.
  aov_homo <- anova(m_homo, type = "marginal")
  aov_het  <- anova(m_het,  type = "marginal")
  get_row  <- function(a) a[rownames(a) == "species", , drop = FALSE]
  rh <- get_row(aov_homo); rr <- get_row(aov_het)

  # --- (4) Tukey post-hoc letters under the retained model --------------------
  letters_tbl <- tryCatch({
    emm <- emmeans::emmeans(m_ret, ~ species)
    cld <- multcomp::cld(emm, Letters = letters, adjust = "tukey", sort = FALSE)
    cld <- as.data.frame(cld)
    tibble::tibble(
      Trait   = label,
      species = as.character(cld$species),
      emmean  = cld$emmean,
      SE      = cld$SE,
      group   = trimws(cld$.group)
    )
  }, error = function(e) { message("[", label, "] emmeans failed: ", e$message)
                           tibble::tibble() })

  # --- comparison summary row -------------------------------------------------
  summary_row <- tibble::tibble(
    Trait        = label,
    logLik_homo  = as.numeric(logLik(m_homo)),
    logLik_het   = as.numeric(logLik(m_het)),
    LRT_chisq    = lrt_chisq,
    LRT_df       = lrt_df,
    LRT_p        = lrt_p,
    AIC_homo     = AIC(m_homo),
    AIC_het      = AIC(m_het),
    dAIC_homo_minus_het = AIC(m_homo) - AIC(m_het),
    BIC_homo     = BIC(m_homo),
    BIC_het      = BIC(m_het),
    retained     = retained,
    F_species_homo = if (nrow(rh)) rh[["F-value"]] else NA_real_,
    p_species_homo = if (nrow(rh)) rh[["p-value"]] else NA_real_,
    F_species_het  = if (nrow(rr)) rr[["F-value"]] else NA_real_,
    p_species_het  = if (nrow(rr)) rr[["p-value"]] else NA_real_
  )

  list(
    trait       = label,
    m_homo      = m_homo,
    m_het       = m_het,
    retained    = retained,
    summary     = summary_row,
    sd_species  = sd_tbl,
    letters     = letters_tbl,
    anova_compare = cmp
  )
}

# ----------------------------------------------------------------------------
# DEMONSTRATION: nesting is NOT the lever for per-group variance
# ----------------------------------------------------------------------------
# Answers the co-author's specific claim that (1|species/individual) "permet
# d'envisager des variances differentes par groupe" whereas (1|individual)
# gives "une variance globale".
#
# We fit the SAME fixed part with three random specifications and print the
# variance components + logLik:
#   m1  trait ~ species + (1|base_id)            <- current model
#   m2  trait ~ species + (1|species:base_id)    <- explicit nesting
#   m3  trait ~ species + (1|species/base_id)    <- co-author's form
#                                                   = (1|species) + (1|species:base_id)
#
# What the output shows:
#   * m1 == m2 : identical logLik and identical individual variance
#     (base_id is globally unique -> implicit nesting).
#   * m3 : the ONLY difference is an added species-level variance, which is
#     redundant with the fixed species effect -> estimated at ~0 / singular
#     fit; the INDIVIDUAL variance is still a SINGLE pooled number, NOT one
#     per species. So nesting does not produce per-group variances.
#   * The only specification that yields five different residual SDs is the
#     varIdent model above (compare_species_variance).
demo_nesting_equivalence <- function(spec) {
  if (!requireNamespace("lme4", quietly = TRUE))
    stop("lme4 required for demo_nesting_equivalence().")

  resp <- spec$response
  d    <- spec$data
  d    <- d[stats::complete.cases(d[, c(resp, "species", "base_id")]), , drop = FALSE]
  d$species <- droplevels(as.factor(d$species))
  d$base_id <- as.factor(d$base_id)

  f1 <- stats::as.formula(paste(resp, "~ species + (1|base_id)"))
  f2 <- stats::as.formula(paste(resp, "~ species + (1|species:base_id)"))
  f3 <- stats::as.formula(paste(resp, "~ species + (1|species/base_id)"))

  m1 <- lme4::lmer(f1, data = d, REML = TRUE)
  m2 <- lme4::lmer(f2, data = d, REML = TRUE)
  m3 <- lme4::lmer(f3, data = d, REML = TRUE,
                   control = lme4::lmerControl(
                     check.conv.singular = "ignore",
                     check.nobs.vs.nlev  = "ignore",
                     check.nobs.vs.nRE   = "ignore"))

  vc_df <- function(m, tag) {
    v <- as.data.frame(lme4::VarCorr(m))
    tibble::tibble(model = tag,
                   grp   = v$grp,
                   sd    = round(v$sdcor, 5),
                   var   = round(v$vcov, 6))
  }

  cat("\n### ", spec$label, " — nesting equivalence demo ###\n", sep = "")
  cat("logLik  m1 (1|base_id)         =", round(as.numeric(logLik(m1)), 4), "\n")
  cat("logLik  m2 (1|species:base_id) =", round(as.numeric(logLik(m2)), 4),
      "   [equal to m1 -> implicit nesting]\n")
  cat("logLik  m3 (1|species/base_id) =", round(as.numeric(logLik(m3)), 4),
      "   [singular: added species variance ~ 0]\n")
  cat("isSingular(m3):", lme4::isSingular(m3), "\n\n")

  out <- dplyr::bind_rows(vc_df(m1, "m1: (1|base_id)"),
                          vc_df(m2, "m2: (1|species:base_id)"),
                          vc_df(m3, "m3: (1|species/base_id)"))
  print(as.data.frame(out), row.names = FALSE)
  cat("\n-> individual variance is a SINGLE pooled value in all three ",
      "(no per-species variance).\n", sep = "")
  invisible(list(m1 = m1, m2 = m2, m3 = m3, var_components = out))
}

# ----------------------------------------------------------------------------
# Loop over all traits, print, and write CSVs
# ----------------------------------------------------------------------------
run_species_variance_comparison <- function(lmm_specs, export_dir = NULL) {

  res <- lapply(lmm_specs, function(spec) {
    cat("\n========================================================\n")
    cat("  Variance-structure comparison:", spec$label, "\n")
    cat("========================================================\n")
    out <- compare_species_variance(spec)
    if (!is.null(out)) {
      cat("\n-- REML LRT (homoscedastic vs heteroscedastic residual variance) --\n")
      print(out$anova_compare)
      cat("\n-- Estimated per-species residual SD (heteroscedastic model) --\n")
      print(as.data.frame(out$sd_species), row.names = FALSE)
      cat("\n-- Retained structure:", out$retained, "--\n")
      cat("\n-- Species effect (marginal F): homo p =",
          signif(out$summary$p_species_homo, 3),
          "| het p =", signif(out$summary$p_species_het, 3), "--\n")
      cat("\n-- Tukey letters (retained model) --\n")
      print(as.data.frame(out$letters), row.names = FALSE)
    }
    out
  })
  res <- purrr::compact(res)

  # bind the three long tables
  summary_tbl <- purrr::map_df(res, "summary")
  sd_tbl      <- purrr::map_df(res, "sd_species")
  letters_tbl <- purrr::map_df(res, "letters")

  cat("\n\n=================== OVERALL SUMMARY ===================\n")
  print(as.data.frame(summary_tbl))

  if (!is.null(export_dir)) {
    dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(summary_tbl,
                     file.path(export_dir, "VARIANCE_STRUCTURE_COMPARISON.csv"))
    readr::write_csv(sd_tbl,
                     file.path(export_dir, "VARIANCE_PER_SPECIES_SD.csv"))
    readr::write_csv(letters_tbl,
                     file.path(export_dir, "VARIANCE_RETAINED_TUKEY_LETTERS.csv"))
    cat("\n[OK] CSVs written to", export_dir, "\n")
  }

  invisible(list(
    models      = res,
    summary     = summary_tbl,
    sd_species  = sd_tbl,
    letters     = letters_tbl
  ))
}
