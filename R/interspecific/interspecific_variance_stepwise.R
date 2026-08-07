# ============================================================================
# interspecific_variance_stepwise.R
# ----------------------------------------------------------------------------
# INPUT  : Out/interspe_lmer/interspe_cleaned_lmm_specs.rds
#          -> a named list, one element per trait, each with:
#             $data     : cleaned, transformed data frame (species, base_id, response)
#             $response : name of the response column (e.g. "log_density")
#             $label    : display label
#
# WHAT IT SHOWS, for each trait:
#   Step 1 : the four candidate models (all fitted by ML so AIC is comparable)
#   Step 2 : AIC / logLik comparison table of the four
#   Step 3 : three targeted likelihood-ratio tests
#            (3a) nesting : (1|base_id) vs (1|species/base_id)  -> is the species-level
#                 random intercept useful? (identical logLik => non-identifiable, adds nothing)
#            (3b) residual-variance structure : homoscedastic vs species-specific (varIdent)
#            (3c) species (mean) effect, under the retained structure
#   Step 4 : the retained model refitted by REML + the per-species residual SDs
#   Step 5 : full comparison table INCLUDING Mod7, the co-author's joint model
#            fixed = Y ~ species,
#            random  = pdDiag(~ species - 1)  (per-species INDIVIDUAL variance),
#            weights = varIdent(~ 1 | species)(per-species RESIDUAL variance).
#            Mod7 does not converge when fitted directly (single-replicate
#            individuals), so it is fitted as a UNION of one lme per species
#            (its exact factorisation, k = 5 means + 5 sigma2_ind + 5 sigma2_res).
#            logLik is summed; AIC is additive, but BIC and AICc are recomputed
#            "by hand" from the GLOBAL logLik / k / n (they are NOT additive).
#   Y_ijk = beta0 + beta_species[i] + b_ij + e_ijk
#     b_ij  ~ N(0, sigma2_ind)     individual random intercept (COMMON across species)
#     e_ijk ~ N(0, sigma2_i)       residual, allowed to differ BY SPECIES (varIdent)
#   The species-specific term is on the RESIDUAL (within-individual, between-replicate)
#   variance, not on the between-individual variance.
# ============================================================================

suppressPackageStartupMessages(library(nlme))
if (requireNamespace("here", quietly = TRUE)) {
  rds_path <- here::here("Out", "interspe_lmer", "interspe_cleaned_lmm_specs.rds")
} else {
  rds_path <- file.path("Out", "interspe_lmer", "interspe_cleaned_lmm_specs.rds")
}
lmm_specs <- readRDS(rds_path)

ctrl <- lmeControl(opt = "optim", returnObject = TRUE, maxIter = 300, msMaxIter = 300)

# per-species residual SD from a fitted varIdent model
sd_by_species <- function(m) {
  ratios <- coef(m$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE)
  round(sigma(m) * ratios, 4)
}

# information criteria of a single fitted lme (all on the same footing)
ic_single <- function(m) {
  logL <- as.numeric(logLik(m)); k <- attr(logLik(m), "df"); n <- nobs(m)
  c(logLik = logL, df = k, n = n,
    AIC  = -2 * logL + 2 * k,
    BIC  = -2 * logL + k * log(n),
    AICc = -2 * logL + 2 * k + 2 * k * (k + 1) / (n - k - 1))
}

# information criteria of a UNION of independent per-species fits (Mod7):
# logLik / k / n are summed, then ALL criteria are computed from those globals.
# AIC happens to be additive; BIC and AICc are NOT (they use log(n) / n-k-1),
# so they must be recomputed here rather than summed per species.
ic_union <- function(fits) {
  logL <- sum(vapply(fits, function(m) as.numeric(logLik(m)), numeric(1)))
  k    <- sum(vapply(fits, function(m) attr(logLik(m), "df"),  numeric(1)))
  n    <- sum(vapply(fits, nobs,                               numeric(1)))
  c(logLik = logL, df = k, n = n,
    AIC  = -2 * logL + 2 * k,
    BIC  = -2 * logL + k * log(n),
    AICc = -2 * logL + 2 * k + 2 * k * (k + 1) / (n - k - 1))
}

results <- list()
for (nm in names(lmm_specs)) {
  s <- lmm_specs[[nm]]
  d <- s$data
  d$Y       <- d[[s$response]]
  d$species <- droplevels(factor(d$species))
  d$base_id <- factor(d$base_id)
  d <- d[stats::complete.cases(d[, c("Y", "species", "base_id")]), , drop = FALSE]

  cat("\n=====================", s$label, "=====================\n")

  # -- Step 1 : candidate models (ML, so their likelihoods are comparable) -----
  m_null <- lme(Y ~ 1,       random = ~ 1 | base_id,         data = d, method = "ML", control = ctrl)
  m_homo <- lme(Y ~ species, random = ~ 1 | base_id,         data = d, method = "ML", control = ctrl)
  m_nest <- lme(Y ~ species, random = ~ 1 | species/base_id, data = d, method = "ML", control = ctrl)
  m_het  <- lme(Y ~ species, random = ~ 1 | base_id,
                weights = varIdent(form = ~ 1 | species),     data = d, method = "ML", control = ctrl)

  # -- Step 2 : AIC / logLik comparison ---------------------------------------
  cat("\n[Step 2] AIC comparison of the four candidates (all ML):\n")
  print(anova(m_null, m_homo, m_nest, m_het))

  # -- Step 3 : targeted likelihood-ratio tests -------------------------------
  cat("\n[Step 3a] nesting: (1|base_id) vs (1|species/base_id)\n")
  cat("          (tests the species-level random intercept; identical logLik => it adds nothing)\n")
  print(anova(m_homo, m_nest))
  cat("          VarCorr of the nesting model (note the tiny, non-identifiable species variance):\n")
  print(VarCorr(m_nest))

  cat("\n[Step 3b] residual-variance structure: homoscedastic vs species-specific (varIdent):\n")
  print(anova(m_homo, m_het))

  cat("\n[Step 3c] species (mean) effect under the retained (heteroscedastic) structure:\n")
  m_null_het <- lme(Y ~ 1, random = ~ 1 | base_id,
                    weights = varIdent(form = ~ 1 | species), data = d, method = "ML", control = ctrl)
  print(anova(m_null_het, m_het))

  # -- Step 4 : refit retained model by REML + per-species residual SD ---------
  m_final <- lme(Y ~ species, random = ~ 1 | base_id,
                 weights = varIdent(form = ~ 1 | species), data = d, method = "REML", control = ctrl)
  cat("\n[Step 4] per-species residual SD (retained REML model):\n")
  print(sd_by_species(m_final))

  # -- Step 5 : full comparison table INCLUDING Mod7 --------------------------
  # Mod7 = joint model  Y ~ species, random = pdDiag(~species-1),
  #        weights = varIdent(~1|species). It does not converge fitted directly
  #        here, so we fit it as the union of one lme(Y~1, random=~1|base_id)
  #        per species (its exact factorisation) and combine via ic_union().
  mod7_fits <- lapply(split(d, d$species), function(x)
    tryCatch(lme(Y ~ 1, random = ~ 1 | base_id, data = x, method = "ML", control = ctrl),
             error = function(e) NULL))
  cat("\n[Step 5] full comparison (all ML); Mod7 = per-species union",
      "(BIC/AICc from GLOBAL logLik, not summed):\n")
  rows <- list(m_null = ic_single(m_null), m_homo = ic_single(m_homo),
               m_nest = ic_single(m_nest), m_het  = ic_single(m_het))
  if (all(!vapply(mod7_fits, is.null, logical(1)))) {
    rows$Mod7 <- ic_union(mod7_fits)
  } else {
    cat("  (Mod7 skipped: at least one per-species fit failed to converge)\n")
  }
  comp <- round(do.call(rbind, rows), 3)
  print(comp)

  results[[nm]] <- list(comparison = comp, final = m_final)
}

invisible(results)
