# ============================================================================
# INTERSPECIFIC BIOMECHANICAL ANALYSIS — main script
# ----------------------------------------------------------------------------
# Author  : Paul Cathelineau
# Date    : 09-12-2025
# ----------------------------------------------------------------------------
# AIM
#   Test whether biomechanical traits differ among palm species using linear
#   mixed-effects models (species as fixed effect, individual palm as random
#   intercept), then summarise and visualise the results (boxplots, ridgelines,
#   descriptive and publication-ready tables).
#
# TRAITS ANALYSED
#   density, Young's modulus (Ey), ultimate tensile strength (UTS),
#   maximum strain (strain at rupture), specific modulus (Ey / density).
#
# REQUIRED SOURCE FILES  (sourced below, in R/interspecific/)
#   prep_data_interspecific.R        import & clean the raw Excel data
#   diagnostic_interspecific.R       per-trait LMM diagnostics (DHARMa)
#   interspecific_models_analysis.R  preliminary-LMM outlier flagging (sensitivity)
#   interspecific_figures.R          figure & table helper functions
#
# REQUIRED INPUT DATA
#   Data/2026-02-10 Biomechanics data.xlsx  (sheet 1 = morpho, sheet 2 = biomech)
#
# REQUIRED PACKAGES
#   tidyverse, readxl, janitor, lme4, lmerTest, DHARMa, influence.ME, glmmTMB,
#   car, sjPlot, emmeans, multcomp, multcompView, MuMIn, MASS, ggplot2, ggrepel,
#   ggridges, ggbeeswarm, cowplot, gt, flextable, officer, scales, readr, here
#
# OUTPUTS
#   Out/interspe_lmer/                figures (PNG), tables (CSV/PNG), Word (.docx)
#   Data/interspe_lmer_diagnostics/   diagnostics + fitted models (.rds)
#
# WORKFLOW
#   PART 1  Data import + per-trait diagnostic LMMs (save models to .rds)
#   PART 2  Optimal transformations + DHARMa outlier removal
#   PART 3  LMM: LRT (ML) then final models (REML)
#   PART 4  Post-hoc (M3 emmeans) letters + stacked boxplots
#   PART 5  Post-hoc table + global & per-species distributions
#   PART 6  Individual plots per variable
#   PART 7  Descriptive tables (CSV/PNG) + global means
#   PART 8  Publication-ready Word tables
# ============================================================================

# PART 1 — DATA + interspecific LMM ------------------------------------------
# Import the biomechanical data, fit one diagnostic LMM per trait
# (species fixed effect + individual random intercept), run DHARMa checks,
# and save every fitted model to an .rds reused in PART 2.

library(tidyverse)
library(readxl)
library(janitor)
library(lme4)
library(DHARMa)
library(influence.ME)
library(readr)
library(glmmTMB)
library(car)
library(sjPlot)
library(dplyr)
library(lmerTest)
library(nlme)
library(emmeans)
library(multcomp)
library(multcompView)
library(ggplot2)
library(cowplot)
library(gt)
library(scales)
library(here)

source(here("R", "interspecific", "prep_data_interspecific.R"))
source(here("R", "interspecific", "diagnostic_interspecific.R"))
source(here("R", "interspecific", "interspecific_models_analysis.R"))
source(here("R", "interspecific", "interspecific_figures.R"))

xls_file     <- here("Data", "2026-02-10 Biomechanics data.xlsx")
diag_out_dir <- here("Data", "interspe_lmer_diagnostics")
export_dir   <- here("Out",  "interspe_lmer")

dir.create(diag_out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(export_dir,   recursive = TRUE, showWarnings = FALSE)

df <- prepare_data(xls_file, scale_deformation = FALSE) %>%
  dplyr::filter(
    !grepl("sp\\. ?X|rodriguesii", as.character(species), ignore.case = TRUE)
  ) %>%
  droplevels()

# --- Identified measurement errors: truncated tensile tests -------------------
# These two coupons stopped before rupture (strain range < 0.002; the stress-
# strain curve never reached failure), so their tensile-derived values
# (Ey, UTS, strain at rupture, specific modulus) are invalid. Their density is a
# separate mass/volume measurement and is retained. Only the tensile traits are
# set to NA (they are then dropped per-trait by complete.cases downstream).
bad_tensile_samples <- c("GALB_0126_3", "GALB_0116_1")
df <- df %>%
  dplyr::mutate(dplyr::across(
    dplyr::any_of(c("young_modulus", "ultimate_tensile_strength",
                    "maximum_strain", "specific_modulus")),
    ~ ifelse(sample_id %in% bad_tensile_samples, NA_real_, .x)
  ))

responses <- c(
  "ultimate_tensile_strength",
  "maximum_strain",
  "young_modulus",
  "specific_modulus",
  "density"
)

diag_index <- purrr::map(responses, function(resp) {
  tryCatch(
    diagnostic_inter(df, resp),
    error = function(e) { message("[DIAG SKIP] ", resp, " -> ", e$message); NULL }
  )
}) |> purrr::compact()

diag_tbl <- purrr::map_df(diag_index, function(x) {
  tibble::tibble(
    response   = x$response,
    fig_comb   = x$fig_comb,
    dharma_csv = x$dharma_csv,
    report_txt = x$report_txt
  )
})

diag_index_csv <- file.path(diag_out_dir, "lmer_diagnostic_index.csv")
readr::write_csv(diag_tbl, diag_index_csv)
print(diag_tbl)

all_models <- purrr::map(diag_index, "model")
names(all_models) <- purrr::map_chr(diag_index, "response")

global_object <- list(models = all_models, diag_index = diag_tbl)
global_rds    <- file.path(diag_out_dir, "interspe_lmer_models.rds")
saveRDS(global_object, global_rds)
cat("[OK] Global RDS written to: ", global_rds, "\n", sep = "")

# PART 2 — Optimal transformations -------------------------------------------
# Reload the diagnostic models and apply the chosen transformation per trait
# (log for density/Ey/UTS/specific modulus, none for maximum strain).
# The MAIN analysis keeps ALL observations: automatic DHARMa exclusion is judged
# under a homoscedastic preliminary model and over-flags naturally variable
# species, so it is only reported (counts) and used as a sensitivity analysis.
# Set REMOVE_PRELIMINARY_LMM_OUTLIERS <- TRUE to reproduce the outlier-removed (sensitivity) run.
REMOVE_PRELIMINARY_LMM_OUTLIERS <- FALSE

mods_diag <- global_object$models

needed <- c("density", "maximum_strain", "young_modulus", "ultimate_tensile_strength", "specific_modulus")
stopifnot(all(needed %in% names(mods_diag)))

prep_d  <- prepare_from_global_model(mods_diag[["density"]],
                                     response_name = "density",             transform = "log",  remove_outliers = REMOVE_PRELIMINARY_LMM_OUTLIERS)
prep_md <- prepare_from_global_model(mods_diag[["maximum_strain"]],
                                     response_name = "maximum_strain", transform = "none", remove_outliers = REMOVE_PRELIMINARY_LMM_OUTLIERS)
prep_y  <- prepare_from_global_model(mods_diag[["young_modulus"]],
                                     response_name = "young_modulus",       transform = "log",  remove_outliers = REMOVE_PRELIMINARY_LMM_OUTLIERS)
prep_u  <- prepare_from_global_model(mods_diag[["ultimate_tensile_strength"]],
                                     response_name = "ultimate_tensile_strength", transform = "log", remove_outliers = REMOVE_PRELIMINARY_LMM_OUTLIERS)
prep_sp <- prepare_from_global_model(mods_diag[["specific_modulus"]],
                                     response_name = "specific_modulus",    transform = "log",  remove_outliers = REMOVE_PRELIMINARY_LMM_OUTLIERS)

density                   <- prep_d$df_clean
maximum_strain       <- prep_md$df_clean
young_modulus             <- prep_y$df_clean
ultimate_tensile_strength <- prep_u$df_clean
specific_modulus          <- prep_sp$df_clean

# PART 3 — LMM (ML for the LRT, then REML) -----------------------------------
# For each trait, fit a null model (random intercept only) and a full model
# (+ species) by maximum likelihood, compare them with a likelihood-ratio test,
# then refit the full model by REML for unbiased effect/variance estimates.

# One spec per trait: fitting data, response column and display label.
# maximum_strain is expressed as a fraction (raw % / 100) before fitting.
lmm_specs <- list(
  Density = list(
    data     = density,
    response = "log_density",
    label    = "Density"
  ),
  maximum_strain = list(
    data     = transform(maximum_strain,
                         maximum_strain = maximum_strain / 100),
    response = "maximum_strain",
    label    = "Strain at rupture"
  ),
  Young_modulus = list(
    data     = young_modulus,
    response = "log_young_modulus",
    label    = "Young's modulus"
  ),
  UTS = list(
    data     = ultimate_tensile_strength,
    response = "log_ultimate_tensile_strength",
    label    = "Ultimate tensile strength"
  ),
  Specific_modulus = list(
    data     = specific_modulus,
    response = "log_specific_modulus",
    label    = "Specific modulus"
  )
)

# Export the transformed per-trait data (all observations retained; data +
# response column +
# label for each trait). This decouples the heavy cleaning step from the model
# comparison: a reviewer can reload this single object and re-run the LMMs and the
# residual-variance model comparison step by step (see R/interspecific/
# interspecific_variance_stepwise.R), without re-running the whole pipeline.
saveRDS(lmm_specs, file = file.path(export_dir, "interspe_cleaned_lmm_specs.rds"))
cat("[OK] Cleaned per-trait data saved to interspe_cleaned_lmm_specs.rds\n")

# For each trait, four nested models are fitted with glmmTMB, ALL by ML so their
# likelihoods / AIC / BIC are directly comparable (Burnham & Anderson 2002):
#     null (homo)   : y ~ 1        + (1|base_id)                , disp ~ 1
#     species (homo): y ~ species  + (1|base_id)                , disp ~ 1
#     species (het) : y ~ species  + (1|base_id)                , disp ~ species
#     mod_full (M3) : y ~ species  + diag(0+species|base_id)    , disp ~ species
# The four form the additive ladder null -> homo -> het -> M3, each rung adding
# species-specificity to ONE component (mean / residual variance / between-
# individual variance). M3 -- both variance components species-specific -- is
# fitted JOINTLY by glmmTMB (diagonal random-effect structure + species-specific
# dispersion), so its logLik/AIC/BIC/AICc are read off a single fit (no per-
# species union, no by-hand BIC). The final model is M3, refitted by REML.
# NOTE: base_id is a globally unique palm id (individual nested in species).
fit_species_lmm <- function(spec) {
  d <- spec$data
  d <- d[stats::complete.cases(d[, c(spec$response, "species", "base_id")]), , drop = FALSE]
  d$yy      <- d[[spec$response]]
  d$species <- droplevels(as.factor(d$species))
  d$base_id <- as.factor(d$base_id)

  ctrl <- glmmTMB::glmmTMBControl(parallel = 1)
  fitTMB <- function(fixed, disp, reml)
    glmmTMB::glmmTMB(fixed, dispformula = disp, family = gaussian(),
                     REML = reml, data = d, control = ctrl)

  # --- candidate models (ALL by ML -> comparable AIC/BIC) --------------------
  M0 <- fitTMB(yy ~ 1        + (1 | base_id),                 ~ 1,        FALSE)  # null,    homo
  M1 <- fitTMB(yy ~ 0 + species + (1 | base_id),              ~ 1,        FALSE)  # + species mean
  M2 <- fitTMB(yy ~ 0 + species + (1 | base_id),              ~ 0 + species, FALSE) # + species residual var
  M3 <- fitTMB(yy ~ 0 + species + diag(0 + species | base_id), ~ 0 + species, FALSE) # + species between-ind var

  # --- reliability checks BEFORE any inference (glmmTMB): convergence code,
  #     positive-definite Hessian, finite log-likelihood and finite fixed-effect
  #     SEs. An unreliable fit warns (turn into stop() to hard-fail).
  chk <- function(m, lab) {
    okc <- isTRUE(m$fit$convergence == 0)
    okh <- isTRUE(m$sdr$pdHess)
    okl <- is.finite(as.numeric(logLik(m)))
    oks <- tryCatch(all(is.finite(sqrt(diag(glmmTMB::vcov(m)$cond)))),
                    error = function(e) FALSE)
    if (!(okc && okh && okl && oks))
      warning(sprintf("[%s] unreliable %s fit (convergence=%s, pdHess=%s, finite logLik=%s, finite SE=%s)",
                      spec$label, lab, m$fit$convergence, okh, okl, oks), call. = FALSE)
    c(convergence = as.integer(m$fit$convergence), pdHess = okh,
      finite_logLik = okl, finite_SE = oks)
  }
  cat("[", spec$label, "] glmmTMB fit reliability (convergence 0 = OK):\n", sep = "")
  print(rbind(M0 = chk(M0, "M0"), M1 = chk(M1, "M1"),
              M2 = chk(M2, "M2"), M3 = chk(M3, "M3")))

  # AIC/BIC/AICc read directly off each single glmmTMB fit.
  ic_fit <- function(m) {
    logL <- as.numeric(logLik(m)); k <- attr(logLik(m), "df"); n <- stats::nobs(m)
    c(npar = k, logLik = logL,
      AIC  = -2 * logL + 2 * k,
      BIC  = -2 * logL + k * log(n),
      AICc = -2 * logL + 2 * k + 2 * k * (k + 1) / (n - k - 1))
  }
  rows <- rbind(
    "null (homo)"            = ic_fit(M0),
    "species (homo)"         = ic_fit(M1),
    "species (het)"          = ic_fit(M2),
    "mod_full (species)"     = ic_fit(M3)
  )
  aic_table <- data.frame(candidate = rownames(rows), rows,
                          row.names = NULL, check.names = FALSE)
  aic_table$dAIC <- aic_table$AIC - min(aic_table$AIC)

  # --- nested LRTs, each isolating one component (all ML, 4 df) ---------------
  #     Interior nulls for the two variance rungs (equality of positive
  #     variances) -> standard chi2_4, no boundary correction.
  lrt2 <- function(a, b) {
    chi <- 2 * (as.numeric(logLik(b)) - as.numeric(logLik(a)))
    df  <- attr(logLik(b), "df") - attr(logLik(a), "df")
    list(chi2 = chi, df = df, p = stats::pchisq(chi, df, lower.tail = FALSE))
  }
  var_lrt     <- lrt2(M1, M2)   # species-specific RESIDUAL variance?
  var_ind_lrt <- lrt2(M2, M3)   # species-specific BETWEEN-INDIVIDUAL variance?

  # omnibus species-mean effect tested UNDER THE M3 structure (both variance
  # components species-specific in the null and the full model), consistent with
  # the model used for the post-hoc. Tests H0: mu_1 = ... = mu_5 while allowing
  # per-species between-individual and residual variances in both models.
  M3_null <- fitTMB(yy ~ 1 + diag(0 + species | base_id), ~ 0 + species, FALSE)
  invisible(chk(M3_null, "M3_null"))
  lrt <- lrt2(M3_null, M3)

  var_structure <- "M3 (species-specific mean, between-individual and residual variance)"

  # --- final model: M3 refitted by REML for unbiased estimates ---------------
  m_final <- fitTMB(yy ~ 0 + species + diag(0 + species | base_id), ~ 0 + species, TRUE)
  invisible(chk(m_final, "M3 REML"))

  cat("\n[", spec$label, "] AIC/BIC comparison (glmmTMB, ML):\n", sep = "")
  print(aic_table)
  cat("[", spec$label, "] species mean LRT (M3_null vs M3): chi2 = ", round(lrt$chi2, 2),
      ", df = ", lrt$df, ", p = ", signif(lrt$p, 3), "\n", sep = "")
  cat("[", spec$label, "] residual-var LRT (M1 vs M2): chi2 = ", round(var_lrt$chi2, 2),
      ", df = ", var_lrt$df, ", p = ", signif(var_lrt$p, 3), "\n", sep = "")
  cat("[", spec$label, "] between-individual-var LRT (M2 vs M3): chi2 = ", round(var_ind_lrt$chi2, 2),
      ", df = ", var_ind_lrt$df, ", p = ", signif(var_ind_lrt$p, 3), "\n", sep = "")

  list(model_reml = m_final, lrt = lrt, var_lrt = var_lrt, var_ind_lrt = var_ind_lrt,
       var_structure = var_structure, aic_table = aic_table)
}

fits <- lapply(lmm_specs, fit_species_lmm)

# Final models (REML, retained variance structure), keyed by trait
mods <- lapply(fits, `[[`, "model_reml")

# Retained variance structure per trait + LRT for residual-variance heterogeneity
var_structure_tbl <- purrr::imap_dfr(fits, function(f, key) {
  tibble::tibble(key = key, Trait = lmm_specs[[key]]$label,
                 variance_structure = f$var_structure,
                 var_LRT_chi2 = f$var_lrt$chi2,
                 var_LRT_df   = f$var_lrt$df,
                 var_LRT_p    = f$var_lrt$p)
})
cat("\n=== Retained residual-variance structure + variance LRT per trait ===\n")
print(as.data.frame(var_structure_tbl))

# LRT summary table (species effect under the retained variance structure)
lrt_summary <- purrr::imap_dfr(fits, function(f, key) {
  tibble::tibble(
    key     = key,
    Trait   = lmm_specs[[key]]$label,
    chi2    = f$lrt$chi2,
    df      = f$lrt$df,
    p_value = f$lrt$p
  )
}) %>%
  dplyr::mutate(
    chi2 = round(chi2, 2),
    df   = as.integer(df),
    p = dplyr::case_when(
      is.na(p_value)  ~ NA_character_,
      p_value < 0.001 ~ "<0.001",
      TRUE            ~ formatC(p_value, format = "f", digits = 3)
    )
  )

print(
  lrt_summary %>%
    dplyr::select(Trait, chi2, df, p)
)

# --- Species-effect decomposition across model components (Supplementary 1.1) -
# The four nested candidates form the ADDITIVE ladder
#     null (homo) -> species (homo) -> species (het) -> mod_full (M3),
# each rung adding species-specificity to ONE component (each df = 4):
#   null -> homo : FIXED effect          (the species mean)
#   homo -> het  : RESIDUAL variance      (replicate-level, species-specific)
#   het  -> M3   : RANDOM-effect variance (between-individual, palm-level)
# Each rung is a nested LRT, chi2 = 2*dlogLik. The three chi2 add up algebraically
# to the null->M3 difference, but this is a SEQUENTIAL (order-dependent) series of
# likelihood improvements obtained by introducing species dependence successively
# in the mean, the residual variance and the between-individual variance -- NOT an
# orthogonal partition of a single "species effect". The omnibus species-mean test
# is M3_null vs M3 (Table 3), not the M0->M1 rung (which tests the mean under
# homoscedastic variances). The two variance rungs test EQUALITY of positive
# variances (interior null) -> standard chi2_4, no boundary correction. All four
# models are fitted jointly with glmmTMB, so their logLik/AIC/BIC/AICc are read
# directly from each single fit; the dAIC/dBIC below come from that aic_table.
component_tbl <- purrr::imap_dfr(fits, function(f, key) {
  at  <- f$aic_table
  row <- function(nm) at[at$candidate == nm, , drop = FALSE]
  rung <- function(a_nm, b_nm) {
    a <- row(a_nm); b <- row(b_nm)
    if (!nrow(a) || !nrow(b))
      return(c(chi2 = NA_real_, p = NA_real_, dAIC = NA_real_, dBIC = NA_real_))
    chi <- 2 * (b$logLik - a$logLik); df <- b$npar - a$npar
    c(chi2 = unname(chi), p = unname(pchisq(chi, df, lower.tail = FALSE)),
      dAIC = unname(a$AIC - b$AIC), dBIC = unname(a$BIC - b$BIC))
  }
  s_mean <- rung("null (homo)",    "species (homo)")           # FIXED
  s_res  <- rung("species (homo)", "species (het)")            # RESIDUAL
  s_ind  <- rung("species (het)",  "mod_full (species)")       # RANDOM
  fmtp <- function(p) ifelse(is.na(p), NA_character_,
                             ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))
  tibble::tibble(
    Trait      = lmm_specs[[key]]$label,
    mean_chi2  = round(s_mean["chi2"], 1), mean_p  = fmtp(s_mean["p"]),
    mean_dAIC  = round(s_mean["dAIC"], 1), mean_dBIC  = round(s_mean["dBIC"], 1),
    resid_chi2 = round(s_res["chi2"], 1),  resid_p = fmtp(s_res["p"]),
    resid_dAIC = round(s_res["dAIC"], 1),  resid_dBIC = round(s_res["dBIC"], 1),
    ind_chi2   = round(s_ind["chi2"], 1),  ind_p   = fmtp(s_ind["p"]),
    ind_dAIC   = round(s_ind["dAIC"], 1),  ind_dBIC   = round(s_ind["dBIC"], 1),
    total_chi2 = round(s_mean["chi2"] + s_res["chi2"] + s_ind["chi2"], 1)  # = null->full
  )
})
cat("\n=== Species-effect decomposition (additive ladder null->homo->het->full) ===\n")
print(as.data.frame(component_tbl))

# REML summaries (invisible() so the list is not auto-printed a second time)
invisible(lapply(names(mods), function(nm) {
  cat("\n=== Summary (REML) —", nm, "===\n")
  print(summary(mods[[nm]]))
}))

# The glmmTMB M3 REML summaries printed above report the per-species means
# (conditional model), the per-species between-individual variances (diagonal
# random effect) and the per-species residual variances (dispersion model).

# PART 4 — Post-hoc + figures ------------------------------------------------
# Post-hoc groupings from the joint M3 models already fitted above (mods):
# pairwise comparisons of the estimated marginal means (emmeans), with a
# multivariate-t multiplicity adjustment that uses the per-species variances of
# M3. Then draw the stacked boxplot figure.

letters_list <- purrr::map(mods, make_letters_m3)

p1 <- make_plot("Density",             mods$Density,             density,                   letters_list$Density,             FALSE, TRUE)
p2 <- make_plot("maximum_strain", mods$maximum_strain, maximum_strain,       letters_list$maximum_strain, FALSE, TRUE)
p3 <- make_plot("Young_modulus",       mods$Young_modulus,       young_modulus,             letters_list$Young_modulus,       FALSE, TRUE)
p4 <- make_plot("UTS",                 mods$UTS,                 ultimate_tensile_strength, letters_list$UTS,                 FALSE, TRUE)
p5 <- make_plot("Specific_modulus",    mods$Specific_modulus,    specific_modulus,          letters_list$Specific_modulus,    TRUE,  TRUE)

aligned <- cowplot::align_plots(p1, p2, p3, p4, p5, align = "v", axis = "l")
g <- cowplot::plot_grid(
  plotlist    = aligned,
  ncol        = 1,
  rel_heights = c(1, 1, 1, 1, 1.5),
  labels      = NULL
)

ggsave(
  filename = here("Out", "interspe_lmer", "PLOTS_INTERSPECIFIC.png"),
  plot     = g,
  width    = 28,
  height   = 32,   # +6 cm for the 5th panel
  dpi      = 300
)
cat("[OK] Boxplot figure saved\n")

# PART 5 — Post-hoc table ----------------------------------------------------
# Export the full pairwise contrast table (gt) from the joint M3 models (emmeans,
# multivariate-t adjustment) and the distribution figures: global densities (all
# species pooled) and per-species ridgelines.

posthoc_gt <- make_posthoc_table_m3(mods, lmm_specs)

gtsave(
  posthoc_gt,
  filename = here("Out", "interspe_lmer", "POSTHOC_M3_TABLE.png"),
  vwidth   = 800,
  vheight  = 3200   # +600 for the specific_modulus contrasts
)
cat("[OK] Post-hoc (M3) table saved\n")

# ── Global distributions ─────────────────────────────────────────────────────
p_global <- make_global_density_plot(df)

ggsave(
  filename = here("Out", "interspe_lmer", "GLOBAL_DENSITY_DISTRIBUTIONS.png"),
  plot     = p_global, width = 24, height = 18, dpi = 300
)
cat("[OK] Global distribution figure saved\n")

# ── Per-species ridgeline distributions ──────────────────────────────────────
p_ridges <- make_species_ridgeline_plot_v2(df = df, letters_list = letters_list)
ggsave(filename = here("Out", "interspe_lmer", "SPECIES_RIDGELINE_DISTRIBUTIONS.png"),
       plot     = p_ridges,
       width    = 30, height = 26, dpi = 600)

# PART 6 — Individual plots per variable -------------------------------------
# One standalone PNG per trait (boxplot + jittered points + M3 post-hoc letters),
# for use as separate manuscript panels.

if (!requireNamespace("ggbeeswarm", quietly = TRUE)) install.packages("ggbeeswarm")
library(ggbeeswarm)

data_list_indiv <- list(
  Density             = density,
  Young_modulus       = young_modulus,
  UTS                 = ultimate_tensile_strength,
  maximum_strain = maximum_strain,
  Specific_modulus    = specific_modulus
)

save_individual_plots(
  mods         = mods,
  data_list    = data_list_indiv,
  letters_list = letters_list,
  export_dir   = export_dir,          # already defined: here("Out","interspe_lmer")
  width        = 28,
  height       = 14,
  dpi          = 600
)

# PART 7 — Descriptive table -------------------------------------------------
# Back-transform each trait to its original scale and summarise per species
# (n, mean, SD, median, range); export as CSV and as a formatted gt PNG.

vars_list <- list(
  Density = list(
    df   = density,
    col  = "log_density",
    back = exp,
    unit = "kg/m3"
  ),
  Young_modulus = list(
    df   = young_modulus,
    col  = "log_young_modulus",
    back = exp,
    unit = "MPa"
  ),
  UTS = list(
    df   = ultimate_tensile_strength,
    col  = "log_ultimate_tensile_strength",
    back = exp,
    unit = "MPa"
  ),
  maximum_strain = list(
    df   = maximum_strain,
    col  = "maximum_strain",
    back = identity,
    unit = "%"
  ),
  Specific_modulus = list(
    df   = specific_modulus,
    col  = "log_specific_modulus",
    back = exp,
    unit = "MPa.m3/kg"
  )
)

desc_tbl <- purrr::map_df(names(vars_list), function(nm) {
  v   <- vars_list[[nm]]
  df  <- v$df
  col <- v$col
  df$value_bt <- v$back(df[[col]])

  df %>%
    dplyr::filter(as.character(species) %in% species_levels) %>%
    dplyr::group_by(species) %>%
    dplyr::summarise(
      n      = n(),
      mean   = mean(value_bt, na.rm = TRUE),
      sd     = sd(value_bt,   na.rm = TRUE),
      median = median(value_bt, na.rm = TRUE),
      min    = min(value_bt,  na.rm = TRUE),
      max    = max(value_bt,  na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      trait     = nm,
      unit      = v$unit,
      mean_sd   = paste0(round(mean, 2), " ± ", round(sd, 2)),
      med       = round(median, 2),
      range_str = paste0(round(min, 2), " – ", round(max, 2))
    )
})

# ── CSV export ────────────────────────────────────────────────────────────────
desc_csv <- desc_tbl %>%
  dplyr::select(trait, unit, species, n, mean, sd, median, min, max) %>%
  dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 4))) %>%
  dplyr::arrange(trait, species)

readr::write_csv(
  desc_csv,
  here("Out", "interspe_lmer", "TABLE_DESCRIPTIVE_STATS.csv")
)
cat("[OK] Descriptive CSV saved\n")

# ── PNG export (gt) ───────────────────────────────────────────────────────────

trait_order <- c("Density", "Young_modulus", "UTS",
                 "maximum_strain", "Specific_modulus")

trait_labels <- c(
  Density             = "Density — ρ (kg/m³)",
  Young_modulus       = "Young's modulus — Ey (MPa)",
  UTS                 = "Ultimate tensile strength — UTS (MPa)",
  maximum_strain = "maximum strain — MD (%)",
  Specific_modulus    = "Specific modulus — E’ (MPa·m³/kg)"
)

desc_gt <- desc_tbl %>%
  dplyr::mutate(
    trait   = factor(trait, levels = trait_order),
    species = factor(as.character(species), levels = species_levels)
  ) %>%
  dplyr::arrange(trait, species) %>%
  dplyr::mutate(trait_label = trait_labels[as.character(trait)]) %>%
  dplyr::select(trait_label, species, n, mean_sd, med, range_str, unit) %>%
  gt(groupname_col = "trait_label") %>%
  tab_header(
    title    = md("**Descriptive statistics per mechanical trait and species**"),
    subtitle = md("*Back-transformed values · sp. X excluded · all valid observations retained*")
  ) %>%
  cols_label(
    species   = "Species",
    n         = "n",
    mean_sd   = "Mean ± SD",
    med       = "Median",
    range_str = "Range [min – max]",
    unit      = "Unit"
  ) %>%
  tab_style(
    style     = cell_text(style = "italic"),
    locations = cells_body(columns = species)
  ) %>%
  tab_style(
    style     = list(
      cell_text(weight = "bold", size = px(13)),
      cell_fill(color  = "grey92")
    ),
    locations = cells_row_groups()
  ) %>%
  cols_align(align = "center", columns = c(n, mean_sd, med, range_str, unit)) %>%
  cols_align(align = "left",   columns = species) %>%
  tab_options(
    row_group.font.weight      = "bold",
    table.font.size            = px(13),
    heading.title.font.size    = px(16),
    heading.subtitle.font.size = px(12),
    data_row.padding           = px(5),
    column_labels.font.weight  = "bold",
    table.width                = pct(100)
  ) %>%
  tab_footnote(
    footnote  = "Density, Ey, UTS and E’ back-transformed from log scale. maximum strain in raw %.",
    locations = cells_column_labels(columns = mean_sd)
  )

gtsave(
  desc_gt,
  filename = here("Out", "interspe_lmer", "TABLE_DESCRIPTIVE_STATS.png"),
  vwidth   = 1050,
  vheight  = 2300
)
cat("[OK] Descriptive table PNG saved\n")

# PART 7b — Global mean per trait (all species pooled) -----------------------
# Single-row-per-trait summary (n, mean, SD) across all species combined,
# exported as CSV.

global_means <- purrr::map_df(names(vars_list), function(nm) {
  v   <- vars_list[[nm]]
  df  <- v$df
  col <- v$col
  df$value_bt <- v$back(df[[col]])

  df %>%
    dplyr::filter(as.character(species) %in% species_levels) %>%
    dplyr::summarise(
      trait  = nm,
      unit   = v$unit,
      n      = n(),
      mean   = round(mean(value_bt,   na.rm = TRUE), 4),
      sd     = round(sd(value_bt,     na.rm = TRUE), 4),
      .groups = "drop"
    )
})

readr::write_csv(
  global_means,
  here("Out", "interspe_lmer", "TABLE_GLOBAL_MEANS.csv")
)
cat("[OK] Global means CSV saved\n")

# PART 8 — Word tables -------------------------------------------------------
# Assemble three publication-ready tables into a single .docx:
#   Table 1 descriptive stats (species x traits), Table 2 LMM summary
#   (LRT, R2m, R2c, ICC), Table 3 extreme species per trait.
library(flextable)
library(officer)

# ── Table 1: Descriptive statistics (species x traits) ───────────────────────

# Pivot desc_tbl to wide format: one row per species, one column per trait
t1_wide <- desc_tbl %>%
  dplyr::mutate(
    cell = paste0(round(mean, 1), " ± ", round(sd, 1)),
    trait_short = dplyr::case_when(
      trait == "Density"             ~ "Density\n(kg m⁻³)",
      trait == "Young_modulus"       ~ "Ey\n(MPa)",
      trait == "UTS"                 ~ "UTS\n(MPa)",
      trait == "maximum_strain" ~ "MD\n(%)",
      trait == "Specific_modulus"    ~ "E’\n(MPa·m³/kg)",
      TRUE ~ trait
    ),
    species_label = dplyr::case_when(
      as.character(species) == "bacaba"     ~ "O. bacaba",
      as.character(species) == "bataua"     ~ "O. bataua",
      as.character(species) == "oleracea"   ~ "E. oleracea",
      as.character(species) == "paramaca"   ~ "A. paramaca",
      as.character(species) == "sciophilum" ~ "A. sciophilum",
      TRUE ~ as.character(species)
    )
  ) %>%
  dplyr::select(species_label, trait_short, cell) %>%
  tidyr::pivot_wider(names_from = trait_short, values_from = cell) %>%
  dplyr::rename(Species = species_label)

# Species order
sp_order_labels <- c("O. bacaba", "O. bataua", "E. oleracea",
                     "A. paramaca", "A. sciophilum")
t1_wide <- t1_wide[match(sp_order_labels, t1_wide$Species), ]

ft1 <- flextable(t1_wide) %>%
  set_caption(caption = "Table 1. Descriptive statistics per species and mechanical trait (mean ± SD).") %>%
  bold(part = "header") %>%
  italic(j = "Species") %>%
  align(align = "center", part = "all") %>%
  align(j = "Species", align = "left", part = "body") %>%
  fontsize(size = 10, part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>%
  border_outer(part = "all", border = fp_border(width = 1.5)) %>%
  border_inner_h(part = "body", border = fp_border(width = 0.5)) %>%
  border_inner_v(part = "all",  border = fp_border(width = 0.5)) %>%
  autofit()

# ── Table 2: LMM summary ─────────────────────────────────────────────────────

# R2 marginal and conditional, computed from the full per-species model M3
# (one LMM per species). Because both variance components are species-specific
# under M3, the Nakagawa (2013) denominator uses the sample-size-weighted mean
# of the per-species between-individual and residual variances -- the standard
# extension for a heteroscedastic model (Nakagawa, Johnson & Schielzeth 2017),
# which is also invariant to the choice of reference species. The fixed-effect
# variance is the sample-size-weighted variance of the species means.
# NOTE: MuMIn::r.squaredGLMM() is not used: with a species-specific residual
# variance it inserts a single reference residual variance, making the R2 depend
# arbitrarily on the factor reference level.
# Extracted DIRECTLY from the joint glmmTMB M3 model (m_final), no re-fitting:
#   - species means           : fixef(m)$cond            (formula 0 + species)
#   - between-individual var   : diag(VarCorr(m)$cond$base_id)   (diagonal RE)
#   - residual var per species : exp(2 * fixef(m)$disp)   (gaussian dispersion
#     model uses a log-link on the residual SD, so var = exp(2*disp))
# n per species from the model frame; all four are in factor-level order.
nakagawa_r2_m3 <- function(m) {
  mu   <- as.numeric(glmmTMB::fixef(m)$cond)                     # species means
  vind <- as.numeric(diag(glmmTMB::VarCorr(m)$cond$base_id))     # between-individual var / species
  vres <- as.numeric(exp(2 * glmmTMB::fixef(m)$disp))            # residual var / species
  ni   <- as.numeric(table(m$frame$species))                    # n / species (same factor order)
  w    <- ni / sum(ni)
  vf   <- sum(w * (mu - sum(w * mu))^2)   # fixed-effect variance (weighted var of species means)
  va   <- sum(w * vind)                   # weighted-mean between-individual variance
  ve   <- sum(w * vres)                   # weighted-mean residual variance
  c(R2m = vf / (vf + va + ve), R2c = (vf + va) / (vf + va + ve))
}

r2_tbl <- purrr::imap_dfr(mods, function(m, nm) {
  r2 <- tryCatch(nakagawa_r2_m3(m), error = function(e) NULL)

  if (is.null(r2)) {
    return(tibble::tibble(key = nm, R2m = NA_real_, R2c = NA_real_))
  }

  tibble::tibble(
    key = nm,
    R2m = unname(r2["R2m"]),
    R2c = unname(r2["R2c"])
  )
})

# ICC removed: with a species-specific residual variance the ICC is no longer a
# single well-defined quantity, so it is not reported.

# Final table: no chi2, df or p value entered by hand
lmm_summary <- lrt_summary %>%
  dplyr::left_join(r2_tbl,  by = "key") %>%
  dplyr::mutate(
    chi2 = round(chi2, 2),
    df   = as.integer(df),
    R2m  = round(R2m, 3),
    R2c  = round(R2c, 3)
  ) %>%
  dplyr::select(
    Trait,
    chi2,
    df,
    p,
    R2m,
    R2c
  )

print(lmm_summary)

ft2 <- flextable(lmm_summary) %>%
  set_caption(
    caption = paste0(
      "Table 2. Summary of the joint mixed-effects model M3 (species-specific ",
      "mean, between-individual variance and residual variance, fitted with ",
      "glmmTMB). LRT χ², degrees of freedom and p-values are from a likelihood-",
      "ratio test of the overall species (mean) effect, comparing M3 with a null ",
      "model (common mean) sharing the same M3 variance structure; both fitted ",
      "by maximum likelihood. R²m = marginal R² (fixed effects only); ",
      "R²c = conditional R² (fixed and random effects)."
    )
  ) %>%
  set_header_labels(
    Trait = "Trait",
    chi2  = "LRT χ²",
    df    = "df",
    p     = "p",
    R2m   = "R²m",
    R2c   = "R²c"
  ) %>%
  bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = "Trait", align = "left", part = "body") %>%
  fontsize(size = 10, part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>%
  border_outer(
    part = "all",
    border = fp_border(width = 1.5)
  ) %>%
  border_inner_h(
    part = "body",
    border = fp_border(width = 0.5)
  ) %>%
  border_inner_v(
    part = "all",
    border = fp_border(width = 0.5)
  ) %>%
  autofit()

# ── Table 3: Extreme species per trait (from the M3 marginal means) ──────────

sp_labels_short <- c(
  bacaba = "O. bacaba", bataua = "O. bataua", oleracea = "E. oleracea",
  paramaca = "A. paramaca", sciophilum = "A. sciophilum"
)

# For each trait: estimated marginal means from the joint M3 model (back-
# transformed where the response was log-scaled), the highest and lowest species,
# the natural-scale percent difference, and the multiplicity-adjusted p (mvt) of
# the highest-vs-lowest contrast.
t3_rows <- purrr::map_df(trait_order, function(tr) {
  m   <- mods[[tr]]
  emm <- as.data.frame(emmeans::emmeans(m, ~ species, component = "cond"))
  is_log <- grepl("^log_", lmm_specs[[tr]]$response)
  emm$nat <- if (is_log) exp(emm$emmean) else emm$emmean
  emm <- emm[order(-emm$nat), , drop = FALSE]

  sp_high  <- as.character(emm$species[1])
  sp_low   <- as.character(emm$species[nrow(emm)])
  diff_pct <- round((emm$nat[nrow(emm)] - emm$nat[1]) / emm$nat[1] * 100, 0)
  diff_str <- ifelse(diff_pct > 0, paste0("+", diff_pct, "%"), paste0(diff_pct, "%"))

  pw  <- .m3_pairs(m)
  key <- paste0(pw$A, "-", pw$B)
  pv  <- pw$p.value[key %in% c(paste0(sp_high, "-", sp_low), paste0(sp_low, "-", sp_high))]
  p_str <- if (length(pv) == 0 || is.na(pv[1])) "NA" else
           if (pv[1] < 0.001) "<0.001" else formatC(pv[1], format = "f", digits = 3)

  tibble::tibble(
    Trait             = trait_labels[tr],
    `Highest species` = sp_labels_short[sp_high],
    `Lowest species`  = sp_labels_short[sp_low],
    `Difference (%)`  = diff_str,
    p                 = p_str
  )
})

ft3 <- flextable(t3_rows) %>%
  set_caption(caption = paste0(
    "Table 3. Highest and lowest species per mechanical trait, from the estimated ",
    "marginal means of the joint model M3 (for the log-transformed traits ρ, Ey, ",
    "UTS and E′, the back-transformed mean is a geometric mean). Difference (%) = ",
    "(lowest − highest) / highest × 100 on the natural scale. p = multiplicity-",
    "adjusted probability (multivariate-t) of the highest-versus-lowest contrast."
  )) %>%
  bold(part = "header") %>%
  italic(j = c("Highest species", "Lowest species")) %>%
  align(align = "center", part = "all") %>%
  align(j = "Trait", align = "left", part = "body") %>%
  fontsize(size = 10, part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>%
  border_outer(part = "all", border = fp_border(width = 1.5)) %>%
  border_inner_h(part = "body", border = fp_border(width = 0.5)) %>%
  border_inner_v(part = "all",  border = fp_border(width = 0.5)) %>%
  autofit()

# ── Word export (.docx) ──────────────────────────────────────────────────────

doc <- read_docx() %>%
  body_add_par("Table 1. Descriptive statistics", style = "heading 2") %>%
  body_add_flextable(ft1) %>%
  body_add_par("", style = "Normal") %>%         # empty line
  body_add_par("Table 2. LMM summary", style = "heading 2") %>%
  body_add_flextable(ft2) %>%
  body_add_par("", style = "Normal") %>%
  body_add_par("Table 3. Extreme species per trait", style = "heading 2") %>%
  body_add_flextable(ft3)

print(doc, target = here("Out", "interspe_lmer", "TABLES_WORD.docx"))
cat("[OK] Word tables saved\n")
