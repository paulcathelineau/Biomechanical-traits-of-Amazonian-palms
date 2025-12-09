# ====================== SETUP ======================
library(lme4)
library(lmerTest)      # ok à charger, mais on évite de forcer la conversion
library(DHARMa)
library(MuMIn)
library(performance)
library(pbkrtest)
library(emmeans)
library(broom.mixed)
library(ggplot2)
library(dplyr)
library(readr)
library(purrr)
set.seed(42)

# ====================== DOSSIERS ======================
root_dir <- "E:/R/04082025_MAIN_QII"
out_dir  <- file.path(root_dir, "Out/GLMM/PUBLICATION_PIPE")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fig_dir  <- file.path(out_dir, "figs"); dir.create(fig_dir, showWarnings = FALSE)

# ====================== MAP DF_CLEAN ======================
files <- c(
  specific_modulus =
    "E:/R/04082025_MAIN_QII/Out/GLMM/Outliers/specific_modulus_lmer_model_20251029-112058_DF_CLEAN_20251029-165524.rds",
  maximal_deformation =
    "E:/R/04082025_MAIN_QII/Out/GLMM/Outliers/maximal_deformation_lmer_model_20251029-112053_DF_CLEAN_20251029-165526.rds",
  density =
    "E:/R/04082025_MAIN_QII/Out/GLMM/Outliers/density_lmer_model_20251029-112100_DF_CLEAN_20251029-165528.rds",
  young_modulus =
    "E:/R/04082025_MAIN_QII/Out/GLMM/Outliers/young_modulus_lmer_model_20251029-112055_DF_CLEAN_20251029-165530.rds",
  ultimate_tensile_strength =
    "E:/R/04082025_MAIN_QII/Out/GLMM/Outliers/ultimate_tensile_strength_lmer_model_20251029-112050_DF_CLEAN_20251029-165532.rds"
)
responses <- names(files)

# Les DF_CLEAN sont déjà log-transformés -> on ne re-log pas
tr_map <- setNames(rep("none", length(responses)), responses)

# ====================== UTILITAIRES ======================
# 0) log helper
msg <- function(...) cat(sprintf(...), "\n")

# 1) Vérif structure DF_CLEAN
validate_df_clean <- function(df, response) {
  ok <- TRUE; notes <- c()
  req <- c("species","base_id", response)
  missing <- setdiff(req, names(df))
  if (length(missing) > 0) { ok <- FALSE; notes <- c(notes, paste("Colonnes manquantes:", paste(missing, collapse=", "))) }
  if (ok && !is.numeric(df[[response]])) { ok <- FALSE; notes <- c(notes, paste0("La variable '", response, "' n'est pas numérique.")) }
  if (ok && (nlevels(factor(df$species)) < 2)) { ok <- FALSE; notes <- c(notes, "Moins de 2 niveaux 'species'.") }
  list(ok=ok, notes=notes)
}

# 2) Fit LMM sur données déjà log
fit_one <- function(df, response, rand = "(1|base_id)") {
  # facteurs propres
  if (!is.factor(df$species)) df$species <- factor(df$species)
  if (!is.factor(df$base_id)) df$base_id <- factor(df$base_id)
  if (any(df[[response]] <= 0, na.rm = TRUE))
    warning("'", response, "' contient des valeurs <= 0 alors qu'elle est supposée log-transformée.")
  form_full <- as.formula(paste0(response, " ~ species + ", rand))
  form_null <- as.formula(paste0(response, " ~ ", rand))
  m_full <- lmer(form_full, data = df, REML = FALSE)
  m_null <- lmer(form_null, data = df, REML = FALSE)
  list(m_full=m_full, m_null=m_null)
}

# 3) DHARMa diagnostics
diag_one <- function(m) {
  res <- simulateResiduals(m)
  list(
    dharma_uniform  = testUniformity(res)$p.value,
    dharma_disp     = testDispersion(res)$p.value,
    dharma_outliers = testOutliers(res)$p.value,
    res = res
  )
}

# 4) Rapport complet (retourne une liste prête à exporter)
report_one <- function(df, response) {
  # valid
  v <- validate_df_clean(df, response)
  if (!v$ok) stop(paste(v$notes, collapse=" | "))
  
  # fit
  fit <- fit_one(df, response)
  m_full <- fit$m_full; m_null <- fit$m_null
  
  # DHARMa
  d_full <- diag_one(m_full)
  
  # R² / ICC
  r2    <- MuMIn::r.squaredGLMM(m_full)
  icc_v <- performance::icc(m_full)
  icc_val <- if (!is.null(icc_v$ICC_adjusted)) icc_v$ICC_adjusted else icc_v$ICC
  
  # LRT bootstrapé
  set.seed(42)
  pb <- PBmodcomp(m_full, m_null, nsim=10000)
  
  # emmeans (log -> back-transform naturel)
  if (nlevels(m_full@frame$species) < 2) stop("Moins de 2 niveaux d'espèce.")
  emm_log <- emmeans(m_full, ~ species)  # échelle modèle (log)
  emm_nat <- regrid(emm_log, transform="log", bias.adjust=TRUE)  # exp + correction de biais
  
  pairs_tk <- pairs(emm_nat, adjust="tukey") %>% as.data.frame()
  set.seed(42)
  pairs_ciB <- confint(pairs(emm_nat, adjust="tukey"), type="boot", nsim=5000) %>% as.data.frame()
  pairs_tk <- pairs_tk %>% mutate(ratio = exp(estimate))
  
  # effets (échelle log)
  es <- eff_size(emm_log, sigma = sigma(m_full), edf = df.residual(m_full))
  es_pairs <- contrast(es, method = "pairwise", adjust="tukey") %>% as.data.frame()
  
  # coefficients (robuste; pas de conversion lmerTest)
  coef_tab <- broom.mixed::tidy(m_full, effects="fixed", conf.int=TRUE, conf.method="profile")
  
  # figures (protégées)
  lab <- paste0(response, "_none")
  try({
    p_means <- emm_nat %>% as.data.frame() %>%
      ggplot(aes(species, response, ymin=asymp.LCL, ymax=asymp.UCL)) +
      geom_pointrange() + theme_minimal(base_size=12) +
      labs(x="Species", y=paste0(response, " (back-transformed)")) +
      coord_flip()
    ggsave(file.path(fig_dir, paste0("EMM_", lab, ".png")), p_means, width=6, height=4, dpi=300)
  }, silent=TRUE)
  
  try({
    png(file.path(fig_dir, paste0("DHARMa_", lab, ".png")), width=1200, height=900, res=150)
    plot(d_full$res); dev.off()
  }, silent=TRUE)
  
  list(
    response          = response,
    transform         = "none",
    formula           = deparse(formula(m_full)),
    N                 = nobs(m_full),
    AIC               = AIC(m_full),
    R2_marginal       = unname(r2[1]),
    R2_conditional    = unname(r2[2]),
    ICC               = icc_val,
    DHARMa_uniform_p  = d_full$dharma_uniform,
    DHARMa_disp_p     = d_full$dharma_disp,
    DHARMa_outliers_p = d_full$dharma_outliers,
    PB_LRT_stat       = pb$test["stat","obs"],
    PB_LRT_p          = pb$test["stat","p.value"],
    pairs_tukey       = pairs_tk,
    pairs_ci_boot     = pairs_ciB,
    effect_sizes      = es_pairs,
    coef_table        = coef_tab
  )
}

# ====================== ANALYSE (robuste aux erreurs) ======================
# Check chemins + print
check_files <- tibble(response = responses, path = unname(files), exists = file.exists(files))
print(check_files)
if (any(!check_files$exists)) stop("Certains DF_CLEAN manquent. Corrige 'files'.")

# safely: ne bloque pas toute la boucle si 1 trait plante
safe_report <- purrr::safely(report_one, otherwise = NULL, quiet = TRUE)

res_list <- purrr::map(responses, function(resp) {
  df_resp <- readRDS(files[[resp]])
  msg("Analyse '%s' : n=%d, colonnes=%s", resp, nrow(df_resp), paste(names(df_resp), collapse=", "))
  safe_report(df_resp, response = resp)
})

# Sépare succès/erreurs
res_ok    <- purrr::keep(res_list, ~ is.null(.x$error))
res_fail  <- purrr::keep(res_list, ~ !is.null(.x$error))

if (length(res_fail) > 0) {
  msg("---- ERREURS ----")
  for (i in seq_along(res_fail)) {
    msg("[%s] %s", responses[as.integer(names(res_fail))[i]], res_fail[[i]]$error$message)
  }
}

# Garde seulement les résultats valides
results <- lapply(res_ok, `[[`, "result")

# Si rien de valide, on arrête proprement
if (length(results) == 0) stop("Aucun modèle n'a abouti. Voir les erreurs ci-dessus.")

# ====================== EXPORTS ======================
recap <- map_dfr(results, ~ data.frame(
  response        = .x$response,
  transform       = .x$transform,
  formula         = .x$formula,
  N               = .x$N,
  AIC             = .x$AIC,
  R2_marginal     = .x$R2_marginal,
  R2_conditional  = .x$R2_conditional,
  ICC             = .x$ICC,
  DHARMa_uniform_p= signif(.x$DHARMa_uniform_p, 3),
  DHARMa_disp_p   = signif(.x$DHARMa_disp_p, 3),
  DHARMa_outliers_p= signif(.x$DHARMa_outliers_p, 3),
  PB_LRT_stat     = round(.x$PB_LRT_stat, 3),
  PB_LRT_p        = signif(.x$PB_LRT_p, 3)
))

write_csv(recap, file.path(out_dir, "00_RECAP_global_models.csv"))
print(recap)

# Exports détaillés (un CSV par réponse)
iw  <- function(x) write_csv(x, file.path(out_dir, paste0("pairs_tukey_",  x$response, ".csv")))
iwB <- function(x) write_csv(x, file.path(out_dir, paste0("pairs_ciBOOT_", x$response, ".csv")))
iwE <- function(x) write_csv(x, file.path(out_dir, paste0("effect_sizes_", x$response, ".csv")))
iwC <- function(x) write_csv(x, file.path(out_dir, paste0("coef_table_",   x$response, ".csv")))
walk(results, ~ iw(.x)); walk(results, ~ iwB(.x)); walk(results, ~ iwE(.x)); walk(results, ~ iwC(.x))
