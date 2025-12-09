# ======================================================================
# Auteur : Paul Cathelineau
# Date : 2025-12-09
# Objet  : 
# PARTIE 1 : Données
# - Librairies, data, fonctions utiles, transformation des variables
# PARTIE 2 : Modèles
# - Modèle avec test drop1()-> significativité effet fixe
# - Modèle avec test ranova()-> significativité effet aléatoire
# ======================================================================


# PARTIE 1 : DONNEES ------------------------------------------------------

# Librairies --------------------------------------------------------------
library(glmmTMB)
library(DHARMa)
library(car)
library(sjPlot)
library(readr)
library(dplyr)
library(lmerTest)     # ranova(), Satterthwaite/KR
library(emmeans)
library(multcomp)
library(multcompView)
library(ggplot2)
library(cowplot)
library(lme4)
library(gt)
library(scales)

# Data --------------------------------------------------------------------

# Chemin à adapter si besoin
global_rds <- "E:/R/04082025_MAIN_QII/Data/interspe_lmer_diagnostics/interspe_lmer_models.rds"
glob <- readRDS(global_rds)

mods_diag <- glob$models
print(names(mods_diag))
# On s'assure d'avoir les 4 variables d'intérêt
needed <- c("density", "maximal_deformation", "young_modulus", "ultimate_tensile_strength")
stopifnot(all(needed %in% names(mods_diag)))


# Fonctions utilitaires ---------------------------------------------------

prepare_from_global_model <- function(mod, response_name, transform = c("log", "none"),
                                      alpha = 0.005) {
  transform <- match.arg(transform)
  lower <- alpha / 2
  upper <- 1 - alpha / 2
  
  df_y <- stats::model.frame(mod)
  
  if (!response_name %in% names(df_y)) {
    stop("Variable ", response_name, " introuvable dans le model.frame.")
  }
  
  if (transform == "log") {
    n0 <- nrow(df_y)
    df_y <- df_y |>
      dplyr::filter(is.finite(.data[[response_name]]),
                    .data[[response_name]] > 0)
    n1 <- nrow(df_y)
    message("[", response_name, "] log-transform: ",
            n1, "/", n0, " lignes conservées (", n0 - n1, " exclues).")
    resp_col <- paste0("log_", response_name)
    df_y <- df_y |>
      dplyr::mutate(!!resp_col := log(.data[[response_name]]))
  } else {
    resp_col <- response_name
  }
  
  form <- stats::as.formula(paste0(resp_col, " ~ species + (1 | base_id)"))
  m1 <- lme4::lmer(form, data = df_y)
  
  set.seed(42)
  res <- DHARMa::simulateResiduals(m1, refit = FALSE)
  r   <- as.numeric(res$scaledResiduals)
  
  lower <- alpha / 2
  upper <- 1 - alpha / 2
  is_out <- (r < lower | r > upper)
  
  mf <- stats::model.frame(m1)
  used_ids <- as.integer(rownames(mf))
  if (any(is.na(used_ids))) {
    df_y <- df_y |>
      dplyr::mutate(.row_id_tmp = dplyr::row_number())
    m1 <- lme4::lmer(form, data = df_y)
    mf <- stats::model.frame(m1)
    used_ids <- mf$.row_id_tmp
  }
  out_ids <- used_ids[is_out]
  
  message("[", response_name, "] Nombre d'outliers DHARMa : ", length(out_ids))
  
  if (length(out_ids) > 0) {
    # On retire les lignes correspondant à ces outliers
    keep <- ! (seq_len(nrow(df_y)) %in% match(out_ids, used_ids))
    df_clean <- df_y[keep, , drop = FALSE]
  } else {
    df_clean <- df_y
  }
  
  invisible(list(
    df_clean = df_clean,
    resp_col = resp_col,
    n_out    = length(out_ids)
  ))
}


# Transformation des variables --------------------------------------------

prep_d  <- prepare_from_global_model(mods_diag[["density"]],
                                     response_name = "density",
                                     transform = "log")
prep_md <- prepare_from_global_model(mods_diag[["maximal_deformation"]],
                                     response_name = "maximal_deformation",
                                     transform = "none")
prep_y  <- prepare_from_global_model(mods_diag[["young_modulus"]],
                                     response_name = "young_modulus",
                                     transform = "log")
prep_u  <- prepare_from_global_model(mods_diag[["ultimate_tensile_strength"]],
                                     response_name = "ultimate_tensile_strength",
                                     transform = "log")

# On recrée les objets "comme avant" pour ne pas toucher au reste du script
density                   <- prep_d$df_clean
maximal_deformation       <- prep_md$df_clean
young_modulus             <- prep_y$df_clean
ultimate_tensile_strength <- prep_u$df_clean

# TRANSFORMATION :
#  - density contient maintenant "log_density"
#  - young_modulus contient "log_young_modulus"
#  - ultimate_tensile_strength contient "log_ultimate_tensile_strength"
#  - maximal_deformation est encore en % ici (on divisera par 100 dans la partie modèle)


# PARTIE 2 : MODELES ------------------------------------------------------
# Modèle test avec Maximum likelihood puis REML ---------------------------

# Density (log-transformed)
df_d <- density
stopifnot(all(c("log_density","species","base_id") %in% names(df_d)))
model_df_d <- lmer(log_density ~ species + (1 | base_id), data = df_d, REML = FALSE)
cat("\n[Density] Effets fixes (ML):\n"); print(drop1(model_df_d, test = "Chisq"))
cat("\n[Density] Anova II (ML):\n");     print(car::Anova(model_df_d, type = "II"))
cat("\n[Density] Effet aléatoire (ranova, ML):\n"); print(ranova(model_df_d))

# Maximal deformation (fraction 0-1)
df_md <- maximal_deformation
stopifnot(all(c("maximal_deformation","species","base_id") %in% names(df_md)))
df_md$maximal_deformation <- df_md$maximal_deformation / 100
model_gauss <- lmer(maximal_deformation ~ species + (1 | base_id), data = df_md, REML = FALSE)
cat("\n[MaxDefo] Effets fixes (ML):\n"); print(drop1(model_gauss, test = "Chisq"))
cat("\n[MaxDefo] Anova II (ML):\n");     print(car::Anova(model_gauss, type = "II"))
cat("\n[MaxDefo] Effet aléatoire (ranova, ML):\n"); print(ranova(model_gauss))

# Young modulus (log-transformed)
df_y <- young_modulus
stopifnot(all(c("log_young_modulus","species","base_id") %in% names(df_y)))
model_df_y <- lmer(log_young_modulus ~ species + (1 | base_id), data = df_y, REML = FALSE)
cat("\n[Young] Effets fixes (ML):\n"); print(drop1(model_df_y, test = "Chisq"))
cat("\n[Young] Anova II (ML):\n");     print(car::Anova(model_df_y, type = "II"))
cat("\n[Young] Effet aléatoire (ranova, ML):\n"); print(ranova(model_df_y))

# UTS (log-transformed)
df_u <- ultimate_tensile_strength
stopifnot(all(c("log_ultimate_tensile_strength","species","base_id") %in% names(df_u)))
model_df_u <- lmer(log_ultimate_tensile_strength ~ species + (1 | base_id), data = df_u, REML = FALSE)
cat("\n[UTS] Effets fixes (ML):\n"); print(drop1(model_df_u, test = "Chisq"))
cat("\n[UTS] Anova II (ML):\n");     print(car::Anova(model_df_u, type = "II"))
cat("\n[UTS] Effet aléatoire (ranova, ML):\n"); print(ranova(model_df_u))

# --- Update en REML (modèles finaux pour estimation / post hoc) ---
model_df_d_REML  <- update(model_df_d,  REML = TRUE)
model_gauss_REML <- update(model_gauss, REML = TRUE)
model_df_y_REML  <- update(model_df_y,  REML = TRUE)
model_df_u_REML  <- update(model_df_u,  REML = TRUE)

# Vérif rapide
mods <- list(
  Density = model_df_d_REML,
  Maximal_deformation = model_gauss_REML,
  Young_modulus = model_df_y_REML,
  UTS = model_df_u_REML
)

lapply(names(mods), function(nm) {
  cat("\n=== Summary (REML) —", nm, "===\n")
  print(summary(mods[[nm]]))
})

# Tableau joli pour le rapport
sjPlot::tab_model(model_df_d_REML, model_gauss_REML, model_df_y_REML, model_df_u_REML)

# Analyse post-hoc & graphiques -------------------------------------------

# Labels des variables
var_labels <- c(
  "Young_modulus"       = "MOE",
  "UTS"                 = "σmax",
  "Maximal_deformation" = "εmax",
  "Density"             = "ρ"
)

species_labels_chr <- c(
  bacaba     = "italic(Oenocarpus)~italic(bacaba)",
  bataua     = "italic(Oenocarpus)~italic(bataua)",
  oleracea   = "italic(Euterpe)~italic(oleracea)",
  paramaca   = "italic(Astrocaryum)~italic(paramaca)",
  sciophilum = "italic(Astrocaryum)~italic(sciophilum)"
)
species_levels <- names(species_labels_chr)

make_letters_df <- function(model, factor_name = "species") {
  emm <- emmeans::emmeans(model, reformulate(factor_name))
  levs <- as.character(as.data.frame(emm)[[factor_name]])
  pw <- as.data.frame(pairs(emm, adjust = "tukey"))
  pw$A <- trimws(sub("\\s*-\\s*.*", "", pw$contrast))
  pw$B <- trimws(sub(".*-\\s*",     "", pw$contrast))
  pw <- subset(pw, A %in% levs & B %in% levs & !is.na(p.value))
  if (!nrow(pw)) {
    lc <- setNames(rep("a", length(levs)), levs)
  } else {
    pvec <- setNames(pw$p.value, paste0(pw$A, "-", pw$B))
    lc <- multcompView::multcompLetters(pvec, threshold = 0.05)$Letters
    lc <- lc[levs]; names(lc) <- levs
  }
  data.frame(species = factor(levs, levels = levs, ordered = TRUE),
             letters = unname(lc), stringsAsFactors = FALSE)
}

letters_list <- list(
  Density             = make_letters_df(model_df_d_REML,  "species"),
  Maximal_deformation = make_letters_df(model_gauss_REML, "species"),
  Young_modulus       = make_letters_df(model_df_y_REML,  "species"),
  UTS                 = make_letters_df(model_df_u_REML,  "species")
)

make_plot <- function(nm, model, raw_df, letters_df, show_x_text = FALSE, show_y_text = TRUE) {
  raw_df <- switch(
    nm,
    "Density"             = transform(raw_df, response = exp(log_density)),
    "Young_modulus"       = transform(raw_df, response = exp(log_young_modulus)),
    "UTS"                 = transform(raw_df, response = exp(log_ultimate_tensile_strength)),
    "Maximal_deformation" = transform(raw_df, response = maximal_deformation / 100),
    raw_df
  )
  raw_df$species <- factor(as.character(raw_df$species),
                           levels = species_levels, ordered = TRUE)
  
  ymax_by_species <- tapply(raw_df$response, raw_df$species, max, na.rm = TRUE)
  rng  <- diff(range(raw_df$response, na.rm = TRUE))
  step <- if (is.finite(rng) && rng > 0) 0.06 * rng else 0.06 * max(raw_df$response, na.rm = TRUE)
  
  myletters_df <- letters_df
  myletters_df$species <- factor(as.character(myletters_df$species),
                                 levels = species_levels, ordered = TRUE)
  myletters_df$y <- ymax_by_species[as.character(myletters_df$species)] + step
  top_cap <- max(myletters_df$y, na.rm = TRUE) + 0.5 * step
  
  ggplot(raw_df, aes(x = species, y = response)) +
    geom_boxplot(width = 0.40, colour = "black", fill = NA,
                 outlier.shape = 16, linewidth = 0.6) +
    stat_summary(fun = mean, colour = "black", geom = "point",
                 shape = 18, size = 8) +
    geom_text(data = myletters_df, aes(x = species, y = y, label = letters),
              inherit.aes = FALSE, colour = "black", size = 12,
              fontface = "bold", vjust = 0) +
    labs(x = NULL, y = var_labels[[nm]]) +
    scale_x_discrete(
      limits = species_levels, drop = FALSE,
      labels = function(x) parse(text = species_labels_chr[x]),
      expand = expansion(add = 0.35)
    ) +
    scale_y_continuous(limits = c(0, top_cap), expand = expansion(mult = c(0.02, 0.12))) +
    coord_cartesian(ylim = c(NA, top_cap), clip = "off") +
    theme_classic(base_size = 30) +
    theme(
      legend.position = "none",
      axis.text.x  = if (show_x_text)
        element_text(size = 30, angle = 15, hjust = 0.5, vjust = 0.5)
      else
        element_blank(),
      axis.ticks.x = if (show_x_text) element_line() else element_blank(),
      axis.title.x = element_blank(),
      axis.text.y  = if (show_y_text)
        element_text(size = 35, family = "Courier")
      else
        element_blank(),
      axis.title.y = element_text(
        size   = 35,
        vjust  = 0.5,
        hjust  = 0.5,
        margin = margin(r = 50)
      ),
      plot.margin  = margin(t = 10, r = 50, b = 0, l = 20),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6)
    )
}

p1 <- make_plot("Density",             model_df_d_REML,  density,                   letters_list$Density,             FALSE, TRUE)
p2 <- make_plot("Maximal_deformation", model_gauss_REML, maximal_deformation,       letters_list$Maximal_deformation, FALSE, TRUE)
p3 <- make_plot("Young_modulus",       model_df_y_REML,  young_modulus,             letters_list$Young_modulus,       FALSE, TRUE)
p4 <- make_plot("UTS",                 model_df_u_REML,  ultimate_tensile_strength, letters_list$UTS,                 TRUE,  TRUE)

aligned <- cowplot::align_plots(p1, p2, p3, p4, align = "v", axis = "l")
g <- cowplot::plot_grid(plotlist = aligned, ncol = 1,
                        rel_heights = c(1, 1, 1, 1.5), labels = NULL)
print(g)

# Tableau post-hoc --------------------------------------------------------

posthoc_tbl <- do.call(rbind, lapply(names(mods), function(nm) {
  emm <- emmeans::emmeans(mods[[nm]], ~ species)
  pw  <- as.data.frame(pairs(emm, adjust = "tukey"))
  
  pw$var <- nm
  pw$sig <- pw$p.value < 0.05
  
  pw[, c("var","contrast","estimate","SE","df","t.ratio","p.value","sig")]
}))

# --- Mise en forme ---
posthoc_tbl <- posthoc_tbl %>%
  mutate(
    estimate = round(estimate, 3),
    SE       = round(SE, 3),
    t.ratio  = round(t.ratio, 3),
    p.value  = signif(p.value, 3)
  )

# === Tableau esthétique sans couleurs ===
posthoc_gt <- posthoc_tbl %>%
  gt() %>%
  tab_header(
    title = md("**Contrastes post-hoc (Tukey)**"),
    subtitle = md("*Comparaisons entre espèces — modèles mixtes (REML)*")
  ) %>%
  cols_label(
    var      = "Variable",
    contrast = "Contraste",
    estimate = "Estimate",
    SE       = "SE",
    df       = "df",
    t.ratio  = "t-ratio",
    p.value  = "p (Tukey)",
    sig      = "Sig."
  ) %>%
  # === p-values significatives en gras ===
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_body(
      columns = p.value,
      rows = sig == TRUE
    )
  ) %>%
  # masquer la colonne sig (interne)
  cols_hide(columns = c(sig)) %>%
  tab_options(
    table.font.size = px(14),
    heading.title.font.size = px(20),
    heading.subtitle.font.size = px(14),
    table.width = pct(100),
    column_labels.font.weight = "bold",
    data_row.padding = px(4)
  )

posthoc_gt

