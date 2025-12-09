# --- Librairies minimales ---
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

# --- Données ---
setwd("E:/R/04082025_MAIN_QII/Out/")

files <- c(
  maximal_deformation =
    "E:/R/04082025_MAIN_QII/Outliers/maximal_deformation_lmer_model_20251030-150506_DF_CLEAN_20251030-160820.rds",
  density =
    "E:/R/04082025_MAIN_QII/Outliers/density_lmer_model_20251030-150513_DF_CLEAN_20251030-160822.rds",
  young_modulus =
    "E:/R/04082025_MAIN_QII/Outliers/young_modulus_lmer_model_20251030-150508_DF_CLEAN_20251030-160825.rds",
  ultimate_tensile_strength =
    "E:/R/04082025_MAIN_QII/Outliers/ultimate_tensile_strength_lmer_model_20251030-150504_DF_CLEAN_20251030-160829.rds"
)

missing <- names(files)[!file.exists(files)]
if (length(missing) > 0) stop(sprintf("Fichiers manquants pour: %s", paste(missing, collapse = ", ")))

dfs <- setNames(lapply(files, readRDS), names(files))
list2env(dfs, envir = .GlobalEnv)

# -------------------------------------------------------------------------
# 1) Modèles ML (tests) puis update en REML pour estimation finale
# -------------------------------------------------------------------------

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


# Analyse post-hoc --------------------------------------------------------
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
# ---- utilitaire : fabrique les lettres (inchangé) ----
make_letters_df <- function(model, factor_name = "species") {
  emm <- emmeans::emmeans(model, reformulate(factor_name))     # échelle du modèle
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

# ---- lettres pour chaque variable (inchangé) ----
letters_list <- list(
  Density             = make_letters_df(model_df_d_REML,  "species"),
  Maximal_deformation = make_letters_df(model_gauss_REML, "species"),
  Young_modulus       = make_letters_df(model_df_y_REML,  "species"),
  UTS                 = make_letters_df(model_df_u_REML,  "species")
)

make_plot <- function(nm, model, raw_df, letters_df, show_x_text = FALSE, show_y_text = TRUE) {
  # données sur l’échelle du modèle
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
      
      # ---- Axe X ----
      axis.text.x  = if (show_x_text) 
        element_text(size = 30, angle = 15, hjust = 0.5, vjust = 0.5) 
      else 
        element_blank(),
      
      axis.ticks.x = if (show_x_text) element_line() else element_blank(),
      axis.title.x = element_blank(),
      
      # ---- Axe Y ----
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


# # réserver la place de l’axe X pour p1–p3 (grob présent mais invisible)
# reserve_x <- theme(
#   axis.text.x  = element_text(size = 16, colour = NA),
#   axis.ticks.x = element_line(colour = NA),
#   axis.title.x = element_text(colour = NA)
# )
# p1 <- p1 + reserve_x
# p2 <- p2 + reserve_x
# p3 <- p3 + reserve_x
# # p4 garde l’axe X visible

# ALIGNE les axes Y à gauche (bande commune)
aligned <- cowplot::align_plots(p1, p2, p3, p4, align = "v", axis = "l")

g <- cowplot::plot_grid(plotlist = aligned, ncol = 1,
                        rel_heights = c(1, 1, 1, 1.5), labels = NULL)
print(g)

# =======================
#  Tableau récap post-hoc
# =======================
# On fabrique un data.frame long avec les paires Tukey pour chaque variable,
# et on l’affiche avec sjPlot (joli rendu HTML/Word/PNG selon viewer).
posthoc_tbl <- do.call(rbind, lapply(names(mods), function(nm) {
  emm <- emmeans::emmeans(mods[[nm]], ~ species)          # échelle du modèle
  pw  <- as.data.frame(pairs(emm, adjust = "tukey"))
  # petites colonnes utiles + étoiles
  pw$var        <- nm
  pw$sig        <- cut(pw$p.value,
                       breaks = c(-Inf, .001, .01, .05, Inf),
                       labels = c("***","**","*","ns"),
                       right = FALSE)
  pw[, c("var","contrast","estimate","SE","df","t.ratio","p.value","sig")]
}))

# Option : arrondir joliment
posthoc_tbl$estimate <- round(posthoc_tbl$estimate, 3)
posthoc_tbl$SE       <- round(posthoc_tbl$SE, 3)
posthoc_tbl$t.ratio  <- round(posthoc_tbl$t.ratio, 3)
posthoc_tbl$p.value  <- signif(posthoc_tbl$p.value, 3)

# Tableau façon sjPlot
sjPlot::tab_df(
  posthoc_tbl,
  title = "Post-hoc Tukey (échelle du modèle, α = 0.05)",
  sort.column = NULL,   # on garde l’ordre
  show.rownames = FALSE,
  alternate.rows = TRUE
)
