################################################################################
# Librairies et répertoire de travail
################################################################################
library(tidyverse)
library(readxl)
library(janitor)
library(FactoMineR)
library(factoextra)
library(PerformanceAnalytics)
library(car)
library(lme4)
library(DHARMa)
library(ggeffects)
library(performance)
library(ggplot2)
library(MuMIn)

# Chemins et dossiers
setwd("E:/R/04082025_MAIN_QII/Data/")
xls_file <- "2025-10-06 Biomechanics data.xlsx"
diag_out_dir <- file.path(getwd(), "cache", "lmer_diagnostics")
dir.create(diag_out_dir, recursive = TRUE, showWarnings = FALSE)

################################################################################
# Import et mise en forme des données
################################################################################

morpho  <- read_excel(xls_file, sheet = 1) |> clean_names()
biomech <- read_excel(xls_file, sheet = 2) |> clean_names()

# Nettoyage des identifiants
morpho2 <- morpho |>
  mutate(base_id = gsub("-", "_", non_redundant_palm_id, fixed = TRUE))

biomech2 <- biomech |>
  mutate(
    base_id = sub("_(\\d+)$", "", sample_id),
    replica = as.integer(sub(".*_(\\d+)$", "\\1", sample_id))
  )

# Fusion des données
df <- biomech2 |>
  left_join(morpho2, by = "base_id", suffix = c("_bio", "_morpho")) |>
  mutate(
    base_id = factor(base_id),
    species = factor(species),
    site    = factor(site)
  ) |>
  select(sample_id, base_id, replica, everything())

################################################################################
# Sélection des variables pour l'ACP
################################################################################

# Variables d'intérêt
vars_for_pca <- c(
  # "weight",
  # "width",
  "thickness",
  "density",
  "ultimate_tensile_strength",
  "maximal_deformation",
  "young_modulus",
  "specific_modulus"
)

# Vérification de leur présence
missing_vars <- setdiff(vars_for_pca, names(df))
if (length(missing_vars) > 0) {
  stop("Les variables suivantes sont absentes du df : ", paste(missing_vars, collapse = ", "))
}

# Jeu de données pour l’ACP (on retire les lignes incomplètes)
palm <- df |> drop_na(all_of(vars_for_pca))
palm_numeric <- palm |> select(all_of(vars_for_pca))
rownames(palm_numeric) <- paste0("ID_", seq_len(nrow(palm_numeric)))

################################################################################
# ACP
################################################################################

pca <- PCA(palm_numeric, scale.unit = TRUE, graph = FALSE)
n_total <- nrow(palm_numeric)

# --- Construction propre de la matrice pour l’ACP
palm <- df |> tidyr::drop_na(all_of(vars_for_pca))
palm_numeric <- palm |> dplyr::select(all_of(vars_for_pca)) |> as.data.frame()
rownames(palm_numeric) <- paste0("ID_", seq_len(nrow(palm_numeric)))

# --- ACP
pca <- FactoMineR::PCA(palm_numeric, scale.unit = TRUE, graph = FALSE)
n_total <- nrow(palm_numeric)

# --- Cercle des corrélations (PC1 vs PC2) sans get_eig()
var_pct <- pca$eig[, 2]  # colonne "percentage of variance"
factoextra::fviz_pca_var(
  pca,
  axes = c(1, 2),
  col.var = "cos2",
  gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
  repel = TRUE,
  title = sprintf("Cercle des corrélations — PC1 (%.1f%%) vs PC2 (%.1f%%)",
                  var_pct[1], var_pct[2])
)


# Palette d'espèces personnalisée
palette_for_species <- c(
  "bataua"     = "#FFD84D", 
  "bacaba"     = "#3CB371", 
  "oleracea"   = "#66B2FF",
  "paramaca"   = "orange",
  "sciophilum" = "purple"
)

# Variance expliquée
fviz_eig(pca, addlabels = TRUE, ylim = c(0, 60),
         main = "Variance expliquée par composante")

# Coloration par espèce
fviz_pca_ind(
  pca,
  label = "none",
  habillage = palm$species,
  addEllipses = TRUE,
  palette = palette_for_species,
  pointshape = 16,
  pointsize = 2,
  title = paste0("ACP - Colorée par Espèce  |  Effectif total = ", n_total)
)

# Variables (contributions)
fviz_pca_var(pca,
             col.var = "contrib",
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE)



################################################################################
# Corrplot simple des 8 variables
################################################################################
op <- par(cex = 1.3)
chart.Correlation(
  palm_numeric,
  histogram = TRUE,
  method = "pearson",
  pch = 19,
  cex.labels = 1.2
)
par(op)

cor(df[, c("weight","width","thickness","density","ultimate_tensile_strength")], use = "complete.obs")

mod_vif <- lm(young_modulus ~ weight + width + thickness + density + ultimate_tensile_strength, data = df)
car::vif(mod_vif)

################################################################################
# Modèle biologique MOE
################################################################################
df <- df |>
  mutate(
    area = width * thickness,
    aspect_ratio = width / thickness,
    across(c(density, area, aspect_ratio), ~ scale(.)[,1])
  )

m1 <- lmer(young_modulus ~ density + 
             (1|base_id) + (1|species) + (1|site), data = df)

m2 <- lmer(young_modulus ~ density + (1 + density | species) + (1|site) + (1|base_id), data = df)
AICc(m1, m2)
anova(m1, m2)
summary(m2)
res <- simulateResiduals(m2)
plot(fitted(m2), resid(m2))
qqnorm(resid(m2)); qqline(resid(m2))
plot(res)

# ==== Stats à afficher (m2 = pentes aléatoires par espèce) ====
r2_vals  <- performance::r2(m2)
r2_marg  <- as.numeric(r2_vals$R2_marginal)
r2_cond  <- as.numeric(r2_vals$R2_conditional)

lrt_tab  <- anova(m1, m2, refit = FALSE)   # comparaison par LRT
chi2     <- as.numeric(lrt_tab$Chisq[2])
df_lrt   <- as.numeric(lrt_tab$Df[2])
p_lrt    <- as.numeric(lrt_tab$`Pr(>Chisq)`[2])

lab_stats <- sprintf("R² marginal = %.3f\nR² conditionnel = %.3f\nLRT: χ²(%d)=%.2f, p=%.3g",
                     r2_marg, r2_cond, df_lrt, chi2, p_lrt)

# ==== Prédictions pour lignes par espèce ====
# type = "re" => inclut intercepts/pentes aléatoires d'espèce
pred_species <- ggeffects::ggpredict(m2, terms = c("density [all]", "species"), type = "random") |>
  dplyr::rename(species = group)

# Palette alignée aux niveaux réellement présents
pal_vals <- palette_for_species[intersect(names(palette_for_species), levels(df$species))]

# (Optionnel) courbe globale des effets fixes pour contexte
pred_global <- ggeffects::ggpredict(m2, terms = "density [all]")

# ==== Graphique ====
ggplot() +
  # Nuage de points (bruts)
  geom_point(data = df, aes(x = density, y = young_modulus, color = species),
             alpha = 0.45, size = 1.3) +
  # (optionnel) ruban IC global (effets fixes)
  geom_ribbon(data = pred_global, aes(x = x, ymin = conf.low, ymax = conf.high),
              inherit.aes = FALSE, alpha = 0.10) +
  # (optionnel) ligne globale (effets fixes)
  geom_line(data = pred_global, aes(x = x, y = predicted),
            inherit.aes = FALSE, linewidth = 1.0) +
  # Rubans IC par espèce
  geom_ribbon(data = pred_species,
              aes(x = x, ymin = conf.low, ymax = conf.high, fill = species),
              alpha = 0.10, color = NA) +
  # Lignes par espèce (intercepts ET pentes spécifiques)
  geom_line(data = pred_species, aes(x = x, y = predicted, color = species),
            linewidth = 1.2) +
  # Encadré R² + p-value LRT
  annotate("label", x = Inf, y = Inf, label = lab_stats,
           hjust = 1.05, vjust = 1.1, size = 4.2) +
  scale_color_manual(values = pal_vals, drop = FALSE) +
  scale_fill_manual(values = pal_vals, drop = FALSE) +
  labs(
    x = "Density (scaled)",              # renomme en kg/m³ si non standardisée
    y = "Young's modulus (MPa)",
    color = "Species", fill = "Species",
    title = "MOE ~ Density avec pentes par espèce (GLMM)",
    subtitle = "Lignes colorées = prédictions m2 (intercepts et pentes aléatoires par espèce)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

################################################################################
# Modèle biologique UTS
################################################################################
df <- df |>
  mutate(
    across(c(density, area, aspect_ratio), ~ scale(.)[,1])
  )

m1 <- lmer(ultimate_tensile_strength ~ density + 
             (1|base_id) + (1|species) + (1|site), data = df)

m2 <- lmer(ultimate_tensile_strength  ~ density + (1 + density | species) + (1|site) + (1|base_id), data = df)
AICc(m1, m2)
anova(m1, m2)
summary(m2)
res <- simulateResiduals(m2)
plot(fitted(m2), resid(m2))
qqnorm(resid(m2)); qqline(resid(m2))
plot(res)

# ==== Stats à afficher (m2 = pentes aléatoires par espèce) ====
r2_vals  <- performance::r2(m2)
r2_marg  <- as.numeric(r2_vals$R2_marginal)
r2_cond  <- as.numeric(r2_vals$R2_conditional)

lrt_tab  <- anova(m1, m2, refit = FALSE)   # comparaison par LRT
chi2     <- as.numeric(lrt_tab$Chisq[2])
df_lrt   <- as.numeric(lrt_tab$Df[2])
p_lrt    <- as.numeric(lrt_tab$`Pr(>Chisq)`[2])

lab_stats <- sprintf("R² marginal = %.3f\nR² conditionnel = %.3f\nLRT: χ²(%d)=%.2f, p=%.3g",
                     r2_marg, r2_cond, df_lrt, chi2, p_lrt)

# ==== Prédictions pour lignes par espèce ====
# type = "re" => inclut intercepts/pentes aléatoires d'espèce
pred_species <- ggeffects::ggpredict(m2, terms = c("density [all]", "species"), type = "random") |>
  dplyr::rename(species = group)

# Palette alignée aux niveaux réellement présents
pal_vals <- palette_for_species[intersect(names(palette_for_species), levels(df$species))]

# (Optionnel) courbe globale des effets fixes pour contexte
pred_global <- ggeffects::ggpredict(m2, terms = "density [all]")

# ==== Graphique ====
ggplot() +
  # Nuage de points (bruts)
  geom_point(data = df, aes(x = density, y = ultimate_tensile_strength, color = species),
             alpha = 0.45, size = 1.3) +
  # (optionnel) ruban IC global (effets fixes)
  geom_ribbon(data = pred_global, aes(x = x, ymin = conf.low, ymax = conf.high),
              inherit.aes = FALSE, alpha = 0.10) +
  # (optionnel) ligne globale (effets fixes)
  geom_line(data = pred_global, aes(x = x, y = predicted),
            inherit.aes = FALSE, linewidth = 1.0) +
  # Rubans IC par espèce
  geom_ribbon(data = pred_species,
              aes(x = x, ymin = conf.low, ymax = conf.high, fill = species),
              alpha = 0.10, color = NA) +
  # Lignes par espèce (intercepts ET pentes spécifiques)
  geom_line(data = pred_species, aes(x = x, y = predicted, color = species),
            linewidth = 1.2) +
  # Encadré R² + p-value LRT
  annotate("label", x = Inf, y = Inf, label = lab_stats,
           hjust = 1.05, vjust = 1.1, size = 4.2) +
  scale_color_manual(values = pal_vals, drop = FALSE) +
  scale_fill_manual(values = pal_vals, drop = FALSE) +
  labs(
    x = "Density (scaled)",              # renomme en kg/m³ si non standardisée
    y = "Young's modulus (MPa)",
    color = "Species", fill = "Species",
    title = "MOE ~ Density avec pentes par espèce (GLMM)",
    subtitle = "Lignes colorées = prédictions m2 (intercepts et pentes aléatoires par espèce)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )