# ===================================================================
# 1. Charger les packages nécessaires
# ===================================================================

library(dplyr)
library(ggplot2)
library(FactoMineR)
library(factoextra)
library(vegan)
library(RColorBrewer)
library(reshape2)
library(multcomp)
library(ggpubr)
library(mctest)
library(corrplot)
library(PerformanceAnalytics)
library(candisc)   # pour l'analyse canonique discriminante (CVA)
library(MASS)      # optionnel, pour lda() si tu veux comparer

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
  "weight",
  "width",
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

# Facteurs (Site, Species) + variables Annotatives (Distance, Enclosure)
palm_factors <- palm_raw %>%
  transmute(
    Site      = as.factor(site),
    Species   = tolower(as.character(species)),
    Distance  = distance,
    Enclosure = enclosure
  )

# Variables quantitatives pour l’ACP :
# on enlève les colonnes non-numériques + les colonnes factor/annotatives
palm_numeric <- palm_raw %>%
  select(-site, -species, -distance, -enclosure) %>%
  select(where(is.numeric))

# Synchroniser lignes complètes sur palm_numeric
valid_rows <- complete.cases(palm_numeric)
palm_numeric <- palm_numeric[valid_rows, , drop = FALSE]
palm_factors <- palm_factors[valid_rows, , drop = FALSE]

# Combiner
palm <- cbind(palm_factors, palm_numeric)

# Palette de couleurs

species_pal <- c(
  "bataua"     = "#FFD84D", 
  "bacaba"     = "#3CB371", 
  "oleracea"   = "#66B2FF",
  "paramaca"   = "orange",
  "sciophilum" = "purple"
)


# Harmoniser la casse et fixer les niveaux
palm$Species <- tolower(palm$Species)
palm$Species <- factor(palm$Species, levels = names(species_pal))

## ==== Comptages (comme tu as) ====
n_total <- nrow(palm)

sp_levels <- levels(palm$Species)                 # ex: "bataua","bacaba",...
sp_tab    <- table(palm$Species)
sp_counts <- setNames(integer(length(sp_levels)), sp_levels)
sp_counts[names(sp_tab)] <- as.integer(sp_tab)
sp_label_levels <- paste0(sp_levels, " (n=", sp_counts[sp_levels], ")")
sp_label_map    <- setNames(sp_label_levels, sp_levels)
palm$Species_lab <- factor(sp_label_map[as.character(palm$Species)],
                           levels = sp_label_levels)

## ==== Palette alignée aux libellés ====
# 1) couleurs dans l'ordre des espèces brutes
sp_colors_raw <- unname(species_pal[sp_levels])
# 2) réindexées dans l'ordre exact des niveaux de Species_lab (libellés avec n=..)
sp_colors_lab <- setNames(sp_colors_raw, sp_label_levels)
# 3) vecteur final pour fviz (sans noms, strictement dans l'ordre des niveaux d'habillage)
palette_for_species <- unname(sp_colors_lab[levels(palm$Species_lab)])

## Sites (fixer l’ordre si souhaité)
palm$Site <- factor(palm$Site, levels = c("NOUR","MC87","GALB"))
site_levels <- levels(palm$Site)
site_tab    <- table(palm$Site)
site_counts <- setNames(rep(0L, length(site_levels)), site_levels)
site_counts[names(site_tab)] <- as.integer(site_tab)
site_label_levels <- paste0(site_levels, " (n=", site_counts[site_levels], ")")
site_label_map    <- setNames(site_label_levels, site_levels)
palm$Site_lab <- factor(site_label_map[as.character(palm$Site)],
                        levels = site_label_levels)

# ===================================================================
# 3. ACP avec habillage par Espèce et Site
# ===================================================================
# On donne les données non standardisées à PCA, avec scale.unit=TRUE
rownames(palm_numeric) <- paste0("ID_", 1:nrow(palm_numeric))
pca <- PCA(palm_numeric, scale.unit = TRUE, graph = FALSE)

# Graphiques ACP
fviz_eig(pca, addlabels = TRUE, ylim = c(0, 60), main = "Variance expliquée par composante")


## ==== ACP couleurs par Espèce avec effectifs dans la légende ====
fviz_pca_ind(
  pca,
  label = "none",
  habillage = palm$Species_lab,     # légende = "espèce (n=…)"
  addEllipses = TRUE,
  palette = palette_for_species,    # <— aligné aux niveaux de Species_lab
  pointshape = 16,
  pointsize = 2,
  title = paste0("ACP - Colorée par Espèce  |  Effectif total = ", n_total)
)


# Colorée par Ditance du centre de la Montagne couronnée
fviz_pca_ind(
  pca,
  label = "none",
  habillage = as.factor(palm$Distance),         # légende = "site (n=…)"
  addEllipses = TRUE,
  title = paste0("ACP - Colorée par Ditance du centre de la Montagne couronnée  |  Effectif total = ", n_total)
)

# Colorée par critère dans/en_dehors de la montagne couronnnée
fviz_pca_ind(
  pca,
  label = "none",
  habillage = as.factor(palm$Enclosure),         # légende = "site (n=…)"
  addEllipses = TRUE,
  title = paste0("ACP - Colorée par Enclosure  |  Effectif total = ", n_total)
)

# Colorer par Distance
fviz_pca_ind(
  pca,
  label = "none",
  habillage = palm$Site_lab,         # légende = "site (n=…)"
  addEllipses = TRUE,
  title = paste0("ACP - Colorée par Site  |  Effectif total = ", n_total)
)


# Variables (contributions)
fviz_pca_var(pca, col.var = "contrib",
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE)

# ===================================================================
# 4. Corrplot : matrice de corrélations des variables numériques
# ===================================================================

# === Renommer les variables pour l'affichage du corrplot ===
num_df <- as.data.frame(palm_numeric)

labels_map <- c(
  "Weight..g."                      = "Weight (g)",
  "Width..mm."                      = "Width (mm)",
  "Thickness..mm."                  = "Thickness (mm)",
  "Density..kg.m3."                 = "Density (kg/m³)",
  "Ultimate.Tensile.Strength..MPa." = "UTS (MPa)",
  "Maximal.deformation...."         = "Max deformation (–)",
  "Young.modulus..MPa."             = "Young modulus (MPa)",
  "Specific.modulus..MPa.m3.Kg."    = "Specific modulus (MPa·m³/kg)"
)

colnames(num_df) <- ifelse(
  colnames(num_df) %in% names(labels_map),
  labels_map[colnames(num_df)],
  colnames(num_df)
)
op <- par(cex = 1.3)
chart.Correlation(
  num_df,                 # <- avec noms lisibles
  histogram = TRUE,
  method = "pearson",
  pch = 19,
  cex.labels = 1.2
)
par(op)

# Modèle MANOVA : toutes les variables biomécaniques ~ Espèce
fit_sp <- manova(
  as.matrix(palm_numeric) ~ Species,
  data = palm
)

# Résumé global (test de Wilks, Pillai, etc.)
summary(fit_sp, test = "Wilks")

cva_sp <- candisc(fit_sp)   # Canonical Discriminant Analysis

cva_sp
# Tu verras :
# - les valeurs propres (eigenvalues)
# - la proportion de variance discriminante expliquée par Can1, Can2, Can3, ...

cva_sp$percent   # % de variance expliquée par chaque axe canonique

cva_scores <- as.data.frame(cva_sp$scores)
# cva_scores contient : Can1, Can2, Can3, ..., Species, etc.

# On rattache les labels jolis d’espèces que tu as déjà construits
cva_scores$Species_lab <- palm$Species_lab

ggplot(cva_scores, aes(x = Can1, y = Can3, color = Species_lab)) +
  geom_point(size = 2) +
  stat_ellipse(type = "t", linetype = 1) +
  scale_color_manual(values = palette_for_species) +
  coord_equal() +
  theme_minimal() +
  labs(
    title = "CVA - Espèces (axes Can1 & Can3)",
    x = paste0("Can1 (", round(cva_sp$percent[1], 1), "%)"),
    y = paste0("Can3 (", round(cva_sp$percent[3], 1), "%)")
  )

fit_site <- manova(as.matrix(palm_numeric) ~ Site, data = palm)
cva_site <- candisc(fit_site)

site_scores <- as.data.frame(cva_site$scores)
site_scores$Site_lab <- palm$Site_lab

ggplot(site_scores, aes(Can1, Can2, color = Site_lab)) +
  geom_point(size = 2) +
  stat_ellipse(type = "t") +
  coord_equal() +
  theme_minimal() +
  labs(
    title = "CVA - Sites (Can1 & Can2)",
    x = paste0("Can1 (", round(cva_site$percent[1], 1), "%)"),
    y = paste0("Can2 (", round(cva_site$percent[2], 1), "%)")
  )

fit_inter <- manova(as.matrix(palm_numeric) ~ Species * Site, data = palm)
cva_inter <- candisc(fit_inter)  # discriminant global

cva_inter
