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

# ===================================================================
# 2. Charger les données et préparer les facteurs
# ===================================================================
setwd("E:/R/04082025_MAIN_QII/Data")
palm_raw <- read.csv("2025-09-26_MAIN_QII_biomechanics.csv", sep=";"
)

# Facteurs : Site (colonne 2) et Species (colonne 4)
palm_factors <- palm_raw[, c(2, 4)]
colnames(palm_factors) <- c("Site", "Species")

# Variables quantitatives : supprimer les 11 premières colonnes
palm_numeric <- dplyr::select(palm_raw, -(1:15), -(24:26))

# Supprimer lignes avec NA
valid_rows <- complete.cases(palm_numeric)
palm_numeric <- palm_numeric[valid_rows, ]
palm_factors <- palm_factors[valid_rows, ]

# Combiner
palm <- cbind(palm_factors, palm_numeric)

# Vérifier structure
str(palm)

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


# Colorer par Site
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