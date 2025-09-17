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

# ===================================================================
# 2. Charger les données et préparer les facteurs
# ===================================================================
setwd("D:/R/04082025_MAIN_QII/Data")
palm_raw <- read.csv("01-08-2025_full_dataset_without_filter.csv")

# Facteurs : Site (colonne 2) et Species (colonne 4)
palm_factors <- palm_raw[, c(2, 4)]
colnames(palm_factors) <- c("Site", "Species")

# Variables quantitatives : supprimer les 10 premières colonnes
palm_numeric <- dplyr::select(palm_raw, -(1:12))

# Supprimer lignes avec NA
valid_rows <- complete.cases(palm_numeric)
palm_numeric <- palm_numeric[valid_rows, ]
palm_factors <- palm_factors[valid_rows, ]

# Combiner
palm <- cbind(palm_factors, palm_numeric)

# Vérifier structure
str(palm)

# ===================================================================
# 3. ACP avec habillage par Espèce et Site
# ===================================================================
# On donne les données non standardisées à PCA, avec scale.unit=TRUE
rownames(palm_numeric) <- paste0("ID_", 1:nrow(palm_numeric))
pca <- PCA(palm_numeric, scale.unit = TRUE, graph = FALSE)

# Graphiques ACP
fviz_eig(pca, addlabels = TRUE, ylim = c(0, 60), main = "Variance expliquée par composante")

# Colorer par Espèce
fviz_pca_ind(pca,
             label = "none", 
             habillage = as.factor(palm$Species),  # vecteur externe
             addEllipses = TRUE,
             palette = "jco",
             title = "ACP - Colorée par Espèce")

# Colorer par Site
fviz_pca_ind(pca,
             label = "none", 
             habillage = as.factor(palm$Site),
             addEllipses = TRUE,
             palette = "jco",
             title = "ACP - Colorée par Site")


# Variables (contributions)
fviz_pca_var(pca, col.var = "contrib",
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE)

# ===================================================================
# 4. PERMANOVA (test multivarié)
# ===================================================================
palm_scaled <- scale(palm_numeric)
adonis_res <- adonis(palm_scaled ~ Species * Site, data = palm, method = "euclidean", permutations = 999)
cat("\n### Résultats PERMANOVA ###\n")
print(adonis_res)

# ===================================================================
# 5. Heatmap des moyennes par Espèce et Site
# ===================================================================
means_table <- aggregate(palm_numeric, by = list(Species = palm$Species, Site = palm$Site), FUN = mean)
melted_means <- melt(means_table, id.vars = c("Species", "Site"))

ggplot(melted_means, aes(x = variable, y = Species, fill = value)) +
  geom_tile() +
  facet_wrap(~ Site) +
  scale_fill_gradient(low = "lightblue", high = "red") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Heatmap des moyennes par Espèce et Site", x = "Variables", y = "Espèce")

# ===================================================================
# 6. Boxplots pour toutes les variables (Espèce × Site)
# ===================================================================
numeric_vars <- colnames(palm_numeric)

for (var in numeric_vars) {
  p <- ggplot(palm, aes(x = Species, y = .data[[var]], fill = Site)) +
    geom_boxplot(position = position_dodge(width = 0.8)) +
    labs(title = paste("Boxplot de", var), y = var, x = "Espèce") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p)
}

# ===================================================================
# 7. Tests ANOVA + Tukey pour chaque variable
# ===================================================================
anova_results <- data.frame(Variable = character(), p_Species = numeric(), p_Site = numeric(), p_Interaction = numeric())

for (var in numeric_vars) {
  formula <- as.formula(paste(var, "~ Species * Site"))
  aov_res <- aov(formula, data = palm)
  summary_res <- summary(aov_res)[[1]]
  
  p_species <- summary_res["Species", "Pr(>F)"]
  p_site <- summary_res["Site", "Pr(>F)"]
  p_inter <- summary_res["Species:Site", "Pr(>F)"]
  
  anova_results <- rbind(anova_results, data.frame(Variable = var, p_Species = p_species, p_Site = p_site, p_Interaction = p_inter))
  
  # Tukey post-hoc pour Species
  tukey_species <- glht(aov_res, linfct = mcp(Species = "Tukey"))
  cat("\n\n### Résultats Tukey pour", var, "###\n")
  print(summary(tukey_species))
}

# Export des p-values globales
write.csv(anova_results, "anova_results.csv", row.names = FALSE)
write.csv(means_table, "Heatmap_means.csv", row.names = FALSE)

cat("\nExport terminé : anova_results.csv et Heatmap_means.csv\n")
