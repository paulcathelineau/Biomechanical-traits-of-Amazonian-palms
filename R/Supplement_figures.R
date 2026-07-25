# =============================================================================
# Supplement_figures.R
# Auteur  : Paul Cathelineau
# Objet   : Figure supplémentaire — comparaison des I de Moran par type de
#           matrice de pondération spatiale (SWM)
#           + test de Kruskal-Wallis + post-hoc Wilcoxon BH + lettres
# =============================================================================

library(tidyverse)
library(here)
library(ggpubr)
library(rstatix)
library(multcompView)

# ============================================================================
# 1. IMPORT + NETTOYAGE
# ============================================================================

df_raw <- read.csv(here("Out", "spatial_lmer", "table_moran_significatif.csv"))

# Dictionnaire de renommage — mst_prim1 supprimé
matrix_rename <- c(
  "bio"       = "Thresholded IDW",
  "inv_dist1" = "IDW",
  "inv_dist2" = "IDW²",
  "min_conn1" = "Min-conn IDW",
  "min_conn2" = "Min-conn IDW²"
  # "mst1"      = "MST-IDW",
  # "mst2"      = "MST-IDW²",
  # "k2"        = "KNN-2",
  # "k3"        = "KNN-3",
  # "k4"        = "KNN-4",
  # "k5"        = "KNN-5"
)

# Ordre logique pour l'axe X (du plus global au plus local)
swm_order <- c(
  "IDW", "IDW²",
  "Min-conn IDW", "Min-conn IDW²",
  # "MST-IDW", "MST-IDW²",
  # "KNN-2", "KNN-3", "KNN-4", "KNN-5",
  "Thresholded IDW"
)

# Groupes de couleur par famille de matrices
swm_family <- c(
  "IDW"             = "Global distance",
  "IDW²"            = "Global distance",
  "Min-conn IDW"    = "Min. connected",
  "Min-conn IDW²"   = "Min. connected",
  # "MST-IDW"         = "MST",
  # "MST-IDW²"        = "MST",
  # "KNN-2"           = "kNN",
  # "KNN-3"           = "kNN",
  # "KNN-4"           = "kNN",
  # "KNN-5"           = "kNN",
  "Thresholded IDW" = "Biological threshold"
)

family_pal <- c(
  "Global distance"      = "#D1495B",  # rouge doux moderne
  "Min. connected"       = "#F4A261",  # orange chaud désaturé
  "Biological threshold" = "#2A9D8F"   # teal scientifique moderne
)

df <- df_raw |>
  mutate(
    Matrix = recode(Matrix, !!!matrix_rename),
    Matrix = factor(Matrix, levels = swm_order),
    Family = swm_family[as.character(Matrix)],
    Family = factor(Family, levels = names(family_pal))
  ) |>
  filter(!is.na(Matrix))   # exclut mst_prim1 s'il restait dans le CSV

cat("Matrices présentes :", paste(levels(df$Matrix), collapse = ", "), "\n")
cat("n lignes :", nrow(df), "\n")

# ============================================================================
# 2. TESTS STATISTIQUES
# ============================================================================

# --- Kruskal-Wallis global ---
kw <- kruskal.test(Moran_I ~ Matrix, data = df)
cat(sprintf("\nKruskal-Wallis : χ²(%.0f) = %.2f, p = %.4f\n",
            kw$parameter, kw$statistic, kw$p.value))

# --- Post-hoc Wilcoxon pairwise + BH ---
posthoc_mat <- pairwise.wilcox.test(
  df$Moran_I,
  df$Matrix,
  p.adjust.method = "BH"
)

# Export CSV des paires significatives
posthoc_df <- as.data.frame(as.table(posthoc_mat$p.value)) |>
  setNames(c("group1", "group2", "p.adj")) |>
  filter(!is.na(p.adj)) |>
  arrange(p.adj)

write_csv(
  posthoc_df,
  here("Out", "spatial_lmer", "posthoc_wilcoxon_MoranI.csv")
)
cat("Post-hoc exporté :", sum(posthoc_df$p.adj < 0.05, na.rm = TRUE),
    "paires significatives (p.BH < 0.05)\n")

# --- Lettres compact letter display (CLD) ---
# multcompLetters attend une matrice carrée complète
p_mat_full <- posthoc_mat$p.value
# Compléter la matrice triangulaire → carrée
p_mat_sq <- matrix(NA, nrow = nlevels(df$Matrix), ncol = nlevels(df$Matrix),
                   dimnames = list(levels(df$Matrix), levels(df$Matrix)))
for (r in rownames(p_mat_full)) {
  for (cc in colnames(p_mat_full)) {
    p_mat_sq[r, cc] <- p_mat_full[r, cc]
    p_mat_sq[cc, r] <- p_mat_full[r, cc]
  }
}
diag(p_mat_sq) <- 1

cld_res   <- multcompLetters(p_mat_sq, threshold = 0.05)
letters_df <- data.frame(
  Matrix  = names(cld_res$Letters),
  cld     = cld_res$Letters,
  stringsAsFactors = FALSE
) |>
  mutate(Matrix = factor(Matrix, levels = swm_order))

# Position Y des lettres : max global + marge
y_letter <- max(df$Moran_I, na.rm = TRUE) + 0.04

# Statistiques par groupe pour annotation (médiane, n)
stats_df <- df |>
  group_by(Matrix, Family) |>
  summarise(
    med = median(Moran_I, na.rm = TRUE),
    n   = n(),
    .groups = "drop"
  ) |>
  left_join(letters_df, by = "Matrix")

# ============================================================================
# 3. FIGURE PRINCIPALE
# ============================================================================

# stat_test pour stat_pvalue_manual (comparaisons significatives seulement)
stat_test <- df |>
  pairwise_wilcox_test(Moran_I ~ Matrix, p.adjust.method = "BH") |>
  filter(p.adj < 0.05) |>
  add_xy_position(x = "Matrix", dodge = 0.8)

fig_main <- ggplot(df, aes(x = Matrix, y = Moran_I, fill = Family)) +
  
  # Boxplot coloré par famille
  geom_boxplot(
    width = 0.55, outlier.shape = NA, alpha = 0.75,
    colour = "grey30", linewidth = 0.4
  ) +
  
  # Points individuels
  geom_jitter(
    aes(colour = Family),
    width = 0.18, alpha = 0.45, size = 2.2, show.legend = FALSE
  ) +
  
  # Ligne H0 (I = 0)
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey40", linewidth = 0.6) +
  
  # Accolades significatives (optionnel — peut être dense)
  # stat_pvalue_manual(
  #   stat_test, label = "p.adj.signif",
  #   tip.length = 0.008, hide.ns = TRUE, size = 3
  # ) +
  
  # Lettres CLD au-dessus des boxplots
  geom_text(
    data    = stats_df,
    mapping = aes(x = Matrix, y = y_letter, label = cld),
    size    = 4.5, fontface = "bold", colour = "grey20",
    inherit.aes = FALSE
  ) +
  
  # Taille d'échantillon sous chaque boxplot
  geom_text(
    data    = stats_df,
    mapping = aes(x = Matrix, y = -0.06, label = paste0("n=", n)),
    size    = 3.2, colour = "grey50",
    inherit.aes = FALSE
  ) +
  
  # Scales
  scale_fill_manual(values = family_pal, name = "SWM family") +
  scale_colour_manual(values = family_pal, guide = "none") +
  
  # Annotation Kruskal-Wallis
  annotate(
    "text",
    x     = Inf, y = Inf,
    hjust = 1.05, vjust = 1.5,
    label = sprintf("Kruskal-Wallis: χ²=%.1f, p=%.4f", kw$statistic, kw$p.value),
    size  = 3.8, colour = "grey30", fontface = "italic"
  ) +
  
  labs(
    x        = "Spatial Weighting Matrix (SWM)",
    y        = "Moran's I",
    title    = "Distribution of significant Moran's I by SWM type",
    subtitle = paste0(
      "Significant results only (p.MC < 0.05) | ",
      "Post-hoc Wilcoxon pairwise (BH) | ",
      "Letters: groups not sharing a letter differ significantly"
    ),
    caption  = "Only the Kruskal matrix (MST-IDW / MST-IDW²) is retained — Prim removed (identical results)."
  ) +
  
  coord_cartesian(ylim = c(-0.1, y_letter + 0.06)) +
  
  theme_bw(base_size = 13) +
  theme(
    axis.text.x      = element_text(angle = 25, hjust = 1, size = 11),
    axis.text.y      = element_text(size = 11),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    legend.position    = "right",
    legend.title       = element_text(face = "bold", size = 11),
    plot.title         = element_text(face = "bold", size = 13),
    plot.subtitle      = element_text(size = 9, colour = "grey40"),
    plot.caption       = element_text(size = 8, colour = "grey50", hjust = 0)
  )

print(fig_main)

# ============================================================================
# 4. FIGURE COMPLÉMENTAIRE — facettes par variable réponse
# ============================================================================

response_labels <- c(
  "ultimate_tensile_strength" = "UTS",
  "maximal_deformation"       = "MD",
  "young_modulus"             = "Ey",
  "density"                   = "Density"
)

if ("response" %in% names(df)) {
  
  df_facet <- df |>
    mutate(
      response_label = dplyr::recode(response, !!!response_labels),
      response_label = factor(response_label, levels = c("UTS", "MD", "Ey", "Density"))
    )
  
  fig_facet <- ggplot(df_facet, aes(x = Matrix, y = Moran_I, fill = Family)) +
    geom_boxplot(
      width = 0.6, outlier.shape = NA, alpha = 0.7,
      colour = "grey30", linewidth = 0.35
    ) +
    geom_jitter(
      aes(colour = Family),
      width = 0.15, alpha = 0.4, size = 1.8, show.legend = FALSE
    ) +
    geom_hline(yintercept = 0, linetype = "dashed",
               colour = "grey50", linewidth = 0.5) +
    scale_fill_manual(values = family_pal, name = "SWM family") +
    scale_colour_manual(values = family_pal, guide = "none") +
    facet_wrap(~ response_label, ncol = 2, scales = "free_y") +
    labs(
      x        = "Spatial Weighting Matrix",
      y        = "Moran's I",
      title    = "Moran's I by SWM type and mechanical trait",
      subtitle = "Significant results only (p.MC < 0.05)"
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x      = element_text(angle = 30, hjust = 1, size = 9),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      strip.background   = element_rect(fill = "grey92"),
      strip.text         = element_text(face = "bold", size = 11),
      legend.position    = "right"
    )
  
  print(fig_facet)
}

# ============================================================================
# 5. EXPORT
# ============================================================================

export_dir_supp <- here("Out", "spatial_lmer", "supplement_figures")
dir.create(export_dir_supp, recursive = TRUE, showWarnings = FALSE)

ggsave(
  file.path(export_dir_supp, "SuppFig_MoranI_by_SWM.png"),
  plot = fig_main,
  width = 12, height = 7, dpi = 600, bg = "white"
)
cat("✅ Figure principale exportée\n")

if (exists("fig_facet")) {
  ggsave(
    file.path(export_dir_supp, "SuppFig_MoranI_by_SWM_facet.png"),
    plot = fig_facet,
    width = 12, height = 9, dpi = 600, bg = "white"
  )
  cat("✅ Figure facettée exportée\n")
}

write_csv(
  stats_df,
  file.path(export_dir_supp, "SuppTable_MoranI_medians_CLD.csv")
)
cat("✅ Tableau médiane + CLD exporté\n")