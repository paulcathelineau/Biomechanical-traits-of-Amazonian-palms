# ============================================================================
# Supplement_figures.R
# ----------------------------------------------------------------------------
# Author  : Paul Cathelineau
# ROLE    : Supplementary figure — compare Moran's I across spatial weighting
#           matrix (SWM) types, with a Kruskal-Wallis test, pairwise Wilcoxon
#           post-hoc (BH) and a compact-letter display.
# INPUT   : Out/spatial_lmer/table_moran_significatif.csv  (from main_spatial.R)
# OUTPUTS : Out/spatial_lmer/supplement_figures/          (PNG figures + CSV)
#           Out/spatial_lmer/posthoc_wilcoxon_MoranI.csv
# REQUIRES: tidyverse, here, ggpubr, rstatix, multcompView.
# WORKFLOW
#   1  Import + cleaning
#   2  Statistical tests (Kruskal-Wallis + pairwise Wilcoxon + CLD)
#   3  Main figure
#   4  Faceted figure (per mechanical trait)
#   5  Export
# ============================================================================

library(tidyverse)
library(here)
library(ggpubr)
library(rstatix)
library(multcompView)

# ============================================================================
# 1. IMPORT + CLEANING
# ============================================================================

df_raw <- read.csv(here("Out", "spatial_lmer", "table_moran_significatif.csv"))

# Renaming dictionary
matrix_rename <- c(
  "topo"      = "Thresholded IDW",
  "inv_dist1" = "IDW",
  "inv_dist2" = "IDW²",
  "min_conn1" = "Min-conn IDW",
  "min_conn2" = "Min-conn IDW²"
)

# Logical order for the x-axis (from most global to most local)
swm_order <- c(
  "IDW", "IDW²",
  "Min-conn IDW", "Min-conn IDW²",
  "Thresholded IDW"
)

# Colour groups by matrix family
swm_family <- c(
  "IDW"             = "Global distance",
  "IDW²"            = "Global distance",
  "Min-conn IDW"    = "Min. connected",
  "Min-conn IDW²"   = "Min. connected",
  "Thresholded IDW" = "Topographic threshold"
)

family_pal <- c(
  "Global distance"       = "#D1495B",  # soft modern red
  "Min. connected"        = "#F4A261",  # warm desaturated orange
  "Topographic threshold" = "#2A9D8F"   # modern scientific teal
)

df <- df_raw |>
  mutate(
    Matrix = recode(Matrix, !!!matrix_rename),
    Matrix = factor(Matrix, levels = swm_order),
    Family = swm_family[as.character(Matrix)],
    Family = factor(Family, levels = names(family_pal))
  ) |>
  filter(!is.na(Matrix))   # drop any matrix not in swm_order

cat("Matrices present:", paste(levels(df$Matrix), collapse = ", "), "\n")
cat("n rows:", nrow(df), "\n")

# ============================================================================
# 2. STATISTICAL TESTS
# ============================================================================

# --- Global Kruskal-Wallis ---
kw <- kruskal.test(Moran_I ~ Matrix, data = df)
cat(sprintf("\nKruskal-Wallis: χ²(%.0f) = %.2f, p = %.4f\n",
            kw$parameter, kw$statistic, kw$p.value))

# --- Pairwise Wilcoxon post-hoc + BH ---
posthoc_mat <- pairwise.wilcox.test(
  df$Moran_I,
  df$Matrix,
  p.adjust.method = "BH"
)

# CSV export of the significant pairs
posthoc_df <- as.data.frame(as.table(posthoc_mat$p.value)) |>
  setNames(c("group1", "group2", "p.adj")) |>
  filter(!is.na(p.adj)) |>
  arrange(p.adj)

write_csv(
  posthoc_df,
  here("Out", "spatial_lmer", "posthoc_wilcoxon_MoranI.csv")
)
cat("Post-hoc exported:", sum(posthoc_df$p.adj < 0.05, na.rm = TRUE),
    "significant pairs (p.BH < 0.05)\n")

# --- Compact letter display (CLD) ---
# multcompLetters needs a full square matrix
p_mat_full <- posthoc_mat$p.value
# Complete the triangular matrix -> square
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

# Y position of the letters: global max + margin
y_letter <- max(df$Moran_I, na.rm = TRUE) + 0.04

# Per-group statistics for annotation (median, n)
stats_df <- df |>
  group_by(Matrix, Family) |>
  summarise(
    med = median(Moran_I, na.rm = TRUE),
    n   = n(),
    .groups = "drop"
  ) |>
  left_join(letters_df, by = "Matrix")

# ============================================================================
# 3. MAIN FIGURE
# ============================================================================

fig_main <- ggplot(df, aes(x = Matrix, y = Moran_I, fill = Family)) +

  # Boxplot coloured by family
  geom_boxplot(
    width = 0.55, outlier.shape = NA, alpha = 0.75,
    colour = "grey30", linewidth = 0.4
  ) +

  # Individual points
  geom_jitter(
    aes(colour = Family),
    width = 0.18, alpha = 0.45, size = 2.2, show.legend = FALSE
  ) +

  # H0 line (I = 0)
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey40", linewidth = 0.6) +

  # CLD letters above the boxplots
  geom_text(
    data    = stats_df,
    mapping = aes(x = Matrix, y = y_letter, label = cld),
    size    = 4.5, fontface = "bold", colour = "grey20",
    inherit.aes = FALSE
  ) +

  # Sample size below each boxplot
  geom_text(
    data    = stats_df,
    mapping = aes(x = Matrix, y = -0.06, label = paste0("n=", n)),
    size    = 3.2, colour = "grey50",
    inherit.aes = FALSE
  ) +

  # Scales
  scale_fill_manual(values = family_pal, name = "SWM family") +
  scale_colour_manual(values = family_pal, guide = "none") +

  # Kruskal-Wallis annotation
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
    )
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
# 4. FACETED FIGURE — one panel per response variable
# ============================================================================

response_labels <- c(
  "ultimate_tensile_strength" = "UTS",
  "maximum_strain"            = "MD",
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
cat("[OK] Main figure exported\n")

if (exists("fig_facet")) {
  ggsave(
    file.path(export_dir_supp, "SuppFig_MoranI_by_SWM_facet.png"),
    plot = fig_facet,
    width = 12, height = 9, dpi = 600, bg = "white"
  )
  cat("[OK] Faceted figure exported\n")
}

write_csv(
  stats_df,
  file.path(export_dir_supp, "SuppTable_MoranI_medians_CLD.csv")
)
cat("[OK] Median + CLD table exported\n")
