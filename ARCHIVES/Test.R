# =========================
# Packages
# =========================
library(readxl)
library(dplyr)
library(stringr)
library(janitor)
library(FactoMineR)
library(factoextra)
library(PerformanceAnalytics)

setwd("E:/R/04082025_MAIN_QII/Data")
fpath <- "2025-10-06 Biomechanics data.xlsx"

# =========================
# Lire + nettoyer
# =========================
bio <- read_excel(fpath, sheet = "Biomechanics data") %>% clean_names()
inv <- read_excel(fpath, sheet = "Palm inventory data") %>% clean_names()

# -------------------------
# Helper: normalisation d'ID "SITE_NUM" -> ex: NOUR_0541
# -------------------------
normalize_id <- function(x, remove_replicate = FALSE) {
  x <- as.character(x)
  x <- toupper(x)
  x <- str_trim(x)
  x <- str_replace_all(x, "\\s+", "")      # enlève espaces
  x <- str_replace_all(x, "[-./]", "_")    # uniformise séparateurs
  x <- str_replace_all(x, "_+", "_")
  if (remove_replicate) {
    # supprime suffixe _<digits> en fin (réplicat)
    x <- str_remove(x, "_\\d+$")
  }
  # extrait PREFIXE+NUM, remet avec padding 4 chiffres
  m <- str_match(x, "^([A-Z]+)_0*(\\d+)$")
  need_fix <- is.na(m[,1])
  if (any(need_fix)) {
    x2 <- x[need_fix]
    x2 <- str_replace(x2, "^([A-Z]+)_([0-9]+).*", "\\1_\\2")
    m2 <- str_match(x2, "^([A-Z]+)_0*(\\d+)$")
    m[need_fix, ] <- m2
  }
  ok <- !is.na(m[,1])
  out <- x
  out[ok] <- sprintf("%s_%04d", m[ok,2], as.integer(m[ok,3]))
  out
}

# -------------------------
# Colonne ID côté biomécanique
# -------------------------
id_candidates <- c("sample_id", "sampleid", "id_sample", "id")
bio_id_col <- intersect(id_candidates, names(bio))
if (length(bio_id_col) == 0) {
  stop("Impossible de trouver la colonne ID échantillon dans 'Biomechanics data'. Vérifie names(bio).")
}
bio_id_col <- bio_id_col[1]

# -------------------------
# Clés normalisées
# -------------------------
bio <- bio %>%
  mutate(
    sample_id_raw   = as.character(.data[[bio_id_col]]),
    sample_id_base  = normalize_id(sample_id_raw, remove_replicate = TRUE) # retire _1, _2...
  )

if (!"non_redundant_palm_id" %in% names(inv)) {
  stop("La colonne 'Non-redundant palm ID' (=> non_redundant_palm_id) est absente dans l'inventaire après clean_names().")
}

inv <- inv %>%
  mutate(
    inv_id_raw      = as.character(non_redundant_palm_id),
    sample_id_base  = normalize_id(inv_id_raw, remove_replicate = FALSE)
  )

# -------------------------
# Sélection des facteurs (noms snake_case après clean_names)
# -------------------------
fac_needed <- c("site","species","distance_to_ring_ditch_center","ring_ditch_enclosure")
missing_core <- setdiff(c("site","species"), names(inv))
if (length(missing_core)) {
  stop(paste("Colonnes manquantes dans l'inventaire:", paste(missing_core, collapse=", ")))
}

inv_keys <- inv %>%
  select(sample_id_base, any_of(fac_needed)) %>%
  distinct(sample_id_base, .keep_all = TRUE)

# -------------------------
# Jointure
# -------------------------
bio_joined <- bio %>% left_join(inv_keys, by = "sample_id_base")

# -------------------------
# Diagnostics
# -------------------------
n_tot <- nrow(bio_joined)
n_matched <- sum(!is.na(bio_joined$site) & !is.na(bio_joined$species))
message("Total biomechanics rows: ", n_tot)
message("Matched (site & species non-NA): ", n_matched)
if (n_tot > n_matched) {
  cat("\nExemples non appariés (jusqu'à 12) :\n")
  print(
    bio_joined %>%
      filter(is.na(site) | is.na(species)) %>%
      transmute(!!bio_id_col, sample_id_raw, sample_id_base) %>%
      distinct() %>% head(12)
  )
  cat("\nTop 12 IDs inventaire (après normalisation) :\n")
  print(head(inv_keys$sample_id_base, 12))
}

# =========================
# Facteurs + numériques
# =========================
palm_factors <- bio_joined %>%
  transmute(
    Site      = factor(site),
    Species   = tolower(as.character(species)),
    Distance  = distance_to_ring_ditch_center,
    Enclosure = ring_ditch_enclosure
  )

meta_cols <- c(
  bio_id_col, "sample_id_raw", "sample_id_base", "non_redundant_palm_id",
  "site","species","distance_to_ring_ditch_center","ring_ditch_enclosure"
)

palm_numeric <- bio_joined %>%
  select(-any_of(meta_cols)) %>%
  select(where(is.numeric))

valid_rows <- complete.cases(palm_numeric)
palm_numeric <- palm_numeric[valid_rows, , drop = FALSE]
palm_factors <- palm_factors[valid_rows, , drop = FALSE]
palm <- cbind(palm_factors, palm_numeric)

# =========================
# Palettes / niveaux
# =========================
species_pal <- c(
  "bataua"     = "#FFD84D", 
  "bacaba"     = "#3CB371", 
  "oleracea"   = "#66B2FF",
  "paramaca"   = "orange",
  "sciophilum" = "purple"
)

palm$Species <- factor(palm$Species, levels = names(species_pal))

n_total <- nrow(palm)
sp_levels <- levels(palm$Species)
sp_tab    <- table(palm$Species)
sp_counts <- setNames(integer(length(sp_levels)), sp_levels)
sp_counts[names(sp_tab)] <- as.integer(sp_tab)
sp_label_levels <- paste0(sp_levels, " (n=", sp_counts[sp_levels], ")")
sp_label_map    <- setNames(sp_label_levels, sp_levels)
palm$Species_lab <- factor(sp_label_map[as.character(palm$Species)],
                           levels = sp_label_levels)

sp_colors_raw <- unname(species_pal[sp_levels])
sp_colors_lab <- setNames(sp_colors_raw, sp_label_levels)
palette_for_species <- unname(sp_colors_lab[levels(palm$Species_lab)])

palm$Site <- factor(palm$Site, levels = c("NOUR","MC87","GALB"))
site_levels <- levels(palm$Site)
site_tab    <- table(palm$Site)
site_counts <- setNames(rep(0L, length(site_levels)), site_levels)
site_counts[names(site_tab)] <- as.integer(site_tab)
site_label_levels <- paste0(site_levels, " (n=", site_counts[site_levels], ")")
site_label_map    <- setNames(site_label_levels, site_levels)
palm$Site_lab <- factor(site_label_map[as.character(palm$Site)],
                        levels = site_label_levels)

# =========================
# ACP
# =========================
rownames(palm_numeric) <- paste0("ID_", seq_len(nrow(palm_numeric)))
pca <- PCA(palm_numeric, scale.unit = TRUE, graph = FALSE)

fviz_eig(pca, addlabels = TRUE, ylim = c(0, 60),
         main = "Variance expliquée par composante")

# Espèce
fviz_pca_ind(
  pca, label = "none",
  habillage = palm$Species_lab,
  addEllipses = TRUE,
  palette = palette_for_species,
  pointshape = 16, pointsize = 2,
  title = paste0("ACP - Colorée par Espèce  |  Effectif total = ", n_total)
)

# Distance (numérique -> facteur)
fviz_pca_ind(
  pca, label = "none",
  habillage = as.factor(palm$Distance),
  addEllipses = TRUE,
  title = paste0("ACP - Colorée par Distance du centre de la Montagne couronnée  |  Effectif total = ", n_total)
)

# Enclosure
fviz_pca_ind(
  pca, label = "none",
  habillage = as.factor(palm$Enclosure),
  addEllipses = TRUE,
  title = paste0("ACP - Colorée par Enclosure  |  Effectif total = ", n_total)
)

# Site
fviz_pca_ind(
  pca, label = "none",
  habillage = palm$Site_lab,
  addEllipses = TRUE,
  title = paste0("ACP - Colorée par Site  |  Effectif total = ", n_total)
)

fviz_pca_var(
  pca, col.var = "contrib",
  gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
  repel = TRUE
)

# =========================
# Corrélations (labels lisibles)
# =========================
num_df <- as.data.frame(palm_numeric)

# ⚠️ Clés en snake_case (après clean_names)
labels_map <- c(
  "weight_g"                      = "Weight (g)",
  "width_mm"                      = "Width (mm)",
  "thickness_mm"                  = "Thickness (mm)",
  "density_kg_m3"                 = "Density (kg/m³)",
  "ultimate_tensile_strength_mpa" = "UTS (MPa)",
  "maximal_deformation"           = "Max deformation (–)",
  "young_modulus_mpa"             = "Young modulus (MPa)",
  "specific_modulus_mpa_m3_kg"    = "Specific modulus (MPa·m³/kg)"
)

colnames(num_df) <- ifelse(
  colnames(num_df) %in% names(labels_map),
  labels_map[colnames(num_df)],
  colnames(num_df)
)

op <- par(cex = 1.2)
chart.Correlation(
  num_df,
  histogram = TRUE,
  method = "pearson",
  pch = 19,
  cex.labels = 1.1
)
par(op)
