# ===================================================================
# Préparation du jeu de données : correspondance morpho ↔ biomech
# ===================================================================

library(tidyverse)
library(readxl)
library(janitor)
library(stringr)
library(fitdistrplus)
library(dplyr)

library(lme4)
library(gamm4)

# DIagnostics
library(DHARMa)
library(car) #InfluencePlot

## Extraction/graphics
library(broom.mixed)
library(emmeans)
library(dotwhisker)
library(gridExtra)
library(influence.ME)

setwd("E:/R/04082025_MAIN_QII/Data/")
xls_file <- "2025-10-06 Biomechanics data.xlsx"

# Lecture des deux onglets
morpho  <- read_excel(xls_file, sheet = 1) |> clean_names()
biomech <- read_excel(xls_file, sheet = 2) |> clean_names()

# ===================================================================
# Harmonisation des identifiants
# ===================================================================

# ---- Morpho : NOUR-0001 → NOUR_0001
morpho2 <- morpho |>
  mutate(
    base_id = gsub("-", "_", non_redundant_palm_id, fixed = TRUE)
  )

# ---- Biomech : NOUR_0001_1 → base_id = NOUR_0001 et replica = 1
biomech2 <- biomech |>
  mutate(
    base_id  = sub("_(\\d+)$", "", sample_id),          # retire le suffixe du numéro
    replica = as.integer(sub(".*_(\\d+)$", "\\1", sample_id))  # extrait le chiffre
  )

# ===================================================================
# Fusion sur base_id
# ===================================================================
df <- biomech2 |>
  left_join(morpho2, by = "base_id", suffix = c("_bio", "_morpho"))

# ===================================================================
# Création des identifiants et facteurs utiles
# ===================================================================

df <- df %>%
  mutate(
    base_id = factor(base_id),
    species = factor(species),
    site = factor(site)
  ) %>%
  dplyr::select(sample_id, base_id, replica, everything())

# ===================================================================
# Variations interspécifiques
# ===================================================================

nlevels(df$base_id)
table(df$base_id)

hist(df$young_modulus)
hist(log(df$young_modulus))

m1_raw <- lmer(young_modulus ~ species + (1|base_id), data = df)
m1_log <- lmer(log(young_modulus) ~ species + (1|base_id), data = df)

## =============================
## DIAGNOSTICS VISUELS
## =============================

# Linéarité + homoscédasticité
plot(fitted(m1_raw), residuals(m1_raw), main = "m1_raw : Résidus vs Fitted")
lines(lowess(fitted(m1_raw), residuals(m1_raw)), col = "red", lwd = 2)

plot(fitted(m1_log), residuals(m1_log), main = "m1_log : Résidus vs Fitted")
lines(lowess(fitted(m1_log), residuals(m1_log)), col = "red", lwd = 2)

# √|résidus| vs fitted
plot(fitted(m1_raw), sqrt(abs(residuals(m1_raw))),
     main = "√|résidus| vs Fitted (m1_raw)")
lines(lowess(fitted(m1_raw), sqrt(abs(residuals(m1_raw)))), col = "red", lwd = 2)

plot(fitted(m1_log), sqrt(abs(residuals(m1_log))),
     main = "√|résidus| vs Fitted (m1_log)")
lines(lowess(fitted(m1_log), sqrt(abs(residuals(m1_log)))), col = "red", lwd = 2)

## =============================
## INFLUENCE PAR GROUPE (base_id)
## =============================

infl_raw <- influence(m1_raw, group = "base_id")
infl_log <- influence(m1_log, group = "base_id")

# Extraire Cook's distance
cd_raw <- cooks.distance(infl_raw)
cd_log <- cooks.distance(infl_log)

# --- Seuil (règle heuristique). Pas de seuil “théorique” en LMM : on prend 4/n ou 2*mean
cutoff <- 4/length(cd_raw)

# --- Visualisation triée (plus lisible que barplot brut)
op <- par(mar = c(8,4,2,1))
barplot(sort(cd_raw, decreasing = TRUE),
        las = 2, ylab = "Cook's D", main = "Cook's distance par base_id (m1_raw)")
abline(h = cutoff, col = "red", lty = 2)
par(op)

# --- Identification des groupes influents
infl_base_raw <- names(cd_raw)[cd_raw > cutoff]
outliers_raw <- df %>% filter(base_id %in% infl_base_raw) %>% arrange(base_id)

outliers_raw

## =============================
## DHARMa RESIDUALS
## =============================

res_raw <- simulateResiduals(m1_raw)
res_log <- simulateResiduals(m1_log)
plot(res_raw, main = "DHARMa Résidus simulés (m1_raw)")
plot(res_log, main = "DHARMa Résidus simulés (m1_log)")
testUniformity(res_log)
testDispersion(res_log)


