# Récap pour rédaction — "From ethnobotanical preferences to pre-Columbian legacies: leaflet biomechanics of five Amazonian palms"

Cible : **Nature Ecology & Evolution** (soumission initiale). Ce document rassemble l'état final (post-propagation des exclusions, 7 août 2026) des trois analyses du repo `E:\R\04082025_MAIN_QII`, pour servir de base à la rédaction — utilisable tel quel dans une autre conversation Claude.

---

## 1. Contexte & données

- **5 espèces de palmiers** : *O. bacaba*, *O. bataua*, *E. oleracea*, *A. paramaca*, *A. sciophilum*.
- **3 sites archéologiques** (enceintes en fossé annulaire / ring-ditch) : GALB, MC87, NOUR.
- **5 traits mécaniques** : ρ (densité), Ey (module d'Young), UTS (résistance ultime à la traction), εmax (déformation à rupture), E′ (module spécifique = Ey/ρ).
- Données coupon-level : `sample_id` = éprouvette, `base_id` = individu (palmier), réplicats techniques par individu. Source : `Data/2026-02-10 Biomechanics data.xlsx`.
- **3 analyses complémentaires** dans le repo : interspécifique (comparaison des 5 espèces), intraspécifique (effet site + ontogénie *au sein de* chaque espèce), spatiale (structuration spatiale au sein des sites, hypothèse ring-ditch).

### Nettoyage des données (appliqué de façon identique aux 3 analyses)
1. **Individus non déterminés** ("sp. X", "rodriguesii") exclus.
2. **3 valeurs de déformation = 0** (physiquement impossibles) supprimées.
3. **2 éprouvettes de traction interrompues avant rupture** (`GALB_0126_3`, `GALB_0116_1` — plage de déformation < 0.002, la courbe contrainte-déformation n'atteint jamais la rupture) : leurs traits dérivés de traction (Ey, UTS, εmax, E′) sont mis à `NA` ; leur **densité est conservée** (mesure indépendante masse/volume).
4. **Outliers statistiques (DHARMa) RETENUS**, pas supprimés automatiquement (option retenue) : le filtre homoscédastique préliminaire sur-détecte les espèces naturellement variables (ex. 17/20 outliers εmax = *O. bataua* seule, tombe à 1 sous le modèle final M3). Utilisés seulement comme diagnostic de sensibilité.
5. Les autres valeurs extrêmes suspectées (ex. Ey élevé NOUR_0001_2, NOUR_0030_3, MC87_0149_3) ont été **vérifiées sur les courbes contrainte-déformation brutes** et sont réelles → conservées.

Impact de la propagation de ces exclusions (déjà vérifié) : **très localisé**, seulement *O. bacaba* × GALB (spatial) et *A. paramaca* (intraspécifique, traits de traction) sont numériquement affectés ; aucun changement qualitatif de conclusion sauf UTS/*A. paramaca* qui passe de `**` à `*` (p = 0.0098 → 0.0123).

---

## 2. Analyse interspécifique

**Méthode** : migration de nlme (`varIdent` + reconstruction "union" par espèce, AIC/BIC calculés à la main) vers un **modèle glmmTMB unique ajusté conjointement sur les 5 espèces** (modèle de référence = M3) :

```r
glmmTMB(trait ~ 0 + species + diag(0 + species | base_id),
        dispformula = ~ 0 + species, family = gaussian())
```

M3 estime simultanément, par espèce : la moyenne, la variance inter-individus (effet aléatoire diagonal) et la variance résiduelle (hétéroscédasticité via `dispformula`). Échelle emboîtée M0→M1→M2→M3 (chaque palier ajoute la spécificité d'espèce à *une* composante à la fois : moyenne, puis var. résiduelle, puis var. inter-individus), tests du rapport de vraisemblance par palier, AIC/BIC lus directement sur un seul ajustement (plus de "union"). Test omnibus de l'effet espèce (Table 3) = M3 vs `M3_null` (df=4). Post-hoc = `emmeans(M3, ~species)` + ajustement multivarié-t (`mvt`), remplace l'ancienne approche Games-Howell par espèce.

**R² (Nakagawa, pondéré par effectif, adapté à variance résiduelle spécifique par espèce)** :
```r
vf = var. pondérée des moyennes d'espèce ; va = var. inter-individus pondérée ; ve = var. résiduelle pondérée
R²m = vf/(vf+va+ve) ;  R²c = (vf+va)/(vf+va+ve)
```

**Résultats finaux (données nettoyées, n : ρ 1552, Ey/UTS/E′ 1550, εmax 1547, 535 palmiers) :**

| Trait | χ² (M3 vs M3_null, df=4) | R²m | R²c |
|---|---|---|---|
| ρ | 347.9 | 0.393 | 0.636 |
| εmax | 223.3 | 0.316 | 0.682 |
| Ey | 170.3 | 0.183 | 0.485 |
| UTS | 210.1 | 0.266 | 0.618 |
| E′ | 309.0 | 0.378 | 0.645 |

R²m 18.3–39.3 %, R²c 48.5–68.2 %. Classement : ρ la mieux expliquée, E′ 2ᵉ, Ey la moins bien expliquée.

**Moyennes par espèce (échelle naturelle, exemple ρ, kg/m³)** : bacaba 489.9±102.4, bataua 458.0±105.1, oleracea 392.3±87.6, paramaca 316.5±68.9, sciophilum 301.0±87.4. (Détail Ey/UTS/εmax/E′ dans `scratch/recompute_results.R`.)

**Décomposition par composante (Supp. 1.1)** : variance résiduelle spécifique à l'espèce pour **les 5 traits** (p<0.001) ; variance inter-individus spécifique à l'espèce pour **εmax** (χ²=48.2, p<0.001) et faiblement **ρ** (χ²=9.7, p=0.046, rejeté au BIC) ; non significatif pour Ey/UTS/E′.

Sorties : `Out/interspe_lmer/` (figures, `TABLE_DESCRIPTIVE_STATS`, `POSTHOC_M3_TABLE`, `TABLES_WORD.docx`).

---

## 3. Analyse intraspécifique

**Méthode** : `lme4::lmer` (pas de glmmTMB ici), 4 modèles emboîtés par espèce × trait (null / ontogeny / site / full), sélection par AICc, R² marginal/conditionnel, test partiel LRT du meilleur modèle vs null. Post-hoc CLD/Tukey entre sites quand "site" retenu.

**Table R² & meilleur modèle (post-exclusions, données du 7 août) :**

| Species | Variable | Best model (AICc) | R² marginal | R² conditional | p (LRT) |
|---|---|---|---|---|---|
| O. bacaba | ρ | full | 0.146 | 0.466 | 2.51e-06 *** |
| O. bacaba | εmax | site | 0.056 | 0.528 | 0.00345 ** |
| O. bacaba | E' | full | 0.192 | 0.650 | 2.46e-07 *** |
| O. bacaba | UTS | full | 0.111 | 0.593 | 2.25e-04 *** |
| O. bacaba | Ey | full | 0.317 | 0.584 | 2.24e-13 *** |
| O. bataua | ρ | full | 0.128 | 0.653 | 5.17e-05 *** |
| O. bataua | εmax | ontogeny | 0.162 | 0.598 | 2.18e-07 *** |
| O. bataua | E' | full | 0.040 | 0.656 | 0.0511 ns |
| O. bataua | UTS | site | 0.028 | 0.505 | 0.0331 * |
| O. bataua | Ey | full | 0.058 | 0.387 | 0.00384 ** |
| E. oleracea | ρ | site | 0.024 | 0.284 | 0.0905 ns |
| E. oleracea | εmax | null | 0.000 | 0.489 | 1 ns |
| E. oleracea | E' | site | 0.192 | 0.574 | 9.61e-08 *** |
| E. oleracea | UTS | null | 0.000 | 0.434 | 1 ns |
| E. oleracea | Ey | site | 0.076 | 0.437 | 0.0012 ** |
| A. paramaca | ρ | full | 0.071 | 0.411 | 0.00146 ** |
| A. paramaca | εmax | null | 0.000 | 0.427 | 1 ns |
| A. paramaca | E' | site | 0.103 | 0.446 | 1.89e-05 *** |
| A. paramaca | UTS | full | 0.052 | 0.434 | 0.0123 * |
| A. paramaca | Ey | ontogeny | 0.018 | 0.386 | 0.0508 ns |
| A. sciophilum | ρ | site | 0.013 | 0.297 | 0.112 ns |
| A. sciophilum | εmax | ontogeny | 0.026 | 0.478 | 0.0378 * |
| A. sciophilum | E' | site | 0.018 | 0.439 | 0.0869 ns |
| A. sciophilum | UTS | null | 0.000 | 0.464 | 1 ns |
| A. sciophilum | Ey | null | 0.000 | 0.217 | 1 ns |

Sorties : `Out/intraspe_lmer/model_tests/` (`TABLE_R2_BESTMODELS`, `CLD_ALLVARS`, `CONTRASTS_ALLVARS`, `TABLES_INTRASPECIFIC_SUMMARY.docx`).

---

## 4. Analyse spatiale

**Méthodes (3 approches complémentaires)** :
1. **Sélection SWM/MEM** (Bauman 2018) : pour chaque espèce × site × trait, 7 matrices de pondération spatiale candidates testées, sélection par eigenvector maps (MEM) + test de permutation global avec correction de Šidák.
2. **Getis-Ord Gᵢ / Gᵢ\*** : hot/coldspots locaux, bande de distance binaire fixée a priori au rayon de l'enceinte (r = √(A/π)), 999 permutations.
3. **GLS distance-au-fossé** : effet de la distance (standardisée) au centre de l'enceinte sur chaque trait, contrôlé par l'ontogénie, résidus à corrélation spatiale structurée (Eq. 3) ; validation par test de Moran sur les résidus.

**Table 1 — Sélection SWM/MEM (combinaisons significatives seulement) :**

| Species | Site | Trait | Best SWM | Scale family | R²adj | n MEM |
|---|---|---|---|---|---|---|
| A. paramaca | NOUR | Ey | inv_dist1 | Global distance decay | 0.308 | 3 |
| A. paramaca | NOUR | ρ | expdecay_auto | Exponential decay | 0.169 | 3 |
| A. sciophilum | MC87 | εmax | gabriel | Graph-based (gb-MEM) | 0.350 | 4 |
| O. bataua | NOUR | Ey | relative | Graph-based (gb-MEM) | 0.636 | 7 |
| O. bataua | NOUR | UTS | relative | Graph-based (gb-MEM) | 0.510 | 5 |
| O. bataua | NOUR | ρ | relative | Graph-based (gb-MEM) | 0.351 | 3 |

**Table 2 — Getis-Ord (combinaisons avec ≥1 cluster significatif) :**

| Species | Site | Trait | n total | n hotspot | n coldspot | max Z* | min Z* |
|---|---|---|---|---|---|---|---|
| A. paramaca | NOUR | E' | 66 | 1 | 0 | 2.123 | -1.940 |
| A. paramaca | NOUR | Ey | 66 | 1 | 16 | 2.214 | -3.239 |
| A. paramaca | NOUR | UTS | 66 | 0 | 3 | 1.743 | -2.080 |
| A. paramaca | NOUR | εmax | 66 | 2 | 1 | 2.464 | -1.977 |
| A. paramaca | NOUR | ρ | 66 | 2 | 17 | 2.626 | -3.445 |
| A. sciophilum | MC87 | E' | 60 | 1 | 0 | 2.066 | -1.102 |
| A. sciophilum | MC87 | Ey | 60 | 12 | 2 | 3.239 | -2.155 |
| A. sciophilum | MC87 | UTS | 60 | 7 | 11 | 3.236 | -3.315 |
| A. sciophilum | MC87 | εmax | 60 | 7 | 11 | 2.671 | -2.852 |
| A. sciophilum | MC87 | ρ | 60 | 9 | 1 | 2.243 | -2.000 |
| A. sciophilum | NOUR | E' | 41 | 1 | 3 | 2.282 | -2.312 |
| A. sciophilum | NOUR | Ey | 41 | 2 | 2 | 2.440 | -1.987 |
| A. sciophilum | NOUR | UTS | 41 | 1 | 0 | 2.205 | -1.893 |
| A. sciophilum | NOUR | ρ | 41 | 2 | 1 | 2.152 | -2.015 |
| O. bacaba | GALB | Ey | 50 | 4 | 0 | **2.609** | **-1.720** |
| O. bacaba | GALB | UTS | 50 | 3 | 1 | **2.839** | **-2.213** |
| O. bacaba | GALB | ρ | 50 | 5 | 0 | 2.625 | -1.904 |
| O. bacaba | NOUR | E' | 50 | 0 | 4 | 1.644 | -2.153 |
| O. bacaba | NOUR | UTS | 50 | 0 | 8 | 1.537 | -2.396 |
| O. bacaba | NOUR | εmax | 50 | 0 | 4 | 1.063 | -2.669 |
| O. bataua | MC87 | E' | 57 | 3 | 7 | 2.144 | -3.105 |
| O. bataua | MC87 | UTS | 57 | 0 | 1 | 1.464 | -2.403 |
| O. bataua | MC87 | εmax | 57 | 0 | 7 | 1.802 | -2.483 |
| O. bataua | MC87 | ρ | 57 | 10 | 0 | 4.175 | -1.741 |
| O. bataua | NOUR | E' | 50 | 8 | 2 | 2.469 | -2.560 |
| O. bataua | NOUR | Ey | 50 | 12 | 0 | 3.747 | -1.873 |
| O. bataua | NOUR | UTS | 50 | 10 | 3 | 4.057 | -2.023 |
| O. bataua | NOUR | εmax | 50 | 0 | 4 | 1.869 | -2.306 |
| O. bataua | NOUR | ρ | 50 | 10 | 0 | 3.466 | -1.880 |

*(gras = valeurs mises à jour par la propagation des exclusions du 7 août ; comptages hot/coldspot inchangés partout.)*

**Table 3 — GLS distance-au-fossé (effets significatifs, p<0.05 brut) :**

| Species | Site | Trait | β1 | SE | p | resid. SAC |
|---|---|---|---|---|---|---|
| A. paramaca | NOUR | E' | 0.293 | 0.121 | 0.0181 * | no |
| A. paramaca | NOUR | Ey | 0.383 | 0.117 | 0.0017 ** | no |
| A. paramaca | NOUR | εmax | -0.244 | 0.122 | 0.0498 * | no |
| A. sciophilum | MC87 | Ey | -0.293 | 0.129 | 0.0271 * | no |
| A. sciophilum | MC87 | UTS | -0.318 | 0.126 | 0.0147 * | no |
| A. sciophilum | MC87 | ρ | -0.293 | 0.128 | 0.0254 * | no |
| O. bataua | NOUR | UTS | 0.299 | 0.140 | 0.0380 * | **yes** |

⚠️ **Point à trancher avant rédaction finale** : le texte actuel du §3 affirme que les tests de Moran résiduels sont non significatifs "in all cases", mais O. bataua/NOUR/UTS a `resid. SAC = yes` dans la table. Soit nuancer la phrase, soit revérifier le calcul.

Sorties : `Out/spatial_lmer/` (`SPATIAL_TABLES_WORD.docx`, `getis_ord/`, `gls_spatial/`, `mem_selection/`, `bubble_maps/`, `r2_decomposition/`) + supplémentaire `SPATIAL_GETIS_SENSITIVITY_SUPP.docx` (robustesse Getis-Ord sur 4 matrices bornées).

---

## 5. Statut

- Les 3 analyses tournent sur le **même jeu de données nettoyé** (exclusions propagées et vérifiées le 7 août 2026).
- Tous les fichiers de sortie (CSV, PNG, Word) sont à jour sur disque.
- Reste à trancher : l'incohérence resid. SAC ci-dessus (Table 3 spatiale).
- Prochaine étape : rédaction du manuscrit (Results, puis Methods si besoin d'ajustement).
