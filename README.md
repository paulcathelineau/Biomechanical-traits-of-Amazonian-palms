# Spatial, Inter- and Intraspecific Variation in Biomechanical Traits of Amazonian Palms

R code to analyse the main QII dataset from the PhD thesis *Inter- and
intraspecific diversity of the biomechanical properties of Amazonian palm
fibres in the forest landscapes of French Guiana* (ERC project **DOPAMICS**).

## Table of contents
- [Data](#data)
- [Repository structure](#repository-structure)
- [Dependencies](#dependencies)
- [Analysis pipeline](#analysis-pipeline)
- [Usage](#usage)
- [Contributing](#contributing)
- [Licence](#licence)

## Data

Biomechanical data are archived on Zenodo:
[record 17280175](https://zenodo.org/records/17280175).

Two Excel workbooks are required. **Download them from Zenodo and place them in
`Data/` with these exact file names** (the paths are hard-coded in the scripts):

| File | Used by | Content |
|------|---------|---------|
| `2026-02-10 Biomechanics data.xlsx` | all three main scripts | sheet 1 = morphology, sheet 2 = biomechanics |
| `2026-04-09 RD centers_enclosures.xlsx` | `main_spatial.R` only | ring-ditch centre coordinates + enclosure polygons |

The `Data/*_lmer_diagnostics/` sub-folders are **created automatically** on the
first run; they store the fitted models (`.rds`) and the per-model diagnostics.

## Repository structure

```
Analysis_main_QII/
│
├── R.Rproj                              # RStudio project (here() root)
├── README.md
│
├── Data/                                # Input workbooks (from Zenodo) + saved diagnostics
│   ├── 2026-02-10 Biomechanics data.xlsx
│   ├── 2026-04-09 RD centers_enclosures.xlsx
│   ├── interspe_lmer_diagnostics/       # interspecific models (.rds) + DHARMa diagnostics
│   ├── intraspe_lmer_diagnostics/       # per-species × trait diagnostics + clean-data .rds
│   └── spatial_lmer_diagnostics/
│
├── R/
│   ├── main_interspecific.R             # entry point — interspecific analysis
│   ├── main_intraspecific.R             # entry point — intraspecific analysis
│   ├── main_spatial.R                   # entry point — spatial analysis
│   ├── Carto-MC87.R                     # standalone map of the MC87 ring-ditch site
│   │
│   ├── interspecific/
│   │   ├── prep_data_interspecific.R
│   │   ├── diagnostic_interspecific.R
│   │   ├── interspecific_models_analysis.R
│   │   └── interspecific_figures.R
│   │
│   ├── intraspecific/
│   │   ├── prep_data_intraspecific.R
│   │   ├── diagnostic_intraspecific.R
│   │   ├── intraspecific_models_analysis.R
│   │   ├── intraspecific_figures.R
│   │   └── export_recap_intraspecific.R
│   │
│   └── spatial/
│       ├── prep_data_spatial.R
│       ├── spatial_model.R              # SWM builders, Getis-Ord, SWM/MEM selection, LMM, spatial models
│       ├── spatial_figures.R            # maps, connectivity, result figures, Word tables
│       ├── test_getis_sensitivity.R     # Getis-Ord SWM sensitivity (diagnostic, not sourced by main)
│       └── make_getis_sensitivity_supp.R # standalone: regenerates the Getis supplementary tables
│
└── Out/
    ├── interspe_lmer/                   # figures, tables (CSV/PNG) and Word tables (flat)
    │
    ├── intraspe_lmer/
    │   └── model_tests/                 # selected models, R²/contrast tables, summaries
    │       ├── BOXPLOTS_SITE/           # per-site boxplots (best model = "site")
    │       ├── PLOTS_ONT/               # ontogeny model (single slope)
    │       └── PLOTS_FULL/              # full model (site + ontogeny, additive)
    │
    └── spatial_lmer/
        ├── getis_ord/ , getis_ord_gi_only/ , getis_ord_gistar_only/
        ├── mem_selection/ , swm_connectivity/ , gls_spatial/
        ├── bubble_maps/ , r2_decomposition/ , SPATIAL_TABLES_WORD.docx
```

> Note: candidate intraspecific models are **null / site / ontogeny / full**,
> where `full = site + ontogeny` is **additive** (`~ site + ont + (1|base_id)`).
> There is no `site × ontogeny` interaction model.

## Dependencies

R ≥ 4.2 is recommended. Install the required packages once:

```r
install.packages(c(
  # core / data
  "here", "tidyverse", "readxl", "janitor",
  # mixed models & inference
  "lme4", "lmerTest", "DHARMa", "influence.ME", "glmmTMB", "nlme",
  "car", "MuMIn", "performance", "emmeans", "multcomp", "multcompView",
  "MASS", "ggeffects",
  # spatial
  "sf", "terra", "elevatr", "spdep", "gstat", "sp", "automap", "igraph",
  "adespatial", "ade4",   # SWM/MEM selection (Bauman) + MEM spectral analysis
  # figures & tables
  "ggplot2", "cowplot", "patchwork", "scales", "ggrepel", "ggridges",
  "ggbeeswarm", "ggpattern", "ggnewscale", "sjPlot", "gt", "flextable",
  "officer", "gridExtra", "lattice", "ggpubr", "rstatix",
  # PNG export of HTML tables (spatial)
  "webshot2", "htmltools"
))
```

## Analysis pipeline

The three analyses share the same backbone (diagnostics → fitting → selection →
figures); the spatial analysis adds a dedicated spatial-structure stage.

### 1. Model diagnostics (DHARMa)
- Simulation-based residual checks: **dispersion**, **uniformity** and
  **outliers** (`DHARMa`).
- Graphical diagnostics: residuals vs fitted, scale–location, DHARMa
  QQ-uniform.
- Intraspecific analysis additionally performs a **data-driven transformation
  choice** (raw vs log) per trait, based on the DHARMa tests and AICc.

### 2. Model fitting
- Linear mixed-effects models (LMMs) with an individual-level random intercept.
- **Interspecific**: `trait ~ species + (1|base_id)` (`nlme::lme`). `base_id`
  is a globally unique palm id, so the random intercept already nests
  individuals within species. For each trait, three candidate models are
  compared by AIC (all fitted by ML): a null model, a full model with a
  **common** residual variance, and a full model with a **species-specific**
  residual variance (`weights = varIdent(~1|species)`). The residual-variance
  structure minimising AIC is retained; the species effect is then tested by a
  likelihood-ratio test under that structure, and the model refitted by REML.
- **Intraspecific** (one model set fitted **per species**): four nested
  candidate LMMs, all with `(1|base_id)` and a homogeneous residual variance
  across sites, compared by AICc:
  - `null`     : `trait ~ 1`
  - `ontogeny` : `trait ~ ont`          (`ont` = rachis length, a quantitative
    proxy of developmental stage)
  - `site`     : `trait ~ site`
  - `full`     : `trait ~ site + ont`

  The **site** effect is tested by `full` vs `ontogeny` and the **ontogeny**
  effect by `full` vs `site` (partial LRTs, i.e. each effect adjusted for the
  other).
- **Spatial**: distance-to-centre LMMs and per-species × site linear models
  with spatially correlated residuals (fitted by REML; `nlme::gls`).

### 3. Model selection & inference
- Likelihood-ratio tests and AICc model comparison; Akaike weights.
- Effect sizes: marginal / conditional R² (Nakagawa) and ICC.
- Post-hoc: Tukey contrasts / compact-letter displays.

### 4. Spatial structure (spatial analysis only)
- Candidate spatial weighting matrices (SWM): distance-based (db-MEM) **and**
  graph-based (gb-MEM: Delaunay, Gabriel, relative-neighbour graphs).
- **SWM/MEM selection per combination** (Bauman 2018): the optimal SWM is
  chosen per species × site × trait by the adjusted R² of its MEMs, with
  type-I error control. This is the primary spatial-structure analysis and
  subsumes a separate global Moran's I test (MEM eigenvalues *are* Moran's I;
  Dray et al. 2006), which was therefore removed.
- Local clustering (**Getis-Ord Gi / Gi★**) using the original Getis & Ord
  (1992) statistic: a **uniform binary distance band at the ring-ditch enclosure
  radius** (`r = sqrt(A / pi)`), chosen *a priori* and bounded so the
  neighbourhood stays local (`n >> m`; Ord & Getis 1995). Hot/cold spots are
  classified with two-sided normal-reference |Z| thresholds and cross-checked
  with 999-permutation p-values. The matrix choice is supported by a
  **sensitivity analysis** over the bounded distance-based candidates (binary vs
  inverse-distance band, minimum-connected graphs) — see
  `spatial/test_getis_sensitivity.R`.
- Moran test on model **residuals** to validate each spatial model.

### 5. Visualisation and tables
- Hotspot maps, connectivity graphs, distance-gradient and LMM figures, and
  publication-ready Word tables (`SPATIAL_TABLES_WORD.docx`: SWM/MEM selection,
  Getis-Ord clustering, and the spatial distance-to-centre model — a linear
  model with spatially correlated residuals, not a GLS in the strict sense).

## Usage

A local installation is recommended.

### Clone the repository
```bash
git clone https://github.com/paulcathelineau/Analysis_main_QII.git
cd Analysis_main_QII
```

### Set up
1. Open `R.Rproj` in **RStudio** (this sets the `here()` project root).
2. Install the [dependencies](#dependencies).
3. Place the two Zenodo workbooks in `Data/` (see [Data](#data)).

### Run
Each main script is self-contained and sources its own libraries:

- `R/main_interspecific.R`
- `R/main_intraspecific.R`
- `R/main_spatial.R`

Optional standalone scripts:

- `R/Carto-MC87.R` — MC87 site map; fully standalone (reads the workbooks
  directly), writes PNGs to the working directory.
- `R/spatial/make_getis_sensitivity_supp.R` — regenerates the Getis-Ord
  **supplementary** material (SWM sensitivity CSV + Word tables S1/S2, and the
  optional FWER/Šidák tables) without running `main_spatial.R` or downloading
  the DEM. Source it with `R.Rproj` open; outputs go to `Out/spatial_lmer/`.

Within each `R/<analysis>/` sub-folder, files follow the logical order:
data preparation → diagnostics → model fitting → figures.

## Contributing

This repository is primarily intended for reproducibility of the PhD and ERC
project analyses. External contributions are welcome for methodological
discussion, bug fixes or improvements.

1. **Fork** the repository and clone your fork:
   ```bash
   git clone https://github.com/<your-username>/Analysis_main_QII.git
   cd Analysis_main_QII
   ```
2. **Create a working branch**:
   ```bash
   git checkout -b my-feature
   ```
3. **Make changes locally**: edit or add R scripts in `R/`, keep the existing
   folder structure, keep scripts reproducible and documented, and avoid
   committing large generated outputs (`Data/*_diagnostics/`, `Out/`).
4. **Commit and push**:
   ```bash
   git add .
   git commit -m "Clear and concise description of changes"
   git push origin my-feature
   ```
5. **Open a Pull Request** to `main`, describing what changed, why, and which
   analyses are affected.

Pull requests are reviewed for scientific consistency, reproducibility, code
clarity and coherence with the analysis pipeline.

## Licence

To be defined. Unless stated otherwise, the code is intended for academic and
non-commercial use.
