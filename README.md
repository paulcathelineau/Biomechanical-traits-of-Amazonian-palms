# Spatial, Inter- and Intraspecific Variation in Biomechanical Traits of Amazonian Palms
Code R to analyse the data of the main QII from the thesis 'Inter and intra-specific diversity of biomechanicals properties of Amazonian’s palm fibers in woodlandscape of french Guiana' from the ERC Project Dopamics

## Tables des matières
- [Data](#Data)
- [Architecture](#Architecture)
- [Pipeline](#Pipeline)
- [Utilisation](#utilisation)
- [Contribuer](#contribuer)
- [Licence](#licence)

## Data
Biomechanical data are available here : [Dépôt](https://zenodo.org/records/17280175?preview=1&token=eyJhbGciOiJIUzUxMiIsImlhdCI6MTc2NTM3MzU5MiwiZXhwIjoxNzc3NTkzNTk5fQ.eyJpZCI6ImJmYjkwMWM2LWQ1OWYtNGEyOS05YTE2LTBkZDNjNDE0ZjdmMSIsImRhdGEiOnt9LCJyYW5kb20iOiJiNmM0NWNiMDQyZjMwMzVjYWM4YjQ2YTMwMzgxNDg0ZiJ9.CRLFpYJ04kpIARoeEHFltzgJdFzAXTPb1vYx83tJN8Ps3mveuPO9Sr93qLZIpAVMolRVtExkuzZRVdvPTUwR4A)

## Architecture
```
Analysis_main_QII/
│
├── R.Rproj     ← racine du projet
│
├── Data/                            # Input biomechanical data (Excel file from Zenodo)
│ ├── interspe_lmer_diagnostics/     # Diagnostics LMM models
│ ├── intraspe_lmer_diagnostics/ 
│ └── spatial_lmer_diagnostics/ 
│
├── R/
│ ├── Analysis_main_QII/             # Main analysis scripts
│   ├── intraspecific/               # 1-prep_data, 2-diagnostic, 3-models_analysis, 4-figures
│   ├── interspecific/               # Interspecific models, post-hoc, figures
│   └── spatial/                     # Spatial models and diagnostics
│
├── Out/
│ ├── intraspe_lmer/
│ │ ├── diagnostics/                 # Text diagnostics of selected models (KS test, dispersion, outliers)
│ │ └── model_tests/                 # Selected models, post-hoc tables, summary CSV & PNG
│ │ ├── BOXPLOTS_SITE/               # Boxplots of site effect models
│ │ ├── PLOTS_ONT/                   # Ontogeny-only model visualisations
│ │ ├── PLOTS_BOTH/                  # Ontogeny + site additive model
│ │ └── PLOTS_FULL/                  # Ontogeny × site interaction model
│ │
│ └── interspe_lmer/
│ ├── tables/                        # Post-hoc Tukey tables (PNG, CSV)
│ └── figures/                       # Plots for each biomechanical variable
│
└── Examples/                        # Example outputs for documentation
```

## Analysis pipeline

All analyses follow the same general workflow:

### 1. Model diagnostics
- **Normality of residuals**  
  *(required for valid t-tests and confidence intervals)*
- **Homoscedasticity**  
  *(to avoid type I and II errors, biased p-values, etc.)*
- **Graphical diagnostics**:
  - Residuals vs fitted
  - Scale–location plots
  - DHARMa QQ-uniform plots

### 2. Model fitting
- Linear mixed-effects models (LMMs)
- Interspecific, intraspecific and spatial structures
- Multiple response transformations tested when necessary

### 3. Model selection & inference
- Model comparison
- Post-hoc tests
- Effect size estimation

### 4. Visualisation
- Boxplots
- Model-based predictions
- Diagnostic and summary figures

---

## Utilisation

A local installation is highly recommended.

### Clone the repository

```bash
git clone https://github.com/paulcathelineau/Analysis_main_QII.git
cd Analysis_main_QII
```

### Open the project
Open `R.Rproj` in **RStudio**.

### Run :
- R/main_interspecific.R
- R/main_intraspecfic.R
- R/main_spatial.R

### Run analyses
Scripts are organised by analysis type in the `R/` directory.  
Each subfolder follows a logical execution order:
1. data preparation
2. diagnostics
3. model fitting
4. figures

---

## Contributing

This repository is primarily intended for reproducibility of the PhD and ERC project analyses.
External contributions are welcome for methodological discussions, bug fixes, or improvements.

### A. Fork the repository (recommended)
1. Click Fork on the GitHub page of this repository.
3. Clone your fork locally:

```bash
git clone https://github.com/<your-username>/Analysis_main_QII.git
cd Analysis_main_QII
```

### B. Create a working branch
```bash
git checkout -b my-feature
```

### C. Make changes locally
1. Edit or add R scripts in the R/ directory
2. Respect the existing folder structure
3. Keep scripts reproducible and well documented
4. Avoid committing large generated outputs unless explicitly required
(use the Examples/ folder if needed)

### Commit your changes:
```bash
git add .
git commit -m "Clear and concise description of changes"
```

### D. Push and open a Pull Request
```bash
git push origin my-feature
```

### On GitHub:
Open a Pull Request to the main branch
Describe clearly:
what was changed
why it was changed
which analyses are affected

### E. Review and integration

Pull requests are reviewed for:
1. scientific consistency
2. reproducibility
3. code clarity
4. coherence with the analysis pipeline
5. Accepted contributions are merged into main.

---

## Licence

To be defined.  
Unless stated otherwise, the code is intended for academic and non-commercial use.

