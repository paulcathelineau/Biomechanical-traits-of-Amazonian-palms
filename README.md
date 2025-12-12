# Analysis_main_QII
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
my_project/ # Your project name, redefine it in the main code
│
├── Analysis_main_QII.Rproj     ← racine du projet
│
├── Data/ # Input biomechanical data (Excel file from Zenodo)
│ ├── interspe_lmer_diagnostics/ # Diagnostics for interspecific LMM models
│ ├── intraspe_lmer_diagnostics/ # Diagnostics for intraspecific LMM models
│ └── spatial_lmer_diagnostics/ # Diagnostics for spatial LMM models
│
├── R/
│ ├── Analysis_main_QII/ # Main analysis scripts
│ │ ├── intraspecific/ # 1-prep_data, 2-diagnostic, 3-models_analysis, 4-figures
│ │ ├── interspecific/ # Interspecific models, post-hoc, figures
│ │ └── spatial/ # Spatial models and diagnostics
│ │
│ └── utils/ # Global helper functions
│
├── Out/
│ ├── intraspe_lmer/
│ │ ├── diagnostics/ # Text diagnostics of selected models (KS test, dispersion, outliers)
│ │ └── model_tests/ # Selected models, post-hoc tables, summary CSV & PNG
│ │ ├── BOXPLOTS_SITE/ # Boxplots of site effect models
│ │ ├── PLOTS_ONT/ # Ontogeny-only model visualisations
│ │ ├── PLOTS_BOTH/ # Ontogeny + site additive model
│ │ └── PLOTS_FULL/ # Ontogeny × site interaction model
│ │
│ └── interspe_lmer/
│ ├── tables/ # Post-hoc Tukey tables (PNG, CSV)
│ └── figures/ # Plots for each biomechanical variable
│
└── Examples/ # Example outputs for documentation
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
Suggestions, issues and methodological discussions are welcome via GitHub issues.

---

## Licence

To be defined.  
Unless stated otherwise, the code is intended for academic and non-commercial use.

