# Analysis_main_QII
Code R to analyse the data of the main QII from the thesis 'Inter and intra-specific diversity of biomechanicals properties of Amazonian’s palm fibers in woodlandscape of french Guiana' from the ERC Project Dopamics

## Tables des matières
- [Data](#Data)
- [Architecture](#Architecture)
- [Utilisation](#utilisation)
- [Contribuer](#contribuer)
- [Licence](#licence)

## Data
Biomechanical data are available here : [Dépôt](https://zenodo.org/records/17280175?preview=1&token=eyJhbGciOiJIUzUxMiIsImlhdCI6MTc2NTM3MzU5MiwiZXhwIjoxNzc3NTkzNTk5fQ.eyJpZCI6ImJmYjkwMWM2LWQ1OWYtNGEyOS05YTE2LTBkZDNjNDE0ZjdmMSIsImRhdGEiOnt9LCJyYW5kb20iOiJiNmM0NWNiMDQyZjMwMzVjYWM4YjQ2YTMwMzgxNDg0ZiJ9.CRLFpYJ04kpIARoeEHFltzgJdFzAXTPb1vYx83tJN8Ps3mveuPO9Sr93qLZIpAVMolRVtExkuzZRVdvPTUwR4A)

## Architecture
```
my_project/                          # Your project name, redefine it then in the main code
│
├── Data/                            # 2025-10-06 Biomechanics data.xlsx avalaible on zenodo (cf Dépôt)
│ ├── interspe_lmer_diagnostics/       # Models diagnostics, heteroscedasticity, uniformity, outliers
│ └── intraspe_lmer_diagnostics/     
│ └── spatial_lmer_diagnostics/      
│
├── R/                               
│ ├── Analysis_main_QII/             # Main code for each part (inter- intraspecific and spatial)
│   ├── intraspecific/                 # utils for the main code with (1-prep_data, 2-diagnostic, 3-models_analysis and 4-figures)
│   ├── interspecific/
│   └── spatial/
│
│
├── Out/             
│ ├── intraspe_lmer/                 # Main code for each part (inter- intraspecific and spatial)
│ │   ├── diagnostics/                 # Diagnostics of selected models in .txt files (KS test, dispersion, outliers)
│ │   └── model_tests/                      # table of selected models and post-hoc analyses in .csv files and table in .png files
│ │       ├── BOXPLOTS_SITE/             # Boxplots of site model
│ │       ├── PLOTS_ONT/                 # Plots of ontogeny model
│ │       ├── PLOTS_BOTH/                # Plots of ontogeny and site model
│ │       └── PLOTS_FULL/                # Plots of interaction between ontogeny and site model     
│ └── interspe_lmer/                   # Table of post-hoc analyse in .png files and plots of each variables
```

```bash
git clone https://github.com/ton-utilisateur/ton-projet.git
cd ton-projet
