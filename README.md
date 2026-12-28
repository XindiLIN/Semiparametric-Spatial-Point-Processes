# Code and Data for "Semiparametric Spatial Point Processes with Application to Spatial Distribution of PFAS"

Xindi Lin, Bumjun Park, Christopher Zahasky, and Hyunseung Kang

This archive contains the R code and data needed to reproduce the simulation studies (Section 5), the PFAS data analysis (Section 6), and the additional simulation results in Section 4 of the Supplementary Materials (Supplementary Tables 1 and 2).

The same code is available at https://github.com/XindiLIN/Semiparametric-Spatial-Point-Processes and archived on Zenodo (https://doi.org/10.5281/zenodo.20549183). The code for the earlier arXiv version of the paper (arXiv:2410.04359), including the forest ecology analysis, is in release v1.0.0 (https://github.com/XindiLIN/Semiparametric-Spatial-Point-Processes/releases/tag/v1.0.0).

---

## Contents

```
.
├── README.md
├── LICENSE
├── code/
│   ├── simulation/
│   │   ├── semi_spp_functions.R                 # Core functions: semiparametric estimator and variance estimators
│   │   ├── simulation_functions.R               # Simulation helpers and covariate generators
│   │   ├── generate_gaussian_process.R          # Generates the Gaussian covariate fields in data/simulated_Gaussian_field/
│   │   ├── Poisson_simulation.R                 # Table 1 (and Supplementary Table 1 with method = "mpl")
│   │   ├── LGCP_simulation.R                    # Table 2 (and Supplementary Table 2 with method = "mpl")
│   │   └── model_misspecification_simulation.R  # Table 3
│   └── PFAS_analysis/
│       ├── 01_data_prep.R                       # Load and filter PFAS data; map of measurement locations
│       ├── 02_covariate_images.R                # IDW pixel images of the covariates (slow; run once)
│       ├── 03_fit_ipp.R                         # Fit the parametric and semiparametric models (sourced by 04 and 05)
│       ├── 04_inference.R                       # Table 4 and the estimated nuisance function
│       ├── 05_predict_and_plot.R                # National quantile maps of fitted intensity
│       ├── 06_zoom_maps.R                       # Alabama and California quantile maps
│       └── 07_final_figures.R                   # Figures 1 and 2 as multi-panel files (panels A-D)
├── data/
│   ├── PFAS/
│   │   ├── IPP Ready Model Data.csv             # 8,910 PFAS measurements with covariates (model fitting)
│   │   └── IPP Ready Extrap Data.csv            # 20,000 covariate locations (prediction)
│   └── simulated_Gaussian_field/
│       ├── simulated_field_1_large.csv          # Pre-generated Gaussian random field 1
│       └── simulated_field_2_large.csv          # Pre-generated Gaussian random field 2
└── output/
    ├── simulation/                              # Simulation results (.csv) for Tables 1-3
    └── PFAS/                                    # Table 4 (.csv) and figure panels (.png)
```

## Correspondence between the paper and the code

| Result in the paper | Script | Output |
|---|---|---|
| Table 1 (Poisson processes) | `code/simulation/Poisson_simulation.R` | `output/simulation/Table_1_poisson_simulation_results_logi.csv` |
| Table 2 (log-Gaussian Cox processes) | `code/simulation/LGCP_simulation.R` | `output/simulation/Table_2_lgcp_simulation_results_logi.csv` |
| Table 3 (model mis-specification) | `code/simulation/model_misspecification_simulation.R` | `output/simulation/Table_3_model_misspecification_results.csv` |
| Supplementary Table 1, rows "mpl" | `Poisson_simulation.R` with `method = "mpl"` | `output/simulation/Table_1_poisson_simulation_results_mpl.csv` |
| Supplementary Table 2, rows "mpl" | `LGCP_simulation.R` with `method = "mpl"` | `output/simulation/Table_2_lgcp_simulation_results_mpl.csv` |
| Table 4 (PFAS inference) | `code/PFAS_analysis/04_inference.R` | `output/PFAS/Table_4_inference_results.csv` |
| Figure 1 (panels A-D, as in the paper) | `code/PFAS_analysis/07_final_figures.R` | `output/PFAS/fig1.tiff` |
| Figure 2 (panels A-D, as in the paper) | `code/PFAS_analysis/07_final_figures.R` | `output/PFAS/fig2.tiff` |
| Figure 1A-B (national quantile maps) | `code/PFAS_analysis/05_predict_and_plot.R` | `output/PFAS/intensity_map_parametric.png`, `output/PFAS/intensity_map_semiparametric.png` |
| Figure 1C (measurement locations) | `code/PFAS_analysis/01_data_prep.R` | `output/PFAS/pfas_measurement_locations.png` |
| Figure 1D (nuisance function) | `code/PFAS_analysis/04_inference.R` | `output/PFAS/nuisance_effect_median_earnings.png` |
| Figure 2A-D (Alabama and California maps) | `code/PFAS_analysis/06_zoom_maps.R` | `output/PFAS/intensity_map_{parametric,semiparametric}_{Alabama,California}.png` |

Notes:

- The "logi" rows of Supplementary Tables 1 and 2 are the results in Tables 1 and 2. The "mpl" rows are obtained by setting `method = "mpl"` near the top of `Poisson_simulation.R` and `LGCP_simulation.R` and re-running the script. The output file name ends with the method, so the two runs do not overwrite each other.
- In the simulation output files, `Bias` is multiplied by 100 and coverage probabilities are in percent, as in the paper. In the Table 2 file, columns ending in `_star` correspond to a known pair correlation function (columns marked `*` in Table 2).
- `07_final_figures.R` assembles Figures 1 and 2 exactly as they appear in the paper. Steps 01-06 also save each panel as a separate file. All maps in both figures share one set of colour classes: quantiles of the fitted intensities of both models combined.

## Reproducing the results

Start R with the working directory set to the root of this archive (the folder that contains this README). All paths in the scripts are relative to this folder.

### Simulation studies (Section 5, Tables 1-3; Supplementary Tables 1-2)

The Gaussian covariate fields are pre-generated in `data/simulated_Gaussian_field/`. To regenerate them (about 30 minutes and 16 GB of memory):

```r
source("code/simulation/generate_gaussian_process.R")
```

Each simulation study runs independently with 1000 replications:

```r
source("code/simulation/Poisson_simulation.R")                # Table 1 (about 3.4 hours)
source("code/simulation/LGCP_simulation.R")                   # Table 2 (about 9.9 hours)
source("code/simulation/model_misspecification_simulation.R") # Table 3 (about 3.1 hours)
```

Running times were measured on a MacBook Pro (Apple M1, 8 GB memory). For a quick check that a script runs, set `iter` to a small number (e.g., `iter = 2`) at the top of the script. A few `mgcv` warnings ("Fitting terminated with step failure") are expected over 1000 replications.

### PFAS data analysis (Section 6, Table 4, Figures 1-2)

Run the scripts in order:

```r
source("code/PFAS_analysis/01_data_prep.R")         # spatial objects; saves output/PFAS/prepared_data.RData
source("code/PFAS_analysis/02_covariate_images.R")  # covariate images; saves output/PFAS/cov_extrapolation_im.RData
source("code/PFAS_analysis/04_inference.R")         # Table 4 and nuisance function (sources 03_fit_ipp.R)
source("code/PFAS_analysis/05_predict_and_plot.R")  # national maps (sources 03_fit_ipp.R); saves output/PFAS/national_grid.RData
source("code/PFAS_analysis/06_zoom_maps.R")         # Alabama and California maps
source("code/PFAS_analysis/07_final_figures.R")     # Figures 1 and 2 (sources 03_fit_ipp.R)
```

The full pipeline takes about 25 minutes on a MacBook Pro. Step 2 (inverse-distance-weighted interpolation at 1 km resolution) takes about 22 minutes of that and only needs to be run once. The intermediate `.RData` files from steps 1, 2 and 5 (about 120 MB in total) are not included in this archive; the scripts above recreate them.

## Data

- `data/PFAS/`: groundwater PFAS (PFOA and PFOS) measurements and covariates from Park, Kang, and Zahasky (2024), "Statistical Mapping of PFOA and PFOS in Groundwater throughout the Contiguous United States," *Environmental Science & Technology*, 58(44), 19843-19850. The data are publicly available at https://github.com/bpark67/mapping-pfas. `Concentration` is the sum of PFOS and PFOA (ppt); an event is a location with `Concentration >= 8`. The models are fitted to the 13 states listed in `01_data_prep.R`. The target covariates are the distances to airports, military bases, landfills, apparel manufacturers, and furniture manufacturers. The nuisance covariates are population density (`PopDen`), median household income (`Median.Earnings.Inflation.Adj.2020`), and the percentage of the population with a Bachelor's degree (`Bachelor.Degree.Percent.2020`).
- `data/simulated_Gaussian_field/`: two zero-mean Gaussian random fields on a 100 x 100 grid over [0, 2] x [0, 2] with covariance function exp(-r/0.05), generated by `generate_gaussian_process.R` with seed 1.

## Software

All code is written in R. The code was last run with R 4.5.1 and the following package versions:

| Package | Version | Use |
|---|---|---|
| `spatstat` (`spatstat.model`) | 3.5.0 | Point process models (`ppm`, `kppm`) |
| `mgcv` | 1.9.3 | Penalized-spline nuisance estimation |
| `gratia` | 0.11.1 | Plot of the estimated nuisance function |
| `sf` | 1.0.21 | Spatial data handling |
| `gstat` | 2.1.4 | IDW interpolation for maps |
| `rnaturalearth`, `rnaturalearthdata`, `rnaturalearthhires` | 1.1.0, 1.0.0, 1.0.0.9000 | US state boundaries |
| `ggplot2`, `tidyverse` | 4.0.0, 2.0.0 | Plotting and data manipulation |
| `patchwork`, `ragg` | 1.3.2, 1.5.0 | Multi-panel figures and TIFF output |
| `spam` | 2.11.1 | Generating the Gaussian random fields |

Install with:

```r
install.packages(c("spatstat", "mgcv", "gratia", "sf", "gstat",
                   "rnaturalearth", "rnaturalearthdata", "ggplot2",
                   "tidyverse", "spam", "patchwork", "ragg", "remotes"))
remotes::install_github("ropensci/rnaturalearthhires")
```

## License

The code is released under the MIT License (see `LICENSE`).
