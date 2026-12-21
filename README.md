# Green_Sahara_Collapse
# README

## 1. Overview

This repository contains the R code and details to download input data required to reproduce the analyses presented in:

**The collapse of the Green Sahara reveals fragmented terrestrial tipping dynamics**

The study investigates the spatial organisation of vegetation transitions during the termination of the African Humid Period (AHP), using monthly output from a 10,000-year palaeoclimate simulation conducted with the global coupled climate–vegetation model HadCM3BB-M2.1d-v1.0.

The analysis focuses on 26 terrestrial grid cells in the north-western Sahara (20–30°N, 20–5°W), at a spatial resolution of 3.75° × 2.5°. Both the forward simulation and its corresponding reverse simulation (where simulations were continued for an additional 9,000 years during which the forcings were reversed) are analysed.

The R workflow consists of three main stages:

1. **Characterising vegetation transitions:** identifying breakpoints in vegetation time series and vegetation–environmental stress relationships, and calculating hysteresis loop areas from the forward and reverse simulations.
2. **Analysing spatial structure:** using multivariate spatial autocorrelation to investigate the spatial organisation of breakpoint and hysteresis variables, including a series of sensitivity analyses.
3. **Investigating environmental associations:** using principal component analysis (PCA) and ordinary least squares (OLS) regression to examine associations between environmental characteristics and the spatial components identified in the previous stage.

The code also includes analyses of precipitation and surface air temperature, in addition to the primary analysis of vegetation cover.

## 2. Repository contents

The repository contains the R scripts and descriptions of the input data.

### Input data
The input data can be downloaded from Zenodo here: **DOI:** 10.5281/zenodo.25425537


| File | Description |
|---|---|
| `forward_full_dataset.csv` | Monthly model output from the forward HadCM3BB-M2.1d-v1.0 simulation clipped to study area |
| `reverse_full_dataset.csv` | Monthly model output from the reverse simulation clipped to study area |
| `combined_soil_variables.csv` | Environmental variables describing soil properties for the study-area grid for 9000 yrs BP|
| `combined_orography_variables.csv` | Orography and physical terrain variables for the study-area grid cells for 9500 yrs BP |
| `xokm.fracPFTs_mm_srf.monthly.nc` | Full global dataset for vegetation cover for the forward simulation used to create a global distance from the sea variable |



The forward and reverse model output files contain the climate and vegetation variables used in the analyses, including fractional vegetation cover, precipitation and surface air temperature. The environmental datasets provide the soil and terrain variables used in the environmental association analyses. The soil and orography files includes the full time series with datapoints every 500 years, however the variables largely remained constant over time besides soil carbon in the soil file and surface elevation for the orogrpahy file. The final netcdf was used to create a global distance from the sea variable, that was then clipped to the study area and used in the environmental associations analysis.

### R scripts

| Script | Description |
|---|---|
| `Green_sahara_collapse_R_code` | Full script for the analysis and results included in the main manuscript and SI1-Main |

## 3. Requirements

The analyses were conducted using **R version 4.4.2**.

The required R packages are loaded at the beginning of the relevant script(s). These include:
- `dplyr` (version 1.1.4) – data manipulation, including filtering, selecting, grouping and summarising model output and analysis results.
- `tidyr` (version 1.3.1) – reshaping and organising data between wide and long formats
- `ggplot2` (version 4.0.3) – creating figures and visual outputs of analysis results
- `future` (version 1.82.0) – setting up parallel processing plans to enable computationally intensive analyses to run across multiple workers
- `future.apply` (version 1.21.0) – applying functions in parallel
- `purr` (version 1.1.0) – applying functions across lists and datasets
- `segmented` (version 2.1.4) – breakpoint detection using segmented regression
- `pracma` (version 2.4.4) – calculation of hysteresis loop areas using numerical integration
- `adespatial` (version 0.3.28) – multivariate spatial autocorrelation analysis using the multispati() function
- `spdep` (version 1.4.2) – defining spatial neighbourhood relationships and weighting matrices using k-nearest neighbours, and calculating Moran's I statistics for spatial component scores
- `ade4` (version 1.7.23) – principal component analysis using dudi.pca(), providing the multivariate input for the spatial autocorrelation analysis
- `geosphere` (version 1.5.20) – calculation of distances to the nearest sea grid cell
- `ncdf4` (version 1.23) – read netcdf files
- `patchwork` (version 1.3.2) – combining multiple ggplot2 figures into composite plots

The scripts load the required libraries at the beginning of execution. If a required package is not installed, it must be installed before running the scripts.

For example:

```r
install.packages("segmented")
```

Repeat this for any other packages that are not already installed.

## 4. Directory structure and file paths

The scripts include code to create additional directories required to store intermediate and final outputs. These directories are created automatically if they do not already exist.

**Before running the scripts:**
1. Download 5 datasets from zenodo (link above) and copy into a folder called input data (if not already included) add to new folder titled Green_sahara_collapse
2. Download R script (titled: Green_sahara_collapse_R_code)
3. Create new R project
4. Copy both the Green_sahara_collapse folder (with datasets included) and R script into the same folder as the new R project
6. Ensure that the input filenames match those specified in the code.

The directory creation code is included in the scripts, so there is no need to create the output directories manually.

The expected directory structure is:

```text
[Green_sahara_collapse]/
│
├── README.md
├── Green_sahara_collapse_R_code
│
├── Input data/
│   ├── forward_full_dataset.csv
│   ├── reverse_full_dataset.csv
│   ├── combined_soil_variables.csv  
│   ├── combined_orography_variables.csv  
│   └── xokm.fracPFTs_mm_srf.monthly.nc
│
└── Outputs/
    ├── Multivariate Morans
    ├── OLS Regression
    ├── Report plots
    ├── Hysteresis loops
    ├── Phase plots
    └── Time
```

*Note: The directory structure above is indicative. Update it to reflect the actual organisation of the repository and the paths specified in the scripts.*

## 5. Analytical workflow

### 5.1. Breakpoint and hysteresis analyses

Breakpoint analyses are performed separately for each grid cell and for the regional mean. Segmented regression models are fitted to vegetation time series and to vegetation cover against insolation seasonal cycle index (SCI), precipitation and temperature.

Models allowing for zero, one or two breakpoints are compared using the Bayesian Information Criterion (BIC). The same approach is applied to the forward and reverse simulations.

Hysteresis loop areas are calculated as the area enclosed between the forward and reverse segmented relationships for each environmental stress variable.

### 5.2. Multivariate spatial autocorrelation

Breakpoint and hysteresis variables are used in multivariate spatial autocorrelation analyses using the `multispati` function from `adespatial`.

Spatial neighbourhoods are defined using four nearest neighbours. Statistical significance is assessed using 999 permutations.

The analysis is repeated across 18 sensitivity-analysis configurations, comprising six subsets of breakpoint and hysteresis variables and three approaches to handling missing breakpoint values.

The primary and secondary spatial components (cs1 and cs2), their associated spatial autocorrelation statistics and the spatial component scores for individual grid cells are used in subsequent analyses.

### 5.3. Environmental association analyses

Environmental variables are used to investigate associations with the spatial component scores identified in the multivariate spatial autocorrelation analyses.

Principal component analysis is applied to the fixed soil and terrain variables to reduce dimensionality and address collinearity. Ordinary least squares regression is then used to assess associations between the resulting environmental variables and significant spatial components.

The scripts also include the production of global extrapolation maps using modern-day environmental conditions and the PCA loadings and scaling parameters derived from the study-area dataset.

### 5.4. Summary statisitcs

Summary statisitics for the tables in the main text as well as SI1-Main are calculated here, including mean, SD and range for breakpoint and hysteresis variables.

## 6. Running the code

To reproduce the analyses:

1. Ensure that R version 4.4.2 or a compatible version is installed.
2. Install any required packages that are not already available in your R environment.
3. Place the input data files in the appropriate directory.
4. Check and update the input directory paths in the scripts.
5. Run the script and check outputs

The scripts create the required output directories automatically and save intermediate and final results to the specified locations.

## 7. Outputs

The scripts generate intermediate and final outputs used in the manuscript and supplementary information. These include:

- Breakpoint estimates for individual grid cells and regional means.
    - For per-unit-time (saved in Time folder) and per-unit-stress (saved in Stress folder)
    - Includes breakpoint plots for individual grid cells, full area means, and combined plots with panels for individual grid cells arranged geographically
- Hysteresis loop areas for vegetation–insolation SCI, vegetation–precipitation and vegetation–temperature relationships.
    - Saved in the folder Hysteresis loops
    - Includes plots showing hysteresis loop areas for individual grid cells, full area means, and combined plots with panels for individual grid cells arranged geographically  
- Results from the 18 multivariate spatial autocorrelation sensitivity analyses.
    - Saved in folder Multivariate Morans
    - Includes moran's I values and permutation significance results for each sensitivity analysis
    - Includes cs-scores datasets for each sensitivity analysis
    - Includes maps of the cs-scores for both the primary (cs1) and secondary (cs2) spatial components for each sensitivity analysis
- Results of environmental PCA and OLS regression analyses.
    - Saved in folder OLS regression
    - Includes figures of the OLS regression analysis results for each of the missing breakpoint treatments
    - Includes PCA scree plot and loadings plot for SI (saved in Report plots)
    - Includes soil carbon map for SI (saved in Report plots)

The output directories are created automatically by the scripts. Existing output files may be overwritten when scripts are rerun, depending on the file-saving commands used.

## 8. Additional information

Further methodological details, including the model configuration, simulation design, breakpoint detection, hysteresis calculations, spatial autocorrelation analyses and environmental regression methods, are provided in the main manuscript.

**Model reference:** Valdes, P. J. et al. The BRIDGE HadCM3 family of climate models: HadCM3@Bristol v1.0. Geosci. Model Dev. 10, 3715–3743 (2017).

**Author/contact:** grace.ellsworth@rothamsted.ac.uk

**Code version/date:** Version: 1, Date: 30-11-2026
