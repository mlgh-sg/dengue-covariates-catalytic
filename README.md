# Bayesian Hierarchical Catalytic Model for Dengue

Code repository for the manuscript: Reported dengue incidence misdirects vaccine targeting in Java and Bali: a Bayesian hierarchical modelling study

## Overview

This repository contains code for a Bayesian hierarchical catalytic model that estimates time-varying force of infection (FOI) and reporting rates across 128 districts in Java and Bali, Indonesia (2016–2024). The model integrates age-stratified case data, aggregate case data, and seroprevalence data within a unified hierarchical framework.

## Repository Structure

```
├── model/
│   ├── bayesian-hierarchical-catalytic-model-covariates.stan    Main model
│   ├── bayesian-hierarchical-catalytic-model-covariates-gq.stan Generated quantities (LOO)
│   └── bayesian-hierarchical-catalytic-model-null.stan          Null model (single FOI/rho)
│
├── script/
│   ├── 00-functions.R                       Shared helper functions and plot themes
│   ├── 01-data-preparation/                 Process raw surveillance data → Stan-ready format
│   ├── 02-synthetic-data/                   Generate synthetic datasets for model validation
│   ├── 03-model-run/                        Fit Stan models (HPC or local)
│   │   ├── 00-config.R                      Shared sampling settings and fit_model() helper
│   │   ├── run-real-*.R                     4 scripts for real data scenarios
│   │   ├── run-synthetic-*.R                24 scripts for synthetic scenarios (S1–S4 × cov × sero)
│   │   └── run-all.R                        Sequential wrapper for local runs
│   └── 04-analysis/                         Post-fitting analysis and figure generation
│       ├── real-data-analysis.R             Figs 3–8 and Fig S7
│       ├── synthetic-validation-analysis.R  Figs 1–2 (no seroprevalence)
│       ├── synthetic-validation-analysis-sero2014.R  Figs S2–S3
│       ├── synthetic-validation-analysis-sero2019.R  Figs S4–S5
│       ├── synthetic-validation-comparison.R          Fig S6
│       ├── cri-width-analysis.R             Fig S1
│       ├── somecovariates-robustness-analysis.R       Figs S8–S10
│       ├── foi-upper-bound-check.R          Fig S11
│       ├── prior-sensitivity-check.R        Fig S12
│       ├── loo-elpd-comparison.R            Table S1
│       ├── null-model-comparison.R
│       ├── seroprevalence-calibration-comparison.R
│       ├── incidence-vs-sero-prioritisation.R
│       ├── incidence-vs-sero-prioritisation-strict.R
│       └── surveillance-covariate-correlation.R
│
├── data/
│   ├── raw/
│   │   ├── admin2_list.csv                  District ID reference list
│   │   ├── pop-pyramid-indonesia.csv        National population age structure
│   │   ├── pop_age_simplegrowth_2009_2024.rds  District-level population by age and year
│   │   ├── seroprev_study_data_bali.xlsx    Seroprevalence study data (Bali)
│   │   ├── surveillance_admin1.rds          Province-level surveillance capacity covariate
│   │   ├── surveillance_admin2.rds          District-level surveillance capacity covariate
│   │   └── synthetic_dengue_data_all_scenarios.rds  Synthetic true parameters
│   │   # dengue-total-yearly-admin2.xlsx and dhf-routine-surveillance-04112025.xlsx
│   │   # excluded (non-public dengue case data — contact corresponding author)
│   ├── processed/
│   │   ├── elev_admin2.rds                  Elevation covariate (SRTM, district-level)
│   │   ├── oni.rds                          Oceanic Niño Index (ONI) time series
│   │   ├── prec_yearly_admin2_lag3.rds      Rainfall covariate (ERA5, 3-year lag)
│   │   └── urban_admin2.rds                 Urbanisation covariate (population-weighted)
│   ├── shapefiles/
│   │   ├── admin1/                          Province boundaries (geoBoundaries)
│   │   ├── admin2/                          District boundaries (geoBoundaries)
│   │   ├── region/                          Island/region boundaries
│   │   └── other/                           Neighbouring countries shapefile
│   └── stan/
│       ├── real/                            Empty — Stan-ready real data not included
│       │                                    (requires non-public surveillance data)
│       └── synthetic/
│           ├── stan_data_scenario_{1-4}_{nocovariates_,somecovariates_,}.rds  12 files
│           └── with_sero/
│               └── stan_data_scenario_{1-4}_{nocovariates_,}sero{2014,2019}.rds  16 files
│
├── output/
│   ├── synthetic_dengue_data_all_scenarios.rds   True parameters for synthetic validation
│   ├── fits/
│   │   ├── real/          Empty — model fits not included (hundreds of MB each)
│   │   └── synthetic/
│   │       └── with_sero/ Empty — model fits not included
│   └── tables/            Empty — populated when analysis scripts are run
│
└── figures/
    ├── main/              Main manuscript figures (Fig 1–8, PDF and PNG)
    └── supplementary/     Supplementary figures (Fig S1–S12, PDF and PNG)
```

## Data Availability

**Real surveillance data** (`data/stan/real/`) are not included in this repository as they contain non-public Indonesian dengue case data. Requests for access should be directed to [corresponding author].

**Shapefiles** are from the Humanitarian Data Exchange (humdata.org):
- Admin 1 & 2 boundaries for Indonesia: https://data.humdata.org/dataset/geoboundaries-admin-boundaries-for-indonesia
- Place the downloaded files in `data/shapefiles/admin1/` and `data/shapefiles/admin2/`

**Model fits** are not included (files are several hundred MB each). To reproduce fits, run the scripts in `script/03-model-run/` after obtaining the Stan data.

## Requirements

- R (≥ 4.2)
- [cmdstanr](https://mc-stan.org/cmdstanr/) with CmdStan installed
- R packages: `tidyverse`, `posterior`, `patchwork`, `ggrepel`, `sf`, `cowplot`

## Reproducing the Analysis

1. **Synthetic validation** (no real data required):
   ```r
   # Fit models (HPC recommended)
   source("script/03-model-run/run-all.R")

   # Produce figures
   source("script/04-analysis/synthetic-validation-analysis-sero2014.R")  # Figs 1–2, S2–S3
   source("script/04-analysis/cri-width-analysis.R")                      # Fig S1
   ```

2. **Real data analysis** (requires access to surveillance data):
   ```r
   source("script/04-analysis/real-data-analysis.R")   # Figs 3–8, S7
   ```

## Citation

Djaafara BA, Elyazar IR, Yosephine P, Surya A, et al. Bridging surveillance gaps in dengue: a hierarchical model integrating mixed data sources for transmission estimation and vaccine targeting. medRxiv. 2026:2026-07. [preprint] DOI:10.64898/2026.07.15.26358208
