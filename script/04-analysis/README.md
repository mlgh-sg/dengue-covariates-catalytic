# script/04-analysis — figures and tables

Post-fitting analysis for the manuscript. Each script produces one figure or table set from the
model fits in `output/fits/`.

## How the scripts are organised

- **Run in RStudio** with `dengue-hierarchical-catalytic-model.Rproj` open, so the working
  directory is the project root. Source a script or run it section by section; there are no
  command-line arguments.
- **Settings are plain variables at the top** of each script, followed by numbered sections.
- **`helpers/`** holds data-processing functions shared by several scripts (loading fits,
  computing metrics, reconstructing FOI histories and seroprevalence). Figure code is written
  inline in each script.
- **Slow steps are cached** in `output/cache/` or `output/tables/het-validation/`. A
  `RECOMPUTE` flag at the top of a script forces the cache to be rebuilt.
- **Figure and table numbers** are assigned in `figure-numbers.R` only. Scripts save outputs with
  `save_fig(plot, "<key>", width, height)` and `save_table(df, "<key>")`, which write
  `figures/main/fig<N>_<key>`, `figures/supplementary/figS<N>_<key>` and
  `output/tables/tableS<N>_<key>.csv`.

## Layout

| Folder | Contents |
|---|---|
| `helpers/` | `synthetic-helpers.R` (synthetic fits and metrics), `real-data-setup.R` (real-data lookups, population, incidence, shapefiles, serosurveys), `sero-history.R` (FOI history and seroprevalence reconstruction) |
| `main/` | Main manuscript figures |
| `supplementary/synthetic/` | Supplementary figures from synthetic fits (het10 unless stated) |
| `supplementary/real/` | Supplementary figures and tables from real-data fits |

## Figure / table → script map

| No. | Key | Script | Fits used |
|---|---|---|---|
| Fig 1 | `parameter_recovery` | `main/synthetic-validation-het10.R` | het10 base |
| Fig 2 | `temporal_validation` | `main/synthetic-validation-het10.R` | het10 base |
| Fig 3–8 | `study_overview` … `prioritisation_misalignment` | `main/real-data-figures.R` (reads the cache from `main/real-data-posteriors.R`) | real, 4 models |
| S1 | `het_level_comparison` | `supplementary/synthetic/het-level-comparison.R` | het10/50/90 base |
| S2 | `cri_width_analysis` | `supplementary/synthetic/cri-calibration.R` | het10 base |
| S3–S4 | `*_sero2014` | `supplementary/synthetic/sero-timing.R` | het10 with serosurvey at the end of 2014 |
| S5–S6 | `*_sero2019` | `supplementary/synthetic/sero-timing.R` | het10 with serosurvey at the end of 2019 |
| S7 | `sero_comparison` | `supplementary/synthetic/sero-comparison.R` | het10 base + serosurvey variants |
| S8 | `noise_covariate_robustness` | `supplementary/synthetic/noise-covariates.R` | het10 noise covariate |
| S9–S11 | `somecov_*` | `supplementary/synthetic/partial-covariates.R` | het10 base + partial covariates |
| S12 | `sero_sites_2014` | `supplementary/real/sero-sites-2014.R` (reads the cache from `main/real-data-posteriors.R`) | real full model |
| S13 | `prioritisation_misalignment_lenient` | `supplementary/real/prioritisation-lenient.R` | real full model |
| S14 | `sero_calibration_models` | `supplementary/real/sero-calibration-models.R` | real, 4 models |
| S15 | `foi_upper_bound_check` | `supplementary/real/foi-upper-bound.R` | real full model |
| S16 | `prior_sensitivity_check` | `supplementary/real/prior-sensitivity.R` | real full model |
| Table S1 | `loo_comparison_cases` | `supplementary/real/loo-comparison.R` (standalone generated quantities) | real, 4 models |
| Table S2 | `sampler_diagnostics_real` | `supplementary/real/sampler-diagnostics.R` | real, 4 models |

Tables S1 and S2 are written in two versions: all columns, and `*_manuscript.csv` with the
columns shown in the supplementary material.

### Run order

- **Synthetic:** run `main/synthetic-validation-het10.R` first. It writes the het10 metrics
  (`output/tables/het-validation/`) that S2, S7 and S9–S11 reuse.
- **Real data:** run `main/real-data-posteriors.R` first. It builds `output/cache/real_posteriors.rds`,
  which `main/real-data-figures.R`, S12 and S13 read. Figures that use reported incidence
  (Fig 3, 8 and S13) also need the case data, which are not public.

## Conventions and assumptions

- **Intervals.** All credible intervals are 90% (5th and 95th percentiles). Observed
  seroprevalence is shown with 95% Wilson binomial intervals.
- **FOI.** `lam_t` is the per-serotype FOI; total FOI is `4 × lam_t`.
- **Historical FOI.** Each district has its own history: the recent decade
  (`lam_H_recent[d, 1:10]`) and the distant past (`lam_H_constant_d[d]`). Seroprevalence and
  immunity reconstructions use `lam_H_constant_d[d]`, not the national `lam_H_constant`.
- **Seroprevalence.** `1 − exp(−4 × cumulative FOI)`.
- **Survey timing.** A survey in year Y measures exposure through the end of Y − 1: an
  individual of age A has exposure years Y − A, …, Y − 1, with the birth year counted as a full
  year of exposure. Surveys are dated at the end of their fieldwork year, so the 2014 national
  survey (October–November 2014) has survey year 2015 and "end of year Y" corresponds to survey
  year Y + 1. Held-out surveys: Kota Yogyakarta 2016, 2019 and 2024; Kota Denpasar (fieldwork
  July 2020 – June 2021, survey year 2021, labelled "2020").
- **Policy target.** Seroprevalence at age 9 at the end of 2024 (exposure 2016–2024, entirely
  within the surveillance period). In the synthetic Fig 2A, each year on the x-axis is the end of
  that data year.
- **Incidence.** Any recomputation of infections uses the model's exact per-year step,
  `S × (1 − e^{−4λ})` and `M × (1 − e^{−3λ})`.
- **Prioritisation (Fig 8, S13).** Model-based priority districts are compared with the same
  number (K) of districts ranked highest by mean reported incidence. Agreement is reported against
  the overlap expected by chance (K / 128) and with Spearman's rank correlation.
- **Model labels.** Full model (covariates + serosurvey), No covariates, No seroprevalence, Case
  data only.
- **Provinces** are always ordered west to east: Banten, Jakarta, West Java, Central Java,
  Yogyakarta, East Java, Bali.
