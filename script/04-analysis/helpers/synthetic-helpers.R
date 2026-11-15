#==============================================================================
# SYNTHETIC VALIDATION — shared loading and metric functions
#==============================================================================
#
# Figures are drawn inline in each analysis script (no plotting helpers).
#
# Every function takes the heterogeneity level as an argument ("10", "25",
# "50", "90"; "het10" etc. also accepted), so one script serves all levels.
#
# Fit / data layout (written by script/03-model-run/run-het-parallel.R):
#   output/fits/synthetic/heterogeneity_XX/fit_scenario_<S>.rds              base (S = 1..4, 1_nocovariates ..)
#   output/fits/synthetic/heterogeneity_XX/fit_scenario_<N>_somecovariates.rds
#   output/fits/synthetic/heterogeneity_XX/with_sero/fit_scenario_<S>_sero20YY.rds
#   output/fits/synthetic/heterogeneity_XX/noise/fit_scenario_<N>_noise[_sero20YY].rds
#   data/stan/synthetic/heterogeneity_XX/...  same layout with stan_data_scenario_*
#   output/synthetic_dengue_data_all_scenarios_hetXX.rds  -> $true_params (truth)
#
# Provides:
#   het_id(), het_jobs(), load_het_truth(), load_het_runs()
#   calculate_foi_metrics(), calculate_rho_metrics()
#   calculate_seroprev_est(), calculate_seroprev_true()
#   true_covariate_table(), calculate_covariate_metrics()
#   compute_synthetic_validation()  — all Fig 1–2 metrics for one het level + variant
#
#==============================================================================

library(tidyverse)
library(posterior)

source("script/00-functions.R")
source("script/04-analysis/helpers/sero-history.R")

YEARS_DATA <- 2016:2024

# Seroprevalence timing (see helpers/sero-history.R): the `year`
# column of the seroprevalence tables means the END of that data year, i.e. survey year
# year + 1 under the start-of-year convention (age 9 at the end of 2024: exposure
# 2016-2024).

PROVINCE_LABELS <- setNames(paste("Province", 1:5), as.character(1:5))

#------------------------------------------------------------------------------
# PATHS AND LOADING
#------------------------------------------------------------------------------

#' Normalise a heterogeneity level to its two-digit id
#'
#' @param het "10", "het10", 10, ...
#' @return Character, e.g. "10"
het_id <- function(het) {
  id <- sub("^het", "", as.character(het))
  stopifnot(id %in% c("10", "25", "50", "90"))
  id
}

#' Table of fits for one heterogeneity level and one variant
#'
#' @param het     Heterogeneity level
#' @param variant "base" | "sero2014" | "sero2019" | "noise" | "somecov"
#' @return Tibble: scenario (label), scenario_num, covariates (full/none/noise/some),
#'         sero (none/2014/2019), data_path, fit_path
het_jobs <- function(het, variant = c("base", "sero2014", "sero2019", "noise", "somecov")) {
  variant  <- match.arg(variant)
  id       <- het_id(het)
  data_dir <- file.path("data/stan/synthetic",   paste0("heterogeneity_", id))
  fit_dir  <- file.path("output/fits/synthetic", paste0("heterogeneity_", id))

  n <- 1:4
  jobs <- switch(variant,
    base = tibble(
      scenario_num = rep(n, each = 2),
      covariates   = rep(c("full", "none"), 4),
      sero         = "none",
      stem         = paste0(scenario_num, ifelse(covariates == "none", "_nocovariates", "")),
      sub          = ""
    ),
    sero2014 = , sero2019 = tibble(
      scenario_num = rep(n, each = 2),
      covariates   = rep(c("full", "none"), 4),
      sero         = sub("sero", "", variant),
      stem         = paste0(scenario_num, ifelse(covariates == "none", "_nocovariates", ""),
                            "_", variant),
      sub          = "with_sero"
    ),
    noise = tibble(
      scenario_num = rep(n, each = 3),
      covariates   = "noise",
      sero         = rep(c("none", "2014", "2019"), 4),
      stem         = paste0(scenario_num, "_noise",
                            ifelse(sero == "none", "", paste0("_sero", sero))),
      sub          = "noise"
    ),
    somecov = tibble(
      scenario_num = n,
      covariates   = "some",
      sero         = "none",
      stem         = paste0(scenario_num, "_somecovariates"),
      sub          = ""
    )
  )

  jobs %>%
    mutate(
      scenario  = paste0("S", scenario_num,
                         case_when(covariates == "none"  ~ "-nc",
                                   covariates == "some"  ~ "-some",
                                   covariates == "noise" ~ "-noise",
                                   TRUE ~ ""),
                         ifelse(variant == "noise" & sero != "none", paste0("-sero", sero), "")),
      data_path = file.path(data_dir, sub, paste0("stan_data_scenario_", stem, ".rds")),
      fit_path  = file.path(fit_dir,  sub, paste0("fit_scenario_",       stem, ".rds"))
    ) %>%
    select(scenario, scenario_num, covariates, sero, data_path, fit_path)
}

#' Load the true parameters for one heterogeneity level
#'
#' @param het Heterogeneity level
#' @return The $true_params list of the synthetic data object
load_het_truth <- function(het) {
  readRDS(sprintf("output/synthetic_dengue_data_all_scenarios_het%s.rds", het_id(het)))$true_params
}

#' Load the fits and Stan data for one heterogeneity level and variant
#'
#' Missing fit files are skipped with a warning, so partial batches can be inspected.
#'
#' @param het     Heterogeneity level
#' @param variant See het_jobs()
#' @return List: jobs (tibble of loaded runs), fits (named list), stan_data (named list)
load_het_runs <- function(het, variant = "base") {
  jobs    <- het_jobs(het, variant)
  missing <- !file.exists(jobs$fit_path)
  if (any(missing)) {
    warning("het", het_id(het), " ", variant, ": missing fits skipped: ",
            paste(basename(jobs$fit_path[missing]), collapse = ", "))
  }
  jobs <- jobs[!missing, ]
  if (nrow(jobs) == 0) stop("No fits found for het", het_id(het), " ", variant)

  list(
    jobs      = jobs,
    fits      = setNames(lapply(jobs$fit_path,  readRDS), jobs$scenario),
    stan_data = setNames(lapply(jobs$data_path, readRDS), jobs$scenario)
  )
}

#------------------------------------------------------------------------------
# FOI AND REPORTING RATE METRICS
#------------------------------------------------------------------------------

#' District-year FOI recovery (posterior median and 90% CrI vs truth)
#'
#' @param fit           Fit object (list with $summary)
#' @param scenario_name Scenario label
#' @param tp            True parameters (load_het_truth())
#' @return Tibble per district-year with bias, squared_error, in_ci
calculate_foi_metrics <- function(fit, scenario_name, tp) {
  fit$summary %>%
    filter(grepl("^lam_t\\[", variable)) %>%
    mutate(indices = str_remove_all(str_extract(variable, "\\[.*\\]"), "[\\[\\]]")) %>%
    separate(indices, into = c("district_id", "year_idx"), sep = ",", convert = TRUE) %>%
    select(district_id, year_idx, median, q5, q95) %>%
    left_join(
      tp$district_foi %>% select(district_id, province_id, year_idx, true_foi = lam_t),
      by = c("district_id", "year_idx")
    ) %>%
    mutate(
      scenario      = scenario_name,
      bias          = median - true_foi,
      squared_error = bias^2,
      in_ci         = q5 <= true_foi & true_foi <= q95
    )
}

#' District reporting-rate recovery (posterior median and 90% CrI vs truth)
#'
#' @inheritParams calculate_foi_metrics
#' @return Tibble per district with bias, squared and relative squared error, in_ci
calculate_rho_metrics <- function(fit, scenario_name, tp) {
  fit$summary %>%
    filter(grepl("^rho\\[", variable)) %>%
    mutate(district_id = as.integer(str_extract(variable, "\\d+"))) %>%
    select(district_id, median, q5, q95) %>%
    left_join(
      tp$reporting_params %>% select(district_id, province_id, true_rho = rho),
      by = "district_id"
    ) %>%
    mutate(
      scenario               = scenario_name,
      bias                   = median - true_rho,
      squared_error          = bias^2,
      relative_squared_error = (bias / true_rho)^2,
      in_ci                  = q5 <= true_rho & true_rho <= q95
    )
}

#------------------------------------------------------------------------------
# SEROPREVALENCE
#------------------------------------------------------------------------------

#' Estimated seroprevalence by district, year and age (all draws)
#'
#' @param fit           Fit object (list with $draws)
#' @param stan_data     Stan data list of the fit (for nD_total)
#' @param scenario_name Scenario label
#' @param ages          Ages to compute (default c(5, 9, 15))
#' @param years         End-of-year target years (default 2016:2024)
#' @return Tibble: district_id, year, age, seroprev_median, seroprev_q5, seroprev_q95, scenario
calculate_seroprev_est <- function(fit, stan_data, scenario_name, ages = c(5, 9, 15),
                                   years = YEARS_DATA) {
  hist <- extract_foi_history(fit$draws, nD = stan_data$nD_total, years_data = YEARS_DATA)
  grid <- expand_grid(district_id = seq_len(stan_data$nD_total), year = years, age = ages)

  grid %>%
    mutate(s = pmap(list(district_id, year, age), function(d, y, a) {
      summarise_vec(seroprev_draws(hist, d, end_of_year(y), a))
    })) %>%
    unnest(s) %>%
    rename(seroprev_median = median, seroprev_q5 = q5, seroprev_q95 = q95) %>%
    mutate(scenario = scenario_name)
}

#' True seroprevalence by district, year and age (from the generating FOI)
#'
#' @param tp     True parameters (load_het_truth())
#' @param ages   Ages (default c(5, 9, 15))
#' @param years  End-of-year target years (default 2016:2024)
#' @return Tibble: district_id, province_id, year, age, true_seroprev
calculate_seroprev_true <- function(tp, ages = c(5, 9, 15), years = YEARS_DATA) {
  # One FOI lookup table per district-year: surveillance years + generator history
  foi_lookup <- bind_rows(
    tp$district_foi   %>% select(district_id, province_id, year, foi = lam_t),
    tp$historical_foi %>% select(district_id, province_id, year = year_hist, foi = lam_H)
  )

  expand_grid(district_id = unique(tp$district_foi$district_id), year = years, age = ages) %>%
    mutate(true_seroprev = pmap_dbl(list(district_id, year, age), function(d, y, a) {
      yrs <- exposure_years(end_of_year(y), a)
      v   <- foi_lookup$foi[foi_lookup$district_id == d & foi_lookup$year %in% yrs]
      if (length(v) != a) stop("Truth missing exposure years for district ", d, ", year ", y)
      1 - exp(-4 * sum(v))
    })) %>%
    left_join(distinct(tp$district_foi, district_id, province_id), by = "district_id") %>%
    relocate(province_id, .after = district_id)
}

#------------------------------------------------------------------------------
# COVARIATE COEFFICIENTS
#------------------------------------------------------------------------------

#' True covariate coefficients with display labels
#'
#' @param tp True parameters (load_het_truth())
#' @return Tibble: parameter, param_label, true_value, type (FOI / Reporting)
true_covariate_table <- function(tp) {
  tibble(
    parameter   = c("alpha_X_prov[1]", "alpha_X_prov[2]",
                    "alpha_X_dist[1]", "alpha_X_dist[2]", "alpha_X_dist[3]",
                    "alpha_surv_prov", "alpha_surv_dist"),
    param_label = c("Rainfall (prov)", "Temperature (prov)",
                    "Urbanisation (dist)", "Pop. density (dist)", "Humidity (dist)",
                    "Surveillance (prov)", "Surveillance (dist)"),
    true_value  = c(tp$alpha_X_prov[1], tp$alpha_X_prov[2],
                    tp$alpha_X_dist[1], tp$alpha_X_dist[2], tp$alpha_X_dist[3],
                    tp$alpha_surv_prov, tp$alpha_surv_dist),
    type        = c("FOI", "FOI", "FOI", "FOI", "FOI", "Reporting", "Reporting")
  )
}

#' Covariate coefficient recovery for one fit
#'
#' @param fit           Fit object (list with $summary)
#' @param scenario_name Scenario label
#' @param true_cov      Output of true_covariate_table()
#' @return Tibble per coefficient: median, q5, q95, true_value, bias, in_ci
calculate_covariate_metrics <- function(fit, scenario_name, true_cov) {
  fit$summary %>%
    filter(variable %in% true_cov$parameter) %>%
    select(parameter = variable, median, q5, q95) %>%
    left_join(true_cov, by = "parameter") %>%
    mutate(scenario = scenario_name,
           bias     = median - true_value,
           in_ci    = q5 <= true_value & true_value <= q95)
}

#------------------------------------------------------------------------------
# ALL VALIDATION METRICS FOR ONE HET LEVEL AND VARIANT
#------------------------------------------------------------------------------

#' Compute every metric behind the Fig 1–2 style figures for one set of fits
#'
#' Loads the fits of one heterogeneity level and variant, then computes FOI,
#' reporting rate, seroprevalence (ages `sero_ages`, end of 2016–2024, all draws)
#' and covariate coefficient recovery, plus per-scenario summaries.
#'
#' @param het       Heterogeneity level ("10", "25", ...)
#' @param variant   See het_jobs() ("base", "sero2014", "sero2019", ...)
#' @param tp        True parameters (load_het_truth(het))
#' @param sero_ages Ages for the seroprevalence validation (default c(5, 9, 15))
#' @return List: het, variant, scenario_levels, cov_scenarios, foi_val, rho_val,
#'         foi_sum, rho_sum, sero_val_ages, seroprev_sum_2024, cov_val,
#'         true_covariates, validation_summary
compute_synthetic_validation <- function(het, variant, tp, sero_ages = c(5, 9, 15)) {
  runs <- load_het_runs(het, variant)   # S1, S1-nc, ..., S4, S4-nc

  scenario_levels <- runs$jobs$scenario
  cov_scenarios   <- runs$jobs$scenario[runs$jobs$covariates != "none"]
  true_covariates <- true_covariate_table(tp)

  # FOI and reporting rate recovery
  foi_val <- imap_dfr(runs$fits, ~ calculate_foi_metrics(.x, .y, tp)) %>%
    mutate(scenario = factor(scenario, levels = scenario_levels))
  rho_val <- imap_dfr(runs$fits, ~ calculate_rho_metrics(.x, .y, tp)) %>%
    mutate(scenario = factor(scenario, levels = scenario_levels))

  foi_sum <- foi_val %>%
    group_by(scenario) %>%
    summarise(rmse = sqrt(mean(squared_error)), coverage = mean(in_ci) * 100, .groups = "drop")
  rho_sum <- rho_val %>%
    group_by(scenario) %>%
    summarise(relative_rmse = sqrt(mean(relative_squared_error)),
              coverage = mean(in_ci) * 100, .groups = "drop")

  # Seroprevalence recovery (estimate vs truth, 90% CrI)
  sero_val_ages <- imap_dfr(runs$fits, ~ calculate_seroprev_est(.x, runs$stan_data[[.y]], .y,
                                                                ages = sero_ages)) %>%
    left_join(calculate_seroprev_true(tp, ages = sero_ages),
              by = c("district_id", "year", "age")) %>%
    mutate(scenario = factor(scenario, levels = scenario_levels),
           bias     = seroprev_median - true_seroprev,
           in_ci    = seroprev_q5 <= true_seroprev & true_seroprev <= seroprev_q95)

  # Sero9 at the end of 2024 (policy target)
  seroprev_sum_2024 <- sero_val_ages %>%
    filter(age == 9, year == 2024) %>%
    group_by(scenario) %>%
    summarise(rmse = sqrt(mean(bias^2)), coverage = mean(in_ci) * 100, .groups = "drop")

  # Covariate coefficient recovery (fits with covariates only)
  cov_val <- map_dfr(cov_scenarios,
                     ~ calculate_covariate_metrics(runs$fits[[.x]], .x, true_covariates)) %>%
    mutate(scenario = factor(scenario, levels = cov_scenarios))

  # One row per scenario: FOI, rho and sero9 (end of 2024) RMSE and coverage
  validation_summary <- foi_sum %>%
    rename(foi_rmse = rmse, foi_coverage = coverage) %>%
    left_join(rho_sum %>% rename(rho_rel_rmse = relative_rmse, rho_coverage = coverage),
              by = "scenario") %>%
    left_join(seroprev_sum_2024 %>% rename(sero9_rmse = rmse, sero9_coverage = coverage),
              by = "scenario")

  list(het = het, variant = variant, scenario_levels = scenario_levels,
       cov_scenarios = cov_scenarios, foi_val = foi_val, rho_val = rho_val,
       foi_sum = foi_sum, rho_sum = rho_sum, sero_val_ages = sero_val_ages,
       seroprev_sum_2024 = seroprev_sum_2024, cov_val = cov_val,
       true_covariates = true_covariates, validation_summary = validation_summary)
}
