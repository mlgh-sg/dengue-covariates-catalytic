#==============================================================================
# SYNTHETIC DATA VALIDATION ANALYSIS
# Parameter Recovery for FOI, Reporting Rate, Seroprevalence, and Covariates
#==============================================================================
#
# This script performs comprehensive validation of the hierarchical catalytic
# model using synthetic data with known true parameters.
#
# Outputs:
#   - Main text figure: Parameter recovery summary across scenarios
#   - Supplementary figures: Detailed breakdown by parameter and scenario
#   - Summary tables: Validation metrics
#
#==============================================================================

#==============================================================================
# 0. SETUP
#==============================================================================

library(tidyverse)
library(posterior)
library(patchwork)
library(cowplot)  # for get_legend()
library(LaplacesDemon)  # for invlogit

source("script/00-functions.R")

# Define scenario labels for consistent ordering
scenario_levels <- c("S1", "S1-nc", "S2", "S2-nc", "S3", "S3-nc", "S4", "S4-nc")
scenario_labels <- c(
  "S1" = "S1\n(5×9 age groups)",
  "S1-nc" = "S1-nc",
  "S2" = "S2\n(5×4 age groups)",
  "S2-nc" = "S2-nc",
  "S3" = "S3\n(2×9 + 3×4)",
  "S3-nc" = "S3-nc",
  "S4" = "S4\n(mixed + aggregate)",
  "S4-nc" = "S4-nc"
)

# Years
years_data <- 2016:2024
years_recent <- 2015:2006
years_constant <- 2005:1936

# Province labels for by-province analysis
province_labels <- c(
  "1" = "Province 1",
  "2" = "Province 2",
  "3" = "Province 3",
  "4" = "Province 4",
  "5" = "Province 5"
)

#==============================================================================
# 1. LOAD DATA
#==============================================================================

cat("Loading data...\n")

# True parameters from synthetic data generation
synthetic_data_complete <- readRDS("output/synthetic_dengue_data_all_scenarios.rds")

# Stan data for each scenario
stan_data <- list(
  S1 = readRDS("data/stan/synthetic/stan_data_scenario_1.rds"),
  S2 = readRDS("data/stan/synthetic/stan_data_scenario_2.rds"),
  S3 = readRDS("data/stan/synthetic/stan_data_scenario_3.rds"),
  S4 = readRDS("data/stan/synthetic/stan_data_scenario_4.rds"),
  `S1-nc` = readRDS("data/stan/synthetic/stan_data_scenario_1_nocovariates.rds"),
  `S2-nc` = readRDS("data/stan/synthetic/stan_data_scenario_2_nocovariates.rds"),
  `S3-nc` = readRDS("data/stan/synthetic/stan_data_scenario_3_nocovariates.rds"),

  `S4-nc` = readRDS("data/stan/synthetic/stan_data_scenario_4_nocovariates.rds")
)

# Model fits
fits <- list(
  S1 = readRDS("output/fits/synthetic/fit_proper_scenario_1.rds"),
  S2 = readRDS("output/fits/synthetic/fit_proper_scenario_2.rds"),
  S3 = readRDS("output/fits/synthetic/fit_proper_scenario_3.rds"),
  S4 = readRDS("output/fits/synthetic/fit_proper_scenario_4.rds"),
  `S1-nc` = readRDS("output/fits/synthetic/fit_proper_scenario_1_nocovariates.rds"),
  `S2-nc` = readRDS("output/fits/synthetic/fit_proper_scenario_2_nocovariates.rds"),
  `S3-nc` = readRDS("output/fits/synthetic/fit_proper_scenario_3_nocovariates.rds"),
  `S4-nc` = readRDS("output/fits/synthetic/fit_proper_scenario_4_nocovariates.rds")
)

cat("Data loaded successfully.\n")

#==============================================================================
# 2. FOI VALIDATION
#==============================================================================

cat("Calculating FOI validation metrics...\n")

#' Extract FOI posteriors and calculate validation metrics
#' @param fit Model fit object
#' @param scenario_name Name of the scenario
#' @return Tibble with FOI validation metrics
calculate_foi_metrics <- function(fit, scenario_name) {

  # Extract posterior summaries for lam_t
  foi_posterior <- fit$summary %>%
    filter(grepl("^lam_t\\[", variable)) %>%
    mutate(
      indices = str_extract(variable, "\\[.*\\]"),
      indices = str_remove_all(indices, "[\\[\\]]")
    ) %>%
    separate(indices, into = c("district_id", "year_idx"), sep = ",", convert = TRUE) %>%
    select(district_id, year_idx, median, q5, q95)

  # Join with true values (including province_id)
  foi_validation <- foi_posterior %>%
    left_join(
      synthetic_data_complete$true_params$district_foi %>%
        select(district_id, province_id, year_idx, true_foi = lam_t),
      by = c("district_id", "year_idx")
    ) %>%
    mutate(
      scenario = scenario_name,
      bias = median - true_foi,
      relative_bias = bias / true_foi,
      squared_error = bias^2,
      in_ci = (q5 <= true_foi) & (true_foi <= q95)
    )

  return(foi_validation)
}

# Calculate for all scenarios
foi_validation_all <- map2_dfr(
  fits, names(fits),
  calculate_foi_metrics
) %>%
  mutate(scenario = factor(scenario, levels = scenario_levels))

# Summary metrics by scenario
foi_summary <- foi_validation_all %>%
  group_by(scenario) %>%
  summarise(
    n = n(),
    mean_bias = mean(bias),
    median_bias = median(bias),
    rmse = sqrt(mean(squared_error)),
    mae = mean(abs(bias)),
    coverage = mean(in_ci) * 100,
    .groups = "drop"
  )

# Summary metrics by scenario AND province
foi_summary_by_province <- foi_validation_all %>%
  group_by(scenario, province_id) %>%
  summarise(
    n = n(),
    mean_bias = mean(bias),
    median_bias = median(bias),
    rmse = sqrt(mean(squared_error)),
    mae = mean(abs(bias)),
    coverage = mean(in_ci) * 100,
    .groups = "drop"
  ) %>%
  mutate(province_label = province_labels[as.character(province_id)])

cat("FOI validation complete.\n")

#==============================================================================
# 3. REPORTING RATE VALIDATION
#==============================================================================

cat("Calculating reporting rate validation metrics...\n")

#' Extract rho posteriors and calculate validation metrics
calculate_rho_metrics <- function(fit, scenario_name) {

  # Extract posterior summaries for rho
  rho_posterior <- fit$summary %>%
    filter(grepl("^rho\\[", variable)) %>%
    mutate(
      district_id = as.integer(str_extract(variable, "\\d+"))
    ) %>%
    select(district_id, median, q5, q95)

  # Join with true values (including province_id)
  rho_validation <- rho_posterior %>%
    left_join(
      synthetic_data_complete$true_params$reporting_params %>%
        select(district_id, province_id, true_rho = rho),
      by = "district_id"
    ) %>%
    mutate(
      scenario = scenario_name,
      bias = median - true_rho,
      relative_bias = bias / true_rho,
      squared_error = bias^2,
      relative_squared_error = (bias / true_rho)^2,
      in_ci = (q5 <= true_rho) & (true_rho <= q95)
    )

  return(rho_validation)
}

# Calculate for all scenarios
rho_validation_all <- map2_dfr(
  fits, names(fits),
  calculate_rho_metrics
) %>%
  mutate(scenario = factor(scenario, levels = scenario_levels))

# Summary metrics by scenario
rho_summary <- rho_validation_all %>%
  group_by(scenario) %>%
  summarise(
    n = n(),
    mean_bias = mean(bias),
    median_bias = median(bias),
    mean_relative_bias = mean(relative_bias),
    median_relative_bias = median(relative_bias),
    rmse = sqrt(mean(squared_error)),
    relative_rmse = sqrt(mean(relative_squared_error)),
    mae = mean(abs(bias)),
    mape = mean(abs(relative_bias)) * 100,  # Mean Absolute Percentage Error
    coverage = mean(in_ci) * 100,
    .groups = "drop"
  )

# Summary metrics by scenario AND province
rho_summary_by_province <- rho_validation_all %>%
  group_by(scenario, province_id) %>%
  summarise(
    n = n(),
    mean_bias = mean(bias),
    median_bias = median(bias),
    mean_relative_bias = mean(relative_bias),
    rmse = sqrt(mean(squared_error)),
    relative_rmse = sqrt(mean(relative_squared_error)),
    mae = mean(abs(bias)),
    mape = mean(abs(relative_bias)) * 100,
    coverage = mean(in_ci) * 100,
    .groups = "drop"
  ) %>%
  mutate(province_label = province_labels[as.character(province_id)])

cat("Reporting rate validation complete.\n")

#==============================================================================
# 4. SEROPREVALENCE VALIDATION (AGES 1-15)
#==============================================================================

cat("Calculating seroprevalence validation metrics for ages 1-15...\n")

#' Calculate seroprevalence at a given age from FOI posteriors
#' Uses the catalytic model: seroprev = 1 - exp(-4 * cumulative_foi)
#' @param fit Model fit object
#' @param stan_data_scenario Stan data for the scenario
#' @param scenario_name Name of the scenario
#' @param target_age Age for which to calculate seroprevalence (default 9)
#' @return Tibble with seroprevalence validation metrics
calculate_seroprev_by_age <- function(fit, stan_data_scenario, scenario_name, target_age = 9) {

  nD_total <- stan_data_scenario$nD_total
  nT_total <- stan_data_scenario$nT_total

  # Get posterior draws
  draws <- fit$draws
  n_draws <- ndraws(draws)

  # Sample subset of draws for efficiency
  sample_idx <- sample(1:n_draws, min(500, n_draws))

  results_list <- list()

  for (d in 1:nD_total) {
    for (t in 1:nT_total) {
      current_year <- years_data[t]
      birth_year <- current_year - target_age

      # Collect FOI samples from birth to current year
      foi_samples <- matrix(0, nrow = length(sample_idx), ncol = target_age)

      for (age in 1:target_age) {
        exposure_year <- current_year - target_age + age

        if (exposure_year >= 2016 && exposure_year <= 2024) {
          year_idx <- exposure_year - 2015
          param_name <- paste0("lam_t[", d, ",", year_idx, "]")
          foi_samples[, age] <- as.vector(draws[, , param_name])[sample_idx]
        } else if (exposure_year >= 2006 && exposure_year <= 2015) {
          recent_idx <- 2016 - exposure_year
          param_name <- paste0("lam_H_recent[", d, ",", recent_idx, "]")
          foi_samples[, age] <- as.vector(draws[, , param_name])[sample_idx]
        } else {
          foi_samples[, age] <- as.vector(draws[, , "lam_H_constant"])[sample_idx]
        }
      }

      cumulative_foi <- rowSums(foi_samples)
      seroprev_samples <- 1 - exp(-4 * cumulative_foi)

      results_list[[paste(d, t, sep = "_")]] <- tibble(
        district_id = d,
        year = current_year,
        age = target_age,
        seroprev_median = median(seroprev_samples),
        seroprev_q5 = quantile(seroprev_samples, 0.05),
        seroprev_q95 = quantile(seroprev_samples, 0.95),
        scenario = scenario_name
      )
    }
  }

  bind_rows(results_list)
}

#' Calculate true seroprevalence at a given age from true FOI
#' @param target_age Age for which to calculate seroprevalence
#' @return Tibble with true seroprevalence values
calculate_true_seroprev_by_age <- function(target_age = 9) {
  true_foi <- synthetic_data_complete$true_params$district_foi
  historical_foi <- synthetic_data_complete$true_params$historical_foi

  results_list <- list()

  for (d in unique(true_foi$district_id)) {
    district_foi <- true_foi %>% filter(district_id == d)
    district_hist_foi <- historical_foi %>% filter(district_id == d)
    province_id <- district_foi$province_id[1]

    for (t in 1:9) {
      current_year <- years_data[t]
      birth_year <- current_year - target_age

      cumulative_foi <- 0
      for (age in 1:target_age) {
        exposure_year <- birth_year + age

        if (exposure_year >= 2016 && exposure_year <= 2024) {
          # Use surveillance period FOI (lam_t)
          foi_year <- district_foi %>%
            filter(year == exposure_year) %>%
            pull(lam_t)
          if (length(foi_year) > 0) cumulative_foi <- cumulative_foi + foi_year
        } else if (exposure_year >= 1956 && exposure_year <= 2015) {
          # Use historical FOI (lam_H) - covers both recent (1986-2015) and constant (1956-1985)
          # The historical_foi tibble contains all years 1956-2015 with lam_H values
          foi_year <- district_hist_foi %>%
            filter(year_hist == exposure_year) %>%
            pull(lam_H)
          if (length(foi_year) > 0) cumulative_foi <- cumulative_foi + foi_year
        } else {
          # For years before 1956 (before historical FOI coverage):
          # Assume no transmission (FOI = 0), so cumulative_foi + 0 = cumulative_foi
          # No action needed - FOI contribution is 0
        }
      }

      true_seroprev <- 1 - exp(-4 * cumulative_foi)

      results_list[[paste(d, t, target_age, sep = "_")]] <- tibble(
        district_id = d,
        province_id = province_id,
        year = current_year,
        age = target_age,
        true_seroprev = true_seroprev
      )
    }
  }

  bind_rows(results_list)
}

# Calculate for all scenarios and ages 1-15
cat("  Calculating posterior seroprevalence for ages 1-15 (this may take several minutes)...\n")

ages_to_calculate <- 1:15
seroprev_validation_list <- list()

for (scenario in names(fits)) {
  cat(paste0("    Processing ", scenario, "...\n"))
  stan_data_key <- gsub("-nc", "", scenario)

  scenario_results <- list()
  for (target_age in ages_to_calculate) {
    scenario_results[[as.character(target_age)]] <- calculate_seroprev_by_age(
      fits[[scenario]],
      stan_data[[stan_data_key]],
      scenario,
      target_age
    )
  }
  seroprev_validation_list[[scenario]] <- bind_rows(scenario_results)
}

seroprev_estimated_all_ages <- bind_rows(seroprev_validation_list)

# Calculate true seroprevalence for ages 1-15
cat("  Calculating true seroprevalence for ages 1-15...\n")
seroprev_true_all_ages <- map_dfr(ages_to_calculate, calculate_true_seroprev_by_age)

# Join and calculate metrics
seroprev_validation_all_ages <- seroprev_estimated_all_ages %>%
  left_join(seroprev_true_all_ages, by = c("district_id", "year", "age")) %>%
  mutate(
    scenario = factor(scenario, levels = scenario_levels),
    bias = seroprev_median - true_seroprev,
    squared_error = bias^2,
    in_ci = (seroprev_q5 <= true_seroprev) & (true_seroprev <= seroprev_q95)
  )

# Keep age 9 for backward compatibility
seroprev_validation_all <- seroprev_validation_all_ages %>%
  filter(age == 9)

# Summary by scenario, year, and age
seroprev_summary_by_year_age <- seroprev_validation_all_ages %>%
  group_by(scenario, year, age) %>%
  summarise(
    n = n(),
    mean_bias = mean(bias),
    rmse = sqrt(mean(squared_error)),
    coverage = mean(in_ci) * 100,
    .groups = "drop"
  )

# Summary by scenario and age (all years)
seroprev_summary_by_age <- seroprev_validation_all_ages %>%
  group_by(scenario, age) %>%
  summarise(
    n = n(),
    mean_bias = mean(bias),
    rmse = sqrt(mean(squared_error)),
    coverage = mean(in_ci) * 100,
    .groups = "drop"
  )

# Summary by scenario (age 9 only, all years) - backward compatible
seroprev_summary_by_year <- seroprev_validation_all %>%
  group_by(scenario, year) %>%
  summarise(
    n = n(),
    mean_bias = mean(bias),
    rmse = sqrt(mean(squared_error)),
    coverage = mean(in_ci) * 100,
    .groups = "drop"
  )

# Summary by scenario (age 9, all years)
seroprev_summary <- seroprev_validation_all %>%
  group_by(scenario) %>%
  summarise(
    n = n(),
    mean_bias = mean(bias),
    rmse = sqrt(mean(squared_error)),
    coverage = mean(in_ci) * 100,
    .groups = "drop"
  )

# Summary for 2024 only (age 9)
seroprev_summary_2024 <- seroprev_validation_all %>%
  filter(year == 2024) %>%
  group_by(scenario) %>%
  summarise(
    n = n(),
    mean_bias = mean(bias),
    rmse = sqrt(mean(squared_error)),
    coverage = mean(in_ci) * 100,
    .groups = "drop"
  )

# Summary by scenario, province, and age (for province-level analysis)
seroprev_summary_by_province_age <- seroprev_validation_all_ages %>%
  group_by(scenario, province_id, age) %>%
  summarise(
    n = n(),
    mean_bias = mean(bias),
    rmse = sqrt(mean(squared_error)),
    coverage = mean(in_ci) * 100,
    .groups = "drop"
  ) %>%
  mutate(province_label = province_labels[as.character(province_id)])

# Summary by scenario and province (age 9, 2024)
seroprev_summary_by_province <- seroprev_validation_all %>%
  filter(year == 2024) %>%
  group_by(scenario, province_id) %>%
  summarise(
    n = n(),
    mean_bias = mean(bias),
    rmse = sqrt(mean(squared_error)),
    coverage = mean(in_ci) * 100,
    .groups = "drop"
  ) %>%
  mutate(province_label = province_labels[as.character(province_id)])

cat("Seroprevalence validation complete.\n")

#==============================================================================
# 5. COVARIATE COEFFICIENT VALIDATION
#==============================================================================

cat("Calculating covariate coefficient validation metrics...\n")

# True covariate values
true_covariates <- tibble(
  parameter = c(
    "alpha_X_prov[1]", "alpha_X_prov[2]",
    "alpha_X_dist[1]", "alpha_X_dist[2]", "alpha_X_dist[3]",
    "alpha_surv_prov", "alpha_surv_dist"
  ),
  param_label = c(
    "Rainfall (prov)", "Temperature (prov)",
    "Urbanisation (dist)", "Pop. density (dist)", "Humidity (dist)",
    "Surveillance (prov)", "Surveillance (dist)"
  ),
  true_value = c(
    synthetic_data_complete$true_params$alpha_X_prov[1],
    synthetic_data_complete$true_params$alpha_X_prov[2],
    synthetic_data_complete$true_params$alpha_X_dist[1],
    synthetic_data_complete$true_params$alpha_X_dist[2],
    synthetic_data_complete$true_params$alpha_X_dist[3],
    synthetic_data_complete$true_params$alpha_surv_prov,
    synthetic_data_complete$true_params$alpha_surv_dist
  ),
  type = c("FOI", "FOI", "FOI", "FOI", "FOI", "Reporting", "Reporting")
)

# Extract covariate estimates (only from scenarios with covariates)
covariate_scenarios <- c("S1", "S2", "S3", "S4")

covariate_validation_list <- list()
for (scenario in covariate_scenarios) {
  fit_summary <- fits[[scenario]]$summary

  covariate_estimates <- fit_summary %>%
    filter(variable %in% true_covariates$parameter) %>%
    select(parameter = variable, median, q5, q95) %>%
    left_join(true_covariates, by = "parameter") %>%
    mutate(
      scenario = scenario,
      bias = median - true_value,
      in_ci = (q5 <= true_value) & (true_value <= q95)
    )

  covariate_validation_list[[scenario]] <- covariate_estimates
}

covariate_validation_all <- bind_rows(covariate_validation_list) %>%
  mutate(scenario = factor(scenario, levels = covariate_scenarios))

# Summary
covariate_summary <- covariate_validation_all %>%
  group_by(scenario) %>%
  summarise(
    n_params = n(),
    mean_abs_bias = mean(abs(bias)),
    coverage = mean(in_ci) * 100,
    .groups = "drop"
  )

cat("Covariate validation complete.\n")

#==============================================================================
# 6. MAIN TEXT FIGURES
#==============================================================================
#
# Figure 1: Parameter Recovery & Metrics (4 panels)
# Figure 2: Temporal Convergence & Validation (3 panels)
#
#==============================================================================

#------------------------------------------------------------------------------
# FIGURE 1: PARAMETER RECOVERY & METRICS
#------------------------------------------------------------------------------

cat("Creating Figure 1: Parameter Recovery & Metrics...\n")

# Panel A: FOI scatter (all scenarios, colored by province) WITH CrI error bars
# Create with legend first to extract it
fig1a_foi_scatter_with_legend <- foi_validation_all %>%
  mutate(
    province_label = province_labels[as.character(province_id)],
    scenario_label = factor(scenario, levels = scenario_levels, labels = c(
      "S1\n(5×9 ages)", "S1-nc", "S2\n(5×4 ages)", "S2-nc",
      "S3\n(2×9 + 3×4)", "S3-nc", "S4\n(mixed)", "S4-nc"
    ))
  ) %>%
  ggplot(aes(x = true_foi * 4, y = median * 4, color = province_label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.4) +
  # Add error bars (90% CrI)
  geom_linerange(aes(ymin = q5 * 4, ymax = q95 * 4), alpha = 0.2, linewidth = 0.3) +
  geom_point(alpha = 0.5, size = 0.6) +
  facet_wrap(~scenario_label, nrow = 2, ncol = 4) +
  scale_colour_Publication() +
  theme_Publication(base_size = 7) +
  labs(x = "True FOI", y = "Estimated FOI (posterior median)", color = "Province", tag = "A") +
  theme(
    legend.position = "bottom",
    legend.key.size = unit(0.3, "cm"),
    strip.text = element_text(size = 6)
  ) +
  ylim(0,0.4) + xlim(0,0.4)

# Extract legend
fig1_legend <- get_legend(fig1a_foi_scatter_with_legend)

# Create Panel A without legend
fig1a_foi_scatter <- fig1a_foi_scatter_with_legend +
  theme(legend.position = "none")

# Panel B: Reporting rate scatter (all scenarios, colored by province) WITH CrI error bars - no legend
fig1b_rho_scatter <- rho_validation_all %>%
  mutate(
    province_label = province_labels[as.character(province_id)],
    scenario_label = factor(scenario, levels = scenario_levels, labels = c(
      "S1\n(5×9 ages)", "S1-nc", "S2\n(5×4 ages)", "S2-nc",
      "S3\n(2×9 + 3×4)", "S3-nc", "S4\n(mixed)", "S4-nc"
    ))
  ) %>%
  ggplot(aes(x = true_rho, y = median, color = province_label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.4) +
  # Add error bars (90% CrI)
  geom_linerange(aes(ymin = q5, ymax = q95), alpha = 0.3, linewidth = 0.4) +
  geom_point(alpha = 0.6, size = 1) +
  facet_wrap(~scenario_label, nrow = 2, ncol = 4) +
  scale_colour_Publication() +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent) +
  theme_Publication(base_size = 7) +
  labs(x = "True reporting rate", y = "Estimated reporting rate (posterior median)",
       color = "Province", tag = "B") +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 6)
  ) +
  ylim(0,0.45) + xlim(0,0.45)

# Panel C: RMSE by scenario
rmse_combined <- bind_rows(
  foi_summary %>%
    select(scenario, rmse) %>%
    mutate(parameter = "FOI"),
  rho_summary %>%
    select(scenario, rmse = relative_rmse) %>%
    mutate(parameter = "Reporting rate"),
  seroprev_summary_2024 %>%
    select(scenario, rmse) %>%
    mutate(parameter = "Seroprevalence")
) %>%
  mutate(
    parameter = factor(parameter, levels = c("FOI", "Reporting rate", "Seroprevalence")),
    scenario_group = ifelse(grepl("-nc", scenario), "Without covariates", "With covariates")
  )

fig1c_rmse <- rmse_combined %>%
  ggplot(aes(x = scenario, y = rmse, fill = parameter)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = c("FOI" = "#386cb0", "Reporting rate" = "#fdb462",
                                "Seroprevalence" = "#7fc97f")) +
  theme_Publication(base_size = 8) +
  labs(x = "Scenario", y = "RMSE", fill = NULL, tag = "C") +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, size = 7),
    legend.position = "none"
  ) +
  facet_wrap(.~parameter, scales="free_y")

# Panel D: Coverage by scenario
coverage_combined <- bind_rows(
  foi_summary %>%
    select(scenario, coverage) %>%
    mutate(parameter = "FOI"),
  rho_summary %>%
    select(scenario, coverage) %>%
    mutate(parameter = "Reporting rate"),
  seroprev_summary_2024 %>%
    select(scenario, coverage) %>%
    mutate(parameter = "Seroprevalence")
) %>%
  mutate(
    parameter = factor(parameter, levels = c("FOI", "Reporting rate", "Seroprevalence"))
  )

fig1d_coverage <- coverage_combined %>%
  ggplot(aes(x = scenario, y = coverage, fill = parameter)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 95, linetype = "dashed", color = "red", linewidth = 0.5) +
  scale_fill_manual(values = c("FOI" = "#386cb0", "Reporting rate" = "#fdb462",
                                "Seroprevalence" = "#7fc97f")) +
  theme_Publication(base_size = 8) +
  labs(x = "Scenario", y = "Coverage (%)", fill = NULL, tag = "D") +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, size = 7),
    legend.position = "none"
  ) +
  ylim(0, 100) +
  facet_wrap(.~parameter)

# Combine panels - A and B on top, shared legend below them, then C and D
fig1_top <- (fig1a_foi_scatter | fig1b_rho_scatter)

fig1 <- fig1_top / fig1_legend / (fig1c_rmse | fig1d_coverage) +
  plot_layout(heights = c(1, 0.1, 0.6))

# Save
ggsave("figures/main/fig1_parameter_recovery.pdf", fig1,
       width = 18.4, height = 11, dpi = 300, units = "cm")
ggsave("figures/main/fig1_parameter_recovery.png", fig1,
       width = 18.4, height = 11, dpi = 300, units = "cm")

cat("Figure 1 saved.\n")
cat("  Panel A: FOI parameter recovery (true vs estimated, colored by province)\n")
cat("  Panel B: Reporting rate parameter recovery (colored by province)\n")
cat("  Panel C: RMSE by scenario for all parameters\n")
cat("  Panel D: Coverage by scenario for all parameters\n")

#------------------------------------------------------------------------------
# FIGURE 2: SEROPREVALENCE & COVARIATE VALIDATION
#------------------------------------------------------------------------------

cat("Creating Figure 2: Temporal Convergence & Validation...\n")

# Panel A: Temporal convergence - RMSE over time (shows estimates improve with more data)
# Calculate RMSE for seroprevalence at age 9 for each year
seroprev_rmse_by_year <- seroprev_validation_all %>%
  group_by(scenario, year) %>%
  summarise(
    rmse = sqrt(mean((seroprev_median - true_seroprev)^2)),
    .groups = "drop"
  ) %>%
  mutate(
    scenario_group = ifelse(grepl("-nc", scenario), "Without covariates", "With covariates"),
    scenario_label = case_when(
      scenario == "S1" ~ "S1",
      scenario == "S1-nc" ~ "S1-nc",
      scenario == "S2" ~ "S2",
      scenario == "S2-nc" ~ "S2-nc",
      scenario == "S3" ~ "S3",
      scenario == "S3-nc" ~ "S3-nc",
      scenario == "S4" ~ "S4",
      scenario == "S4-nc" ~ "S4-nc"
    )
  )

fig2a_temporal <- seroprev_rmse_by_year %>%
  ggplot(aes(x = year, y = rmse, color = scenario_label)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.5) +
  scale_colour_Publication() +
  scale_linetype_manual(values = c("With covariates" = "solid", "Without covariates" = "dashed")) +
  scale_x_continuous(breaks = c(2016, 2018, 2020, 2022, 2024)) +
  annotate("rect", xmin = 2020, xmax = 2024, ymin = -Inf, ymax = Inf,
           fill = "gray90", alpha = 0.3) +
  annotate("text", x = 2022, y = max(seroprev_rmse_by_year$rmse) * 0.95,
           label = "Period with more stable estimates", size = 2.5, color = "gray40") +
  theme_Publication(base_size = 8) +
  labs(
    x = "Year",
    y = "RMSE (Seroprevalence, age 9)",
    color = "Scenario",
    linetype = NULL,
    tag = "A"
  ) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.key.size = unit(0.3, "cm")
  )

# Panel B: Validation at key ages WITH CrI error bars (year 2024)
# Focus on ages 5, 9, and 15 to show validation across age spectrum
key_ages <- c(5, 9, 15)

seroprev_key_ages <- seroprev_validation_all_ages %>%
  filter(year == 2024, age %in% key_ages) %>%
  mutate(
    scenario_label = factor(scenario, levels = scenario_levels, labels = c(
      "S1\n(5×9 ages)", "S1-nc", "S2\n(5×4 ages)", "S2-nc",
      "S3\n(2×9 + 3×4)", "S3-nc", "S4\n(mixed)", "S4-nc"
    )),
    age_label = factor(age, levels = key_ages, labels = paste0("Age ", key_ages))
  )

fig2b_seroprev_scatter <- seroprev_key_ages %>%
  ggplot(aes(x = true_seroprev, y = seroprev_median, color = age_label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.4) +
  # Add error bars (90% CrI)
  geom_linerange(aes(ymin = seroprev_q5, ymax = seroprev_q95), alpha = 0.3, linewidth = 0.4) +
  geom_point(alpha = 0.7, size = 1.2) +
  facet_wrap(~scenario_label, nrow = 2, ncol = 4) +
  scale_color_manual(values = c("Age 5" = "#386cb0", "Age 9" = "#fdb462", "Age 15" = "#7fc97f")) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent) +
  theme_Publication(base_size = 7) +
  labs(
    x = "True seroprevalence",
    y = "Estimated seroprevalence (posterior median)",
    color = NULL,
    tag = "B"
  ) +
  theme(
    strip.text = element_text(size = 6),
    legend.position = "bottom",
    legend.key.size = unit(0.3, "cm")
  )

# Panel C: Combined covariate coefficients (FOI + Reporting)
# Prepare data with true values as a separate "scenario"
covariate_combined <- covariate_validation_all %>%
  select(scenario, param_label, type, median, q5, q95, true_value) %>%
  # Add estimated values with error bars
  mutate(estimate_type = "Estimated") %>%
  # Create true value rows
  bind_rows(
    covariate_validation_all %>%
      select(param_label, type, true_value) %>%
      distinct() %>%
      mutate(
        scenario = "True value",
        median = true_value,
        q5 = true_value,
        q95 = true_value,
        estimate_type = "True"
      )
  ) %>%
  mutate(
    scenario = factor(scenario, levels = c("S1", "S2", "S3", "S4", "True value"))
  )

fig2c_covariates <- covariate_combined %>%
  ggplot(aes(x = param_label, y = median, color = scenario, shape = estimate_type)) +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.3) +
  geom_point(position = position_dodge(width = 0.7), size = 2.5) +
  geom_errorbar(aes(ymin = q5, ymax = q95), width = 0.3,
                position = position_dodge(width = 0.7), linewidth = 0.4) +
  facet_wrap(~type, scales = , nrow = 1) +
  scale_color_manual(values = c("S1" = "#386cb0", "S2" = "#fdb462",
                                 "S3" = "#7fc97f", "S4" = "#ef3b2c",
                                 "True value" = "black")) +
  scale_shape_manual(values = c("Estimated" = 16, "True" = 17), guide = "none") +
  theme_Publication(base_size = 8) +
  labs(x = NULL, y = "Coefficient estimate", color = NULL, tag = "C") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    strip.text = element_text(size = 7)
  )

# Combine panels - layout A / B / C
fig2 <- fig2a_temporal / fig2b_seroprev_scatter / fig2c_covariates +
  plot_layout(heights = c(0.8, 1.2, 0.8))

# Save
ggsave("figures/main/fig2_temporal_validation.pdf", fig2,
       width = 18.4, height = 22, dpi = 300, units = "cm")
ggsave("figures/main/fig2_temporal_validation.png", fig2,
       width = 18.4, height = 22, dpi = 300, units = "cm")

cat("Figure 2 saved.\n")
cat("  Panel A: Temporal convergence - RMSE over time (shows estimates improve with more data)\n")
cat("  Panel B: Validation at key ages (5, 9, 15) with 90% CrI error bars (year 2024)\n")
cat("  Panel C: Covariate coefficient recovery (FOI + Reporting, true values as separate group)\n")

#==============================================================================
# 7. SUPPLEMENTARY FIGURES
#==============================================================================

cat("\nCreating supplementary figures...\n")

# Figure S1: FOI scatter plot by scenario (without province coloring)
fig_s1_foi_scatter <- foi_validation_all %>%
  mutate(scenario_short = gsub("-nc", "\n(no cov)", scenario)) %>%
  ggplot(aes(x = true_foi * 4, y = median * 4)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red", linewidth = 0.4) +
  geom_point(alpha = 0.3, size = 0.8, color = "#386cb0") +
  facet_wrap(~scenario, nrow = 2) +
  theme_Publication(base_size = 9) +
  labs(x = "True FOI", y = "Estimated FOI (posterior median)") +
  coord_fixed()

ggsave("figures/supplementary/fig_S1_foi_scatter.pdf", fig_s1_foi_scatter,
       width = 12, height = 6, dpi = 300)

# Figure S2: Reporting rate scatter plot by scenario
fig_s2_rho_scatter <- rho_validation_all %>%
  ggplot(aes(x = true_rho, y = median)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red", linewidth = 0.4) +
  geom_point(alpha = 0.5, size = 1.5, color = "#fdb462") +
  facet_wrap(~scenario, nrow = 2) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent) +
  theme_Publication(base_size = 9) +
  labs(x = "True reporting rate", y = "Estimated reporting rate (posterior median)") +
  coord_fixed()

ggsave("figures/supplementary/fig_S2_rho_scatter.pdf", fig_s2_rho_scatter,
       width = 12, height = 6, dpi = 300)

# Figure S3: Seroprevalence RMSE by year
fig_s3_seroprev_temporal <- seroprev_summary_by_year %>%
  mutate(scenario_group = ifelse(grepl("-nc", scenario), "Without covariates", "With covariates")) %>%
  ggplot(aes(x = year, y = rmse, color = scenario, linetype = scenario_group)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_color_manual(values = rep(c("#386cb0", "#fdb462", "#7fc97f", "#ef3b2c"), 2)) +
  theme_Publication(base_size = 9) +
  labs(x = "Year", y = "RMSE (Seroprevalence, age 9)", color = "Scenario", linetype = NULL)

fig_s3_seroprev_temporal <- seroprev_summary_by_year %>%
  mutate(scenario_group = ifelse(grepl("-nc", scenario), "Without covariates", "With covariates")) %>%
  ggplot(aes(x = year, y = rmse, color = scenario)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_colour_Publication() +
  theme_Publication(base_size = 9) +
  labs(x = "Year", y = "RMSE (Seroprevalence, age 9)", color = "Scenario", linetype = NULL)

ggsave("figures/supplementary/fig_S3_seroprev_temporal.pdf", fig_s3_seroprev_temporal,
       width = 10, height = 6, dpi = 300)

# Figure S4: Reporting rate covariate coefficients (detailed view)
fig_s4_rho_covariates <- covariate_validation_all %>%
  filter(type == "Reporting") %>%
  ggplot(aes(x = param_label, y = median, color = scenario)) +
  geom_hline(aes(yintercept = true_value), linetype = "dashed", color = "gray40", linewidth = 0.4) +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.3) +
  geom_point(position = position_dodge(width = 0.6), size = 2.5) +
  geom_errorbar(aes(ymin = q5, ymax = q95), width = 0.3,
                position = position_dodge(width = 0.6), linewidth = 0.4) +
  scale_color_manual(values = c("#386cb0", "#fdb462", "#7fc97f", "#ef3b2c")) +
  theme_Publication(base_size = 9) +
  labs(x = NULL, y = "Coefficient estimate", color = "Scenario") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("figures/supplementary/fig_S4_rho_covariates.pdf", fig_s4_rho_covariates,
       width = 8, height = 6, dpi = 300)

# Figure S5: Bias distribution
fig_s5_bias_dist <- bind_rows(
  foi_validation_all %>%
    select(scenario, bias) %>%
    mutate(parameter = "FOI"),
  rho_validation_all %>%
    select(scenario, bias = relative_bias) %>%
    mutate(parameter = "Reporting rate (relative)")
) %>%
  ggplot(aes(x = bias, fill = scenario)) +
  geom_histogram(alpha = 0.6, bins = 50, position = "identity") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red", linewidth = 0.4) +
  facet_grid(parameter ~ scenario, scales = "free") +
  scale_fill_Publication() +
  theme_Publication(base_size = 7) +
  labs(x = "Bias", y = "Count") +
  theme(legend.position = "none", strip.text = element_text(size = 6))

ggsave("figures/supplementary/fig_S5_bias_distribution.pdf", fig_s5_bias_dist,
       width = 14, height = 6, dpi = 300)

cat("Supplementary figures saved.\n")

#==============================================================================
# 7B. BY-PROVINCE ANALYSIS FIGURES
#==============================================================================

cat("Creating by-province analysis figures...\n")

# Figure S6: FOI RMSE by province
fig_s6_foi_by_province <- foi_summary_by_province %>%
  mutate(scenario_group = ifelse(grepl("-nc", scenario), "Without covariates", "With covariates")) %>%
  ggplot(aes(x = province_label, y = rmse, fill = scenario_group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~scenario, nrow = 2, labeller = labeller(scenario = scenario_labels)) +
  scale_fill_manual(values = c("With covariates" = "#386cb0", "Without covariates" = "#fdb462")) +
  theme_Publication(base_size = 8) +
  labs(x = "Province", y = "RMSE (FOI)", fill = NULL) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = "bottom",
    strip.text = element_text(size = 7)
  )

ggsave("figures/supplementary/fig_S6_foi_by_province.pdf", fig_s6_foi_by_province,
       width = 12, height = 8, dpi = 300)

# Figure S7: FOI coverage by province
fig_s7_foi_coverage_by_province <- foi_summary_by_province %>%
  ggplot(aes(x = province_label, y = coverage, fill = scenario)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 95, linetype = "dashed", color = "red", linewidth = 0.5) +
  facet_wrap(~scenario, nrow = 2) +
  scale_fill_Publication() +
  theme_Publication(base_size = 8) +
  labs(x = "Province", y = "Coverage (%)", fill = "Scenario") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = "none",
    strip.text = element_text(size = 7)
  ) +
  ylim(0, 100)

ggsave("figures/supplementary/fig_S7_foi_coverage_by_province.pdf", fig_s7_foi_coverage_by_province,
       width = 12, height = 8, dpi = 300)

# Figure S8: Reporting rate RMSE by province
fig_s8_rho_by_province <- rho_summary_by_province %>%
  mutate(scenario_group = ifelse(grepl("-nc", scenario), "Without covariates", "With covariates")) %>%
  ggplot(aes(x = province_label, y = relative_rmse, fill = scenario_group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~scenario, nrow = 2, labeller = labeller(scenario = scenario_labels)) +
  scale_fill_manual(values = c("With covariates" = "#386cb0", "Without covariates" = "#fdb462")) +
  theme_Publication(base_size = 8) +
  labs(x = "Province", y = "Relative RMSE (Reporting rate)", fill = NULL) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = "bottom",
    strip.text = element_text(size = 7)
  )

ggsave("figures/supplementary/fig_S8_rho_by_province.pdf", fig_s8_rho_by_province,
       width = 12, height = 8, dpi = 300)

# Figure S9: Reporting rate coverage by province
fig_s9_rho_coverage_by_province <- rho_summary_by_province %>%
  ggplot(aes(x = province_label, y = coverage, fill = scenario)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 95, linetype = "dashed", color = "red", linewidth = 0.5) +
  facet_wrap(~scenario, nrow = 2) +
  scale_fill_Publication() +
  theme_Publication(base_size = 8) +
  labs(x = "Province", y = "Coverage (%)", fill = "Scenario") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = "none",
    strip.text = element_text(size = 7)
  ) +
  ylim(0, 100)

ggsave("figures/supplementary/fig_S9_rho_coverage_by_province.pdf", fig_s9_rho_coverage_by_province,
       width = 12, height = 8, dpi = 300)

# Figure S10: Combined province summary (RMSE for FOI, rho, seroprevalence)
province_metrics_combined <- bind_rows(
  foi_summary_by_province %>%
    select(scenario, province_id, province_label, rmse) %>%
    mutate(parameter = "FOI"),
  rho_summary_by_province %>%
    select(scenario, province_id, province_label, rmse = relative_rmse) %>%
    mutate(parameter = "Reporting rate\n(relative)"),
  seroprev_summary_by_province %>%
    select(scenario, province_id, province_label, rmse) %>%
    mutate(parameter = "Seroprevalence\n(age 9, 2024)")
) %>%
  mutate(
    parameter = factor(parameter, levels = c("FOI", "Reporting rate\n(relative)", "Seroprevalence\n(age 9, 2024)")),
    scenario_group = ifelse(grepl("-nc", scenario), "Without covariates", "With covariates")
  )

fig_s10_province_summary <- province_metrics_combined %>%
  filter(!grepl("-nc", scenario)) %>%  # Show only with-covariate scenarios for clarity
  ggplot(aes(x = province_label, y = rmse, fill = scenario)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~parameter, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("#386cb0", "#fdb462", "#7fc97f", "#ef3b2c")) +
  theme_Publication(base_size = 8) +
  labs(x = "Province", y = "RMSE", fill = "Scenario") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = "bottom",
    strip.text = element_text(size = 7)
  )

ggsave("figures/supplementary/fig_S10_province_summary.pdf", fig_s10_province_summary,
       width = 14, height = 6, dpi = 300)

cat("By-province figures saved.\n")

#==============================================================================
# 7C. SEROPREVALENCE BY AGE (1-15) FIGURES
#==============================================================================

cat("Creating seroprevalence by age figures...\n")

# Figure S11: Seroprevalence RMSE by age (1-15)
fig_s11_seroprev_by_age_rmse <- seroprev_summary_by_age %>%
  mutate(
    scenario_group = ifelse(grepl("-nc", scenario), "Without covariates", "With covariates"),
    is_age_9 = (age == 9)
  ) %>%
  ggplot(aes(x = age, y = rmse, color = scenario, linetype = scenario_group)) +
  geom_line(linewidth = 0.8) +
  geom_point(aes(size = is_age_9), show.legend = FALSE) +
  scale_size_manual(values = c("TRUE" = 3, "FALSE" = 1.5)) +
  scale_colour_Publication() +
  scale_x_continuous(breaks = 1:15) +
  geom_vline(xintercept = 9, linetype = "dotted", color = "gray50", linewidth = 0.5) +
  annotate("text", x = 9.5, y = max(seroprev_summary_by_age$rmse) * 0.95,
           label = "Age 9", hjust = 0, size = 3, color = "gray40") +
  theme_Publication(base_size = 9) +
  labs(x = "Age (years)", y = "RMSE (Seroprevalence)", color = "Scenario", linetype = NULL) +
  theme(legend.position = "bottom")

fig_s11_seroprev_by_age_rmse <- seroprev_summary_by_age %>%
  mutate(
    scenario_group = ifelse(grepl("-nc", scenario), "Without covariates", "With covariates"),
    is_age_9 = (age == 9)
  ) %>%
  ggplot(aes(x = age, y = rmse, color = scenario)) +
  geom_line(linewidth = 0.8) +
  geom_point(aes(size = is_age_9), show.legend = FALSE) +
  scale_size_manual(values = c("TRUE" = 3, "FALSE" = 1.5)) +
  scale_colour_Publication() +
  scale_x_continuous(breaks = 1:15) +
  geom_vline(xintercept = 9, linetype = "dotted", color = "gray50", linewidth = 0.5) +
  annotate("text", x = 9.5, y = max(seroprev_summary_by_age$rmse) * 0.95,
           label = "Age 9", hjust = 0, size = 3, color = "gray40") +
  theme_Publication(base_size = 9) +
  labs(x = "Age (years)", y = "RMSE (Seroprevalence)", color = "Scenario", linetype = NULL) +
  theme(legend.position = "bottom")

ggsave("figures/supplementary/fig_S11_seroprev_by_age_rmse.pdf", fig_s11_seroprev_by_age_rmse,
       width = 10, height = 6, dpi = 300)

# Figure S12: Seroprevalence coverage by age (1-15)
fig_s12_seroprev_by_age_coverage <- seroprev_summary_by_age %>%
  mutate(
    scenario_group = ifelse(grepl("-nc", scenario), "Without covariates", "With covariates"),
    is_age_9 = (age == 9)
  ) %>%
  ggplot(aes(x = age, y = coverage, color = scenario, linetype = scenario_group)) +
  geom_line(linewidth = 0.8) +
  geom_point(aes(size = is_age_9), show.legend = FALSE) +
  geom_hline(yintercept = 95, linetype = "dashed", color = "red", linewidth = 0.5) +
  scale_size_manual(values = c("TRUE" = 3, "FALSE" = 1.5)) +
  scale_colour_Publication() +
  scale_x_continuous(breaks = 1:15) +
  geom_vline(xintercept = 9, linetype = "dotted", color = "gray50", linewidth = 0.5) +
  annotate("text", x = 9.5, y = 50, label = "Age 9", hjust = 0, size = 3, color = "gray40") +
  theme_Publication(base_size = 9) +
  labs(x = "Age (years)", y = "Coverage (%)", color = "Scenario", linetype = NULL) +
  theme(legend.position = "bottom") +
  ylim(0, 100)

fig_s12_seroprev_by_age_coverage <- seroprev_summary_by_age %>%
  mutate(
    scenario_group = ifelse(grepl("-nc", scenario), "Without covariates", "With covariates"),
    is_age_9 = (age == 9)
  ) %>%
  ggplot(aes(x = age, y = coverage, color = scenario)) +
  geom_line(linewidth = 0.8) +
  geom_point(aes(size = is_age_9), show.legend = FALSE) +
  geom_hline(yintercept = 95, linetype = "dashed", color = "red", linewidth = 0.5) +
  scale_size_manual(values = c("TRUE" = 3, "FALSE" = 1.5)) +
  scale_colour_Publication() +
  scale_x_continuous(breaks = 1:15) +
  geom_vline(xintercept = 9, linetype = "dotted", color = "gray50", linewidth = 0.5) +
  annotate("text", x = 9.5, y = 50, label = "Age 9", hjust = 0, size = 3, color = "gray40") +
  theme_Publication(base_size = 9) +
  labs(x = "Age (years)", y = "Coverage (%)", color = "Scenario", linetype = NULL) +
  theme(legend.position = "bottom") +
  ylim(0, 100)

ggsave("figures/supplementary/fig_S12_seroprev_by_age_coverage.pdf", fig_s12_seroprev_by_age_coverage,
       width = 10, height = 6, dpi = 300)

# Figure S13: Seroprevalence by age faceted by scenario (with covariates only)
fig_s13_seroprev_by_age_scenario <- seroprev_summary_by_age %>%
  filter(!grepl("-nc", scenario)) %>%
  ggplot(aes(x = age, y = rmse, fill = scenario)) +
  geom_col(width = 0.8) +
  geom_vline(xintercept = 9, linetype = "dashed", color = "red", linewidth = 0.5) +
  facet_wrap(~scenario, nrow = 2, labeller = labeller(scenario = scenario_labels)) +
  scale_fill_manual(values = c("#386cb0", "#fdb462", "#7fc97f", "#ef3b2c")) +
  scale_x_continuous(breaks = seq(1, 15, by = 2)) +
  theme_Publication(base_size = 8) +
  labs(x = "Age (years)", y = "RMSE (Seroprevalence)", fill = "Scenario") +
  theme(legend.position = "none", strip.text = element_text(size = 7))

ggsave("figures/supplementary/fig_S13_seroprev_by_age_scenario.pdf", fig_s13_seroprev_by_age_scenario,
       width = 10, height = 6, dpi = 300)

# Figure S14: Seroprevalence by age and province (S1 scenario as example)
fig_s14_seroprev_by_age_province <- seroprev_summary_by_province_age %>%
  filter(scenario == "S1") %>%
  mutate(is_age_9 = (age == 9)) %>%
  ggplot(aes(x = age, y = rmse, color = province_label)) +
  geom_line(linewidth = 0.8) +
  geom_point(aes(size = is_age_9), show.legend = FALSE) +
  scale_size_manual(values = c("TRUE" = 3, "FALSE" = 1.5)) +
  scale_colour_Publication() +
  scale_x_continuous(breaks = 1:15) +
  geom_vline(xintercept = 9, linetype = "dotted", color = "gray50", linewidth = 0.5) +
  theme_Publication(base_size = 9) +
  labs(x = "Age (years)", y = "RMSE (Seroprevalence)", color = "Province") +
  theme(legend.position = "bottom")

ggsave("figures/supplementary/fig_S14_seroprev_by_age_province.pdf", fig_s14_seroprev_by_age_province,
       width = 10, height = 6, dpi = 300)

# Figure S15: Multi-panel: Seroprevalence by age for all scenarios faceted by province
fig_s15_seroprev_age_province_all <- seroprev_summary_by_province_age %>%
  filter(!grepl("-nc", scenario)) %>%
  ggplot(aes(x = age, y = rmse, color = scenario)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1) +
  geom_vline(xintercept = 9, linetype = "dotted", color = "gray50", linewidth = 0.3) +
  facet_wrap(~province_label, nrow = 1) +
  scale_color_manual(values = c("#386cb0", "#fdb462", "#7fc97f", "#ef3b2c")) +
  scale_x_continuous(breaks = c(1, 5, 9, 15)) +
  theme_Publication(base_size = 8) +
  labs(x = "Age (years)", y = "RMSE (Seroprevalence)", color = "Scenario") +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(size = 6),
    strip.text = element_text(size = 7)
  )

ggsave("figures/supplementary/fig_S15_seroprev_age_province_all.pdf", fig_s15_seroprev_age_province_all,
       width = 14, height = 5, dpi = 300)

cat("Seroprevalence by age figures saved.\n")

#==============================================================================
# 8. SUMMARY TABLES
#==============================================================================

cat("Creating summary tables...\n")

# Table 1: Main validation metrics
table_main_metrics <- bind_rows(
  foi_summary %>%
    select(scenario, rmse, coverage) %>%
    mutate(parameter = "FOI", metric_type = "RMSE"),
  rho_summary %>%
    select(scenario, rmse = relative_rmse, coverage) %>%
    mutate(parameter = "Reporting rate", metric_type = "Relative RMSE"),
  seroprev_summary_2024 %>%
    select(scenario, rmse, coverage) %>%
    mutate(parameter = "Seroprevalence (age 9)", metric_type = "RMSE")
) %>%
  select(parameter, scenario, metric_type, rmse, coverage) %>%
  arrange(parameter, scenario)

write_csv(table_main_metrics, "output/tables/table_validation_metrics.csv")

# Table 2: Covariate recovery
table_covariates <- covariate_validation_all %>%
  select(scenario, param_label, true_value, median, q5, q95, bias, in_ci) %>%
  arrange(scenario, param_label)

write_csv(table_covariates, "output/tables/table_covariate_recovery.csv")

# Table 3: Detailed metrics
table_detailed <- bind_rows(
  foi_summary %>% mutate(parameter = "FOI"),
  rho_summary %>% mutate(parameter = "Reporting rate"),
  seroprev_summary %>% mutate(parameter = "Seroprevalence (age 9)")
)

write_csv(table_detailed, "output/tables/table_detailed_validation.csv")

# Table 4: FOI metrics by province
table_foi_by_province <- foi_summary_by_province %>%
  select(scenario, province_id, province_label, n, mean_bias, rmse, mae, coverage) %>%
  arrange(scenario, province_id)

write_csv(table_foi_by_province, "output/tables/table_foi_by_province.csv")

# Table 5: Reporting rate metrics by province
table_rho_by_province <- rho_summary_by_province %>%
  select(scenario, province_id, province_label, n, mean_bias, relative_rmse, mape, coverage) %>%
  arrange(scenario, province_id)

write_csv(table_rho_by_province, "output/tables/table_rho_by_province.csv")

# Table 6: Seroprevalence metrics by age (1-15)
table_seroprev_by_age <- seroprev_summary_by_age %>%
  select(scenario, age, n, mean_bias, rmse, coverage) %>%
  arrange(scenario, age)

write_csv(table_seroprev_by_age, "output/tables/table_seroprev_by_age.csv")

# Table 7: Seroprevalence metrics by province (age 9, 2024)
table_seroprev_by_province <- seroprev_summary_by_province %>%
  select(scenario, province_id, province_label, n, mean_bias, rmse, coverage) %>%
  arrange(scenario, province_id)

write_csv(table_seroprev_by_province, "output/tables/table_seroprev_by_province.csv")

# Table 8: Seroprevalence metrics by province and age
table_seroprev_by_province_age <- seroprev_summary_by_province_age %>%
  select(scenario, province_id, province_label, age, n, mean_bias, rmse, coverage) %>%
  arrange(scenario, province_id, age)

write_csv(table_seroprev_by_province_age, "output/tables/table_seroprev_by_province_age.csv")

cat("Summary tables saved.\n")

#==============================================================================
# 9. PRINT SUMMARY
#==============================================================================

cat("\n")
cat("=================================================================\n")
cat("SYNTHETIC DATA VALIDATION SUMMARY\n")
cat("=================================================================\n")

cat("\nFOI Validation (Overall):\n")
print(foi_summary)

cat("\nFOI Validation by Province (S1 scenario example):\n")
print(foi_summary_by_province %>% filter(scenario == "S1") %>% select(province_label, rmse, coverage))

cat("\nReporting Rate Validation (Overall):\n")
print(rho_summary %>% select(scenario, relative_rmse, mape, coverage))

cat("\nReporting Rate by Province (S1 scenario example):\n")
print(rho_summary_by_province %>% filter(scenario == "S1") %>% select(province_label, relative_rmse, coverage))

cat("\nSeroprevalence (age 9, 2024) Validation:\n")
print(seroprev_summary_2024)

cat("\nSeroprevalence by Age (S1 scenario, with covariates):\n")
print(seroprev_summary_by_age %>% filter(scenario == "S1") %>% select(age, rmse, coverage))

cat("\nSeroprevalence by Province (age 9, 2024, S1 scenario):\n")
print(seroprev_summary_by_province %>% filter(scenario == "S1") %>% select(province_label, rmse, coverage))

cat("\nCovariate Coverage (% containing true value):\n")
print(covariate_summary)

cat("\n=================================================================\n")
cat("Analysis complete.\n")
cat("\nOutputs saved:\n")
cat("  - Main figures:\n")
cat("    * Figure 6: figures/main/fig6_parameter_recovery.pdf\n")
cat("      - FOI & Rho scatter with 90% CrI error bars + metrics\n")
cat("    * Figure 7: figures/main/fig7_temporal_validation.pdf\n")
cat("      - Temporal convergence + validation at key ages + covariate recovery\n")
cat("  - Supplementary figures: figures/supplementary/fig_S1-S15_*.pdf\n")
cat("  - Validation tables: output/tables/table_*.csv\n")
cat("\nKey improvements:\n")
cat("  - Figure 6A & 6B now show uncertainty (90% CrI) for each estimate\n")
cat("  - Figure 7A shows estimates improve and stabilize over time\n")
cat("  - Figure 7B validates at ages 5, 9, 15 with credible intervals\n")
cat("=================================================================\n")

#==============================================================================
# SAVE SUMMARIES FOR 3-WAY COMPARISON FIGURE
#==============================================================================

saveRDS(list(
  sero_condition        = "No seroprevalence",
  foi_summary           = foi_summary %>% select(scenario, rmse, coverage),
  rho_summary           = rho_summary %>% select(scenario, rmse = relative_rmse, coverage),
  seroprev_summary_2024 = seroprev_summary_2024 %>% select(scenario, rmse, coverage),
  seroprev_rmse_by_year = seroprev_rmse_by_year
), "output/validation_summaries_nosero.rds")

cat("Summaries saved to output/validation_summaries_nosero.rds\n")
