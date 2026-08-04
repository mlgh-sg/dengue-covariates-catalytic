#==============================================================================
# SOMECOVARIATES ROBUSTNESS ANALYSIS — SYNTHETIC DATA
#==============================================================================
#
# Tests model robustness to partial covariate misspecification by comparing
# three covariate levels across all 4 synthetic scenarios:
#
#   Full covariates  (full)   — all covariates from DGP
#   Some covariates  (some)   — subset of DGP covariates (deliberate omission)
#   No covariates    (none)   — no covariates at all
#
# DGP covariates (province): rainfall, temperature_anomaly
# DGP covariates (district): urbanisation, pop_density, humidity
#
# Somecovariates keeps:
#   Province  — rainfall only         (drops: temperature_anomaly)
#   District  — urbanisation, pop_density  (drops: humidity)
#
# THREE ANALYSES:
# ---------------
# B1. Extended RMSE and 90% CrI coverage — full / some / none × S1–S4
# B2. Retained covariate coefficient recovery — do omitted covariates
#     bias the estimates of retained ones?
# B3. Degradation summary table — quantifies performance change as
#     covariates are removed
#
# OUTPUTS:
# --------
# figures/supplementary/figS9_somecov_rmse_coverage.pdf/png
# figures/supplementary/figS11_somecov_coef_recovery.pdf/png
# figures/supplementary/figS10_somecov_foi_rho_correlation.pdf/png
# output/tables/somecov_robustness_metrics.csv
# output/tables/somecov_coef_recovery.csv
#
#==============================================================================

#==============================================================================
# 0. SETUP
#==============================================================================

library(tidyverse)
library(posterior)
library(patchwork)
library(LaplacesDemon)  # for invlogit

source("script/00-functions.R")

# Scenario labels
scenario_nums   <- c("S1", "S2", "S3", "S4")
covariate_levels <- c("Full", "Some", "None")

scenario_labels_full <- c(
  "S1" = "S1\n(5×9 ages)",
  "S2" = "S2\n(5×4 ages)",
  "S3" = "S3\n(mixed)",
  "S4" = "S4\n(+ aggregate)"
)

province_labels <- c(
  "1" = "Province 1",
  "2" = "Province 2",
  "3" = "Province 3",
  "4" = "Province 4",
  "5" = "Province 5"
)

years_data   <- 2016:2024
years_recent <- 2015:2006

#==============================================================================
# 1. LOAD DATA AND MODEL FITS
#==============================================================================

cat("Loading data and model fits...\n")

# True parameters from synthetic data generation
synthetic_data_complete <- readRDS("output/synthetic_dengue_data_all_scenarios.rds")

# Stan data for each covariate level and scenario
stan_data <- list(
  # Full covariates (use the main scenario data files)
  S1 = readRDS("data/stan/synthetic/stan_data_scenario_1.rds"),
  S2 = readRDS("data/stan/synthetic/stan_data_scenario_2.rds"),
  S3 = readRDS("data/stan/synthetic/stan_data_scenario_3.rds"),
  S4 = readRDS("data/stan/synthetic/stan_data_scenario_4.rds"),
  # Some covariates
  S1_some = readRDS("data/stan/synthetic/stan_data_scenario_1_somecovariates.rds"),
  S2_some = readRDS("data/stan/synthetic/stan_data_scenario_2_somecovariates.rds"),
  S3_some = readRDS("data/stan/synthetic/stan_data_scenario_3_somecovariates.rds"),
  S4_some = readRDS("data/stan/synthetic/stan_data_scenario_4_somecovariates.rds"),
  # No covariates
  `S1-nc` = readRDS("data/stan/synthetic/stan_data_scenario_1_nocovariates.rds"),
  `S2-nc` = readRDS("data/stan/synthetic/stan_data_scenario_2_nocovariates.rds"),
  `S3-nc` = readRDS("data/stan/synthetic/stan_data_scenario_3_nocovariates.rds"),
  `S4-nc` = readRDS("data/stan/synthetic/stan_data_scenario_4_nocovariates.rds")
)

# Model fits for each covariate level and scenario
fits <- list(
  # Full covariates
  S1 = readRDS("output/fits/synthetic/fit_proper_scenario_1.rds"),
  S2 = readRDS("output/fits/synthetic/fit_proper_scenario_2.rds"),
  S3 = readRDS("output/fits/synthetic/fit_proper_scenario_3.rds"),
  S4 = readRDS("output/fits/synthetic/fit_proper_scenario_4.rds"),
  # Some covariates
  S1_some = readRDS("output/fits/synthetic/fit_proper_scenario_1_somecovariates.rds"),
  S2_some = readRDS("output/fits/synthetic/fit_proper_scenario_2_somecovariates.rds"),
  S3_some = readRDS("output/fits/synthetic/fit_proper_scenario_3_somecovariates.rds"),
  S4_some = readRDS("output/fits/synthetic/fit_proper_scenario_4_somecovariates.rds"),
  # No covariates
  `S1-nc` = readRDS("output/fits/synthetic/fit_proper_scenario_1_nocovariates.rds"),
  `S2-nc` = readRDS("output/fits/synthetic/fit_proper_scenario_2_nocovariates.rds"),
  `S3-nc` = readRDS("output/fits/synthetic/fit_proper_scenario_3_nocovariates.rds"),
  `S4-nc` = readRDS("output/fits/synthetic/fit_proper_scenario_4_nocovariates.rds")
)

cat("Fits loaded.\n")

#==============================================================================
# 2. B1 — EXTENDED RMSE AND COVERAGE
#
# Reuse the same validation functions as synthetic-validation-analysis.R.
# Apply them to all 12 scenario × covariate combinations.
#==============================================================================

cat("Computing RMSE and coverage for all covariate levels (B1)...\n")

#------------------------------------------------------------------------------
# 2a. FOI validation

calculate_foi_metrics <- function(fit, scenario_key) {
  foi_posterior <- fit$summary %>%
    filter(grepl("^lam_t\\[", variable)) %>%
    mutate(
      indices     = str_remove_all(str_extract(variable, "\\[.*\\]"), "[\\[\\]]"),
      district_id = as.integer(str_split_fixed(indices, ",", 2)[, 1]),
      year_idx    = as.integer(str_split_fixed(indices, ",", 2)[, 2])
    ) %>%
    select(district_id, year_idx, median, q5, q95)

  foi_posterior %>%
    left_join(
      synthetic_data_complete$true_params$district_foi %>%
        select(district_id, province_id, year_idx, true_foi = lam_t),
      by = c("district_id", "year_idx")
    ) %>%
    mutate(
      scenario_key   = scenario_key,
      bias           = median - true_foi,
      squared_error  = bias^2,
      in_ci          = (q5 <= true_foi) & (true_foi <= q95)
    )
}

#------------------------------------------------------------------------------
# 2b. Reporting rate validation

calculate_rho_metrics <- function(fit, scenario_key) {
  rho_posterior <- fit$summary %>%
    filter(grepl("^rho\\[", variable)) %>%
    mutate(district_id = as.integer(str_extract(variable, "\\d+"))) %>%
    select(district_id, median, q5, q95)

  rho_posterior %>%
    left_join(
      synthetic_data_complete$true_params$reporting_params %>%
        select(district_id, province_id, true_rho = rho),
      by = "district_id"
    ) %>%
    mutate(
      scenario_key   = scenario_key,
      bias           = median - true_rho,
      squared_error  = bias^2,
      in_ci          = (q5 <= true_rho) & (true_rho <= q95)
    )
}

#------------------------------------------------------------------------------
# 2c. Seroprevalence at age 9 (all district-year combinations, year 2024)
#     Uses a draw-based approach for speed (500 draws, age 9 only)

calculate_seroprev_age9 <- function(fit, stan_d, scenario_key) {
  nD_total <- stan_d$nD_total
  draws    <- fit$draws
  n_draws  <- ndraws(draws)
  sample_idx <- sample(seq_len(n_draws), min(500, n_draws))
  target_age <- 9

  results_list <- list()
  for (d in 1:nD_total) {
    # Calculate seroprevalence in 2024 (year_idx = 9) only
    t         <- 9
    cur_year  <- years_data[t]
    birth_year <- cur_year - target_age

    foi_samples <- matrix(0, nrow = length(sample_idx), ncol = target_age)
    for (age in 1:target_age) {
      exp_year <- cur_year - target_age + age
      if (exp_year >= 2016 && exp_year <= 2024) {
        year_idx_lam  <- exp_year - 2015
        pname <- paste0("lam_t[", d, ",", year_idx_lam, "]")
        foi_samples[, age] <- as.vector(draws[, , pname])[sample_idx]
      } else if (exp_year >= 2006 && exp_year <= 2015) {
        recent_idx <- 2016 - exp_year
        pname <- paste0("lam_H_recent[", d, ",", recent_idx, "]")
        foi_samples[, age] <- as.vector(draws[, , pname])[sample_idx]
      } else {
        foi_samples[, age] <- as.vector(draws[, , "lam_H_constant"])[sample_idx]
      }
    }

    cum_foi   <- rowSums(foi_samples)
    sero_samp <- 1 - exp(-4 * cum_foi)

    results_list[[d]] <- tibble(
      district_id      = d,
      scenario_key     = scenario_key,
      seroprev_median  = median(sero_samp),
      seroprev_q5      = quantile(sero_samp, 0.05),
      seroprev_q95     = quantile(sero_samp, 0.95)
    )
  }
  bind_rows(results_list)
}

#------------------------------------------------------------------------------
# Map scenario_key to scenario number and covariate level

key_to_meta <- tribble(
  ~scenario_key, ~scenario, ~cov_level,
  "S1",          "S1",      "Full",
  "S2",          "S2",      "Full",
  "S3",          "S3",      "Full",
  "S4",          "S4",      "Full",
  "S1_some",     "S1",      "Some",
  "S2_some",     "S2",      "Some",
  "S3_some",     "S3",      "Some",
  "S4_some",     "S4",      "Some",
  "S1-nc",       "S1",      "None",
  "S2-nc",       "S2",      "None",
  "S3-nc",       "S3",      "None",
  "S4-nc",       "S4",      "None"
)

#------------------------------------------------------------------------------
# Run validation for all 12 scenario × covariate combinations

cat("  Running FOI validation...\n")
foi_all <- map2_dfr(fits, names(fits), calculate_foi_metrics) %>%
  left_join(key_to_meta, by = "scenario_key")

cat("  Running reporting rate validation...\n")
rho_all <- map2_dfr(fits, names(fits), calculate_rho_metrics) %>%
  left_join(key_to_meta, by = "scenario_key")

cat("  Running seroprevalence validation (age 9, year 2024)...\n")
# stan_data key: remove _some and -nc suffixes to get base scenario data
seroprev_all <- map_dfr(
  names(fits),
  function(k) {
    base_key <- gsub("_some$|-nc$", "", k)
    calculate_seroprev_age9(fits[[k]], stan_data[[base_key]], k)
  }
) %>%
  left_join(key_to_meta, by = "scenario_key")

# Calculate true seroprevalence at age 9, year 2024 from true FOI
calc_true_seroprev_age9_2024 <- function() {
  true_foi_data <- synthetic_data_complete$true_params$district_foi
  hist_foi_data <- synthetic_data_complete$true_params$historical_foi

  target_age <- 9; cur_year <- 2024; birth_year <- cur_year - target_age

  results <- list()
  for (d in unique(true_foi_data$district_id)) {
    cum_foi <- 0
    dist_foi  <- true_foi_data %>% filter(district_id == d)
    dist_hist <- hist_foi_data %>% filter(district_id == d)
    prov_id   <- dist_foi$province_id[1]

    for (age in 1:target_age) {
      exp_year <- birth_year + age
      if (exp_year >= 2016 && exp_year <= 2024) {
        foi_val <- dist_foi %>% filter(year == exp_year) %>% pull(lam_t)
        if (length(foi_val) > 0) cum_foi <- cum_foi + foi_val
      } else {
        foi_val <- dist_hist %>% filter(year_hist == exp_year) %>% pull(lam_H)
        if (length(foi_val) > 0) cum_foi <- cum_foi + foi_val
      }
    }
    results[[as.character(d)]] <- tibble(
      district_id  = d,
      province_id  = prov_id,
      true_seroprev = 1 - exp(-4 * cum_foi)
    )
  }
  bind_rows(results)
}

true_sero_age9 <- calc_true_seroprev_age9_2024()

seroprev_validated <- seroprev_all %>%
  left_join(true_sero_age9, by = "district_id") %>%
  mutate(
    bias          = seroprev_median - true_seroprev,
    squared_error = bias^2,
    in_ci         = (seroprev_q5 <= true_seroprev) & (true_seroprev <= seroprev_q95)
  )

#------------------------------------------------------------------------------
# Summary metrics by scenario and covariate level

foi_summary <- foi_all %>%
  group_by(scenario, cov_level) %>%
  summarise(
    rmse_foi     = sqrt(mean(squared_error, na.rm = TRUE)),
    coverage_foi = mean(in_ci, na.rm = TRUE) * 100,
    .groups = "drop"
  )

rho_summary <- rho_all %>%
  group_by(scenario, cov_level) %>%
  summarise(
    rmse_rho     = sqrt(mean(squared_error, na.rm = TRUE)),
    coverage_rho = mean(in_ci, na.rm = TRUE) * 100,
    .groups = "drop"
  )

sero_summary <- seroprev_validated %>%
  group_by(scenario, cov_level) %>%
  summarise(
    rmse_sero     = sqrt(mean(squared_error, na.rm = TRUE)),
    coverage_sero = mean(in_ci, na.rm = TRUE) * 100,
    .groups = "drop"
  )

# Combined metrics table
metrics_combined <- foi_summary %>%
  left_join(rho_summary,  by = c("scenario", "cov_level")) %>%
  left_join(sero_summary, by = c("scenario", "cov_level")) %>%
  mutate(
    scenario  = factor(scenario,  levels = scenario_nums),
    cov_level = factor(cov_level, levels = covariate_levels)
  )

cat("Combined metrics summary:\n")
print(metrics_combined)

write_csv(metrics_combined, "output/tables/somecov_robustness_metrics.csv")
cat("Saved: output/tables/somecov_robustness_metrics.csv\n")

#------------------------------------------------------------------------------
# Figure B1: RMSE by scenario × covariate level (3 panels: FOI, rho, sero)

metrics_long <- metrics_combined %>%
  pivot_longer(
    cols      = starts_with("rmse_"),
    names_to  = "metric",
    values_to = "rmse"
  ) %>%
  mutate(
    metric = recode(metric,
      rmse_foi  = "FOI",
      rmse_rho  = "Reporting rate",
      rmse_sero = "Seroprevalence (age 9)"
    ),
    metric = factor(metric, levels = c("FOI", "Reporting rate", "Seroprevalence (age 9)"))
  )

coverage_long <- metrics_combined %>%
  pivot_longer(
    cols      = starts_with("coverage_"),
    names_to  = "metric",
    values_to = "coverage"
  ) %>%
  mutate(
    metric = recode(metric,
      coverage_foi  = "FOI",
      coverage_rho  = "Reporting rate",
      coverage_sero = "Seroprevalence (age 9)"
    ),
    metric = factor(metric, levels = c("FOI", "Reporting rate", "Seroprevalence (age 9)"))
  )

cov_colors <- c("Full" = "#386cb0", "Some" = "#fdb462", "None" = "#ef3b2c")

fig_B1_rmse <- metrics_long %>%
  ggplot(aes(x = scenario, y = rmse, colour = cov_level, group = cov_level)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  facet_wrap(~metric, scales = "free_y", ncol = 3) +
  scale_colour_manual(
    values = cov_colors,
    name   = "Covariate level"
  ) +
  scale_x_discrete(labels = scenario_labels_full) +
  theme_Publication(base_size = 8) +
  theme(legend.position = "bottom") +
  labs(
    x = NULL,
    y = "RMSE"
  )

fig_B1_cov <- coverage_long %>%
  ggplot(aes(x = scenario, y = coverage, colour = cov_level, group = cov_level)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  geom_hline(yintercept = 90, linetype = "dashed", colour = "gray40", linewidth = 0.4) +
  facet_wrap(~metric, scales = "free_y", ncol = 3) +
  scale_colour_manual(
    values = cov_colors,
    name   = "Covariate level"
  ) +
  scale_x_discrete(labels = scenario_labels_full) +
  scale_y_continuous(limits = c(0, 100)) +
  theme_Publication(base_size = 8) +
  theme(legend.position = "bottom") +
  labs(
    x = NULL,
    y = "Coverage (%)"
  )

fig_B1 <- fig_B1_rmse / fig_B1_cov +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave("figures/supplementary/figS9_somecov_rmse_coverage.pdf",
       fig_B1, width = 18.4, height = 14, units = "cm")
ggsave("figures/supplementary/figS9_somecov_rmse_coverage.png",
       fig_B1, width = 18.4, height = 14, units = "cm", dpi = 300)
cat("Saved: figS9_somecov_rmse_coverage\n")

#==============================================================================
# 3. B2 — COVARIATE COEFFICIENT RECOVERY
#
# Compare posterior estimates for retained covariates (rainfall, urbanisation,
# pop_density) between full-covariate and somecovariates fits.
# Key question: does omitting humidity bias the retained covariate estimates?
#==============================================================================

cat("Computing covariate coefficient recovery (B2)...\n")

# True covariate values from DGP
# Index map:
#   alpha_X_prov[1] = rainfall       (present in both full and some)
#   alpha_X_prov[2] = temperature    (only in full)
#   alpha_X_dist[1] = urbanisation   (present in both full and some)
#   alpha_X_dist[2] = pop_density    (present in both full and some)
#   alpha_X_dist[3] = humidity       (only in full)

true_covariate_values <- tibble(
  parameter   = c(
    "alpha_X_prov[1]", "alpha_X_prov[2]",
    "alpha_X_dist[1]", "alpha_X_dist[2]", "alpha_X_dist[3]"
  ),
  param_label = c(
    "Rainfall (province)", "Temperature (province)",
    "Urbanisation (district)", "Pop. density (district)", "Humidity (district)"
  ),
  true_value  = c(
    synthetic_data_complete$true_params$alpha_X_prov[1],
    synthetic_data_complete$true_params$alpha_X_prov[2],
    synthetic_data_complete$true_params$alpha_X_dist[1],
    synthetic_data_complete$true_params$alpha_X_dist[2],
    synthetic_data_complete$true_params$alpha_X_dist[3]
  ),
  # Covariates retained in the somecovariates scenario
  in_somecov  = c(TRUE, FALSE, TRUE, TRUE, FALSE)
)

# Retained covariate parameters (same index in both full and somecovariates)
retained_params <- true_covariate_values %>%
  filter(in_somecov)

#' Extract covariate coefficient posterior summaries from a fit
extract_coef_summary <- function(fit, params, scenario_num, cov_level) {
  fit$summary %>%
    filter(variable %in% params$parameter) %>%
    select(parameter = variable, median, q5, q95) %>%
    left_join(params, by = "parameter") %>%
    mutate(
      scenario  = scenario_num,
      cov_level = cov_level
    )
}

# Extract from full and somecovariates fits (S1–S4)
coef_recovery <- map_dfr(scenario_nums, function(scen) {
  full_key <- scen
  some_key <- paste0(scen, "_some")

  full_coef <- extract_coef_summary(
    fits[[full_key]], retained_params, scen, "Full"
  )
  some_coef <- extract_coef_summary(
    fits[[some_key]], retained_params, scen, "Some"
  )
  bind_rows(full_coef, some_coef)
}) %>%
  mutate(
    scenario  = factor(scenario,  levels = scenario_nums),
    cov_level = factor(cov_level, levels = c("Full", "Some")),
    param_label = factor(param_label, levels = retained_params$param_label)
  )

# Summary: bias and in-CrI for retained covariates
coef_summary <- coef_recovery %>%
  mutate(
    bias  = median - true_value,
    in_ci = (q5 <= true_value) & (true_value <= q95)
  ) %>%
  group_by(param_label, cov_level) %>%
  summarise(
    mean_median = mean(median),
    mean_bias   = mean(bias),
    coverage    = mean(in_ci) * 100,
    .groups     = "drop"
  )

cat("Covariate coefficient recovery summary:\n")
print(coef_summary)

write_csv(coef_recovery %>%
  mutate(bias = median - true_value, in_ci = (q5 <= true_value) & (true_value <= q95)),
  "output/tables/somecov_coef_recovery.csv"
)
cat("Saved: output/tables/somecov_coef_recovery.csv\n")

# Figure B2: Forest plot — posterior estimates vs true values
# Separate panels per retained covariate, x-axis = scenario

fig_B2 <- coef_recovery %>%
  ggplot(aes(
    x      = scenario,
    y      = median,
    ymin   = q5,
    ymax   = q95,
    colour = cov_level,
    shape  = cov_level,
    group  = cov_level
  )) +
  geom_hline(
    data    = retained_params,
    mapping = aes(yintercept = true_value),
    linetype = "dashed",
    colour   = "gray40",
    linewidth = 0.5
  ) +
  geom_pointrange(
    position = position_dodge(width = 0.5),
    linewidth = 0.5,
    fatten    = 3
  ) +
  facet_wrap(~param_label, scales = "free_y", ncol = 3) +
  scale_colour_manual(
    values = c("Full" = "#386cb0", "Some" = "#fdb462"),
    name   = "Covariate level"
  ) +
  scale_shape_manual(
    values = c("Full" = 16, "Some" = 17),
    name   = "Covariate level"
  ) +
  scale_x_discrete(labels = scenario_labels_full) +
  theme_Publication(base_size = 8) +
  theme(legend.position = "bottom") +
  labs(
    x = NULL,
    y = "Coefficient estimate (90% CrI)"
  )

ggsave("figures/supplementary/figS11_somecov_coef_recovery.pdf",
       fig_B2, width = 18.4, height = 10, units = "cm")
ggsave("figures/supplementary/figS11_somecov_coef_recovery.png",
       fig_B2, width = 18.4, height = 10, units = "cm", dpi = 300)
cat("Saved: figS11_somecov_coef_recovery\n")

#==============================================================================
# 4. B3 — DEGRADATION SUMMARY TABLE
#
# Quantifies how much performance degrades as covariates are removed:
#   % ΔRMSE (some vs full) and % ΔRMSE (none vs full) for each metric.
#==============================================================================

cat("Computing degradation summary (B3)...\n")

# Pivot wide on covariate level to compute % change
degradation_foi <- metrics_combined %>%
  select(scenario, cov_level, rmse_foi) %>%
  pivot_wider(names_from = cov_level, values_from = rmse_foi) %>%
  mutate(
    metric              = "FOI",
    pct_increase_some   = (Some - Full) / Full * 100,
    pct_increase_none   = (None - Full) / Full * 100
  ) %>%
  select(scenario, metric, rmse_full = Full, rmse_some = Some, rmse_none = None,
         pct_increase_some, pct_increase_none)

degradation_rho <- metrics_combined %>%
  select(scenario, cov_level, rmse_rho) %>%
  pivot_wider(names_from = cov_level, values_from = rmse_rho) %>%
  mutate(
    metric              = "Reporting rate",
    pct_increase_some   = (Some - Full) / Full * 100,
    pct_increase_none   = (None - Full) / Full * 100
  ) %>%
  select(scenario, metric, rmse_full = Full, rmse_some = Some, rmse_none = None,
         pct_increase_some, pct_increase_none)

degradation_sero <- metrics_combined %>%
  select(scenario, cov_level, rmse_sero) %>%
  pivot_wider(names_from = cov_level, values_from = rmse_sero) %>%
  mutate(
    metric              = "Seroprevalence (age 9)",
    pct_increase_some   = (Some - Full) / Full * 100,
    pct_increase_none   = (None - Full) / Full * 100
  ) %>%
  select(scenario, metric, rmse_full = Full, rmse_some = Some, rmse_none = None,
         pct_increase_some, pct_increase_none)

degradation_table <- bind_rows(degradation_foi, degradation_rho, degradation_sero) %>%
  mutate(
    scenario = factor(scenario, levels = scenario_nums),
    metric   = factor(metric, levels = c("FOI", "Reporting rate", "Seroprevalence (age 9)"))
  ) %>%
  arrange(metric, scenario)

cat("Degradation summary (% RMSE increase relative to full covariates):\n")
print(degradation_table %>%
  select(metric, scenario, pct_increase_some, pct_increase_none) %>%
  mutate(across(starts_with("pct"), ~ round(.x, 1))))

# Aggregate across scenarios
degradation_avg <- degradation_table %>%
  group_by(metric) %>%
  summarise(
    mean_pct_some = mean(pct_increase_some),
    mean_pct_none = mean(pct_increase_none),
    .groups = "drop"
  )

cat("\nMean % RMSE increase across scenarios:\n")
print(degradation_avg %>% mutate(across(starts_with("mean"), ~ round(.x, 1))))

#==============================================================================
# 5. B4 — POSTERIOR FOI–RHO CORRELATION
#
# Tests whether covariates help disentangle force of infection from reporting
# rate across districts. For each posterior draw, computes the cross-district
# Pearson correlation between:
#   - Mean FOI per district (mean of lam_t[d, 1:nT] over 2016–2024)
#   - Reporting rate per district (rho[d])
#
# If covariates are present, they provide independent information on spatial
# variation in FOI (rainfall, urbanisation) and rho (surveillance capacity),
# which should reduce posterior correlation between the two parameters.
#
# Computed separately for:
#   (a) All districts
#   (b) Age-stratified districts only   (FOI better constrained)
#   (c) Aggregate-only districts only   (FOI–rho most confounded)
#
#==============================================================================

cat("Computing posterior FOI-rho correlation (B4)...\n")

# Number of draws to sample per fit (balance between precision and speed)
n_sample_draws <- 300

#' Compute posterior cross-district correlation between mean FOI and rho
#'
#' @param fit CmdStan fit object with stored draws
#' @param stan_d Stan data list for this scenario
#' @param scenario_key Identifier string
#' @param n_sample Number of draws to sample (default 300)
#' @return Tibble with one row per sampled draw, columns: draw, corr_all,
#'         corr_agestrat, corr_aggregate
compute_foi_rho_corr <- function(fit, stan_d, scenario_key, n_sample = 300) {

  draws_obj   <- fit$draws
  nD          <- stan_d$nD_total
  nT          <- stan_d$nT_total
  total_draws <- ndraws(draws_obj)
  draw_idx    <- sample(seq_len(total_draws), min(n_sample, total_draws))

  # Convert to plain data.frame — completely strips draws_matrix / draws classes
  # so that row-indexing with [i, ] always returns a plain named numeric vector.
  lam_df <- as.data.frame(
    as_draws_matrix(subset_draws(draws_obj, variable = "lam_t"))
  )[draw_idx, , drop = FALSE]

  rho_df <- as.data.frame(
    as_draws_matrix(subset_draws(draws_obj, variable = "rho"))
  )[draw_idx, , drop = FALSE]

  n_draws_used <- nrow(lam_df)

  # Build mean-FOI matrix [n_draws_used × nD]: mean of lam_t[d,1:nT] per draw
  mean_foi_mat <- matrix(NA_real_, nrow = n_draws_used, ncol = nD)
  for (d in seq_len(nD)) {
    t_cols <- intersect(
      paste0("lam_t[", d, ",", seq_len(nT), "]"),
      colnames(lam_df)
    )
    if (length(t_cols) > 0)
      mean_foi_mat[, d] <- rowMeans(lam_df[, t_cols, drop = FALSE])
  }

  # Reporting rate matrix [n_draws_used × nD]
  rho_cols   <- intersect(paste0("rho[", seq_len(nD), "]"), colnames(rho_df))
  rho_matrix <- as.matrix(rho_df[, rho_cols, drop = FALSE])

  # Classify districts: is any time point age-stratified?
  age_strat_flag <- stan_d$age_stratified          # [nD × nT]
  is_agestrat    <- apply(age_strat_flag, 1, function(r) any(r == 1))
  is_aggregate   <- !is_agestrat

  # Helper: Pearson correlation with guards for short / zero-variance vectors
  safe_cor <- function(x, y) {
    x <- as.numeric(x)
    y <- as.numeric(y)
    if (length(x) < 3 || length(y) < 3)          return(NA_real_)
    if (sd(x, na.rm = TRUE) == 0 ||
        sd(y, na.rm = TRUE) == 0)                 return(NA_real_)
    cor(x, y, use = "complete.obs")
  }

  # Per-draw cross-district correlation
  corr_all <- corr_agestrat <- corr_aggregate <- numeric(n_draws_used)

  for (i in seq_len(n_draws_used)) {
    foi_i <- as.numeric(mean_foi_mat[i, ])
    rho_i <- as.numeric(rho_matrix[i, ])

    corr_all[i]       <- safe_cor(foi_i,                 rho_i)
    corr_agestrat[i]  <- safe_cor(foi_i[is_agestrat],   rho_i[is_agestrat])
    corr_aggregate[i] <- safe_cor(foi_i[is_aggregate],  rho_i[is_aggregate])
  }

  tibble(
    scenario_key   = scenario_key,
    draw           = seq_len(n_draws_used),
    corr_all       = corr_all,
    corr_agestrat  = corr_agestrat,
    corr_aggregate = corr_aggregate
  )
}

# Run for all 12 scenario × covariate combinations
cat("  Extracting draws and computing correlations (this may take a few minutes)...\n")

foi_rho_corr_all <- map_dfr(names(fits), function(k) {
  cat(paste0("    ", k, "...\n"))
  base_key <- gsub("_some$|-nc$", "", k)
  compute_foi_rho_corr(fits[[k]], stan_data[[base_key]], k, n_sample = n_sample_draws)
}) %>%
  left_join(key_to_meta, by = "scenario_key") %>%
  mutate(
    scenario  = factor(scenario,  levels = scenario_nums),
    cov_level = factor(cov_level, levels = covariate_levels)
  )

# Summary: median and 90% interval of correlation across draws
foi_rho_corr_summary <- foi_rho_corr_all %>%
  pivot_longer(
    cols      = starts_with("corr_"),
    names_to  = "district_group",
    values_to = "correlation"
  ) %>%
  filter(!is.na(correlation)) %>%
  mutate(
    district_group = recode(district_group,
      corr_all       = "All districts",
      corr_agestrat  = "Age-stratified",
      corr_aggregate = "Aggregate-only"
    )
  ) %>%
  group_by(scenario, cov_level, district_group) %>%
  summarise(
    median_corr = median(correlation),
    q5_corr     = quantile(correlation, 0.05),
    q95_corr    = quantile(correlation, 0.95),
    .groups = "drop"
  )

cat("FOI–rho correlation summary (median across draws):\n")
print(foi_rho_corr_summary %>%
  filter(district_group == "All districts") %>%
  select(scenario, cov_level, median_corr) %>%
  pivot_wider(names_from = cov_level, values_from = median_corr) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))))

# Figure B4: violin plot of posterior FOI–rho correlation
# Panels: district group (all / age-stratified / aggregate-only)
# X-axis: covariate level, colour: covariate level
# Facets: scenario

# Focus on "All districts" and "Aggregate-only" for the main figure
# (Aggregate-only is S4 only; show all three district groups as facets)
fig_B4_data <- foi_rho_corr_all %>%
  pivot_longer(
    cols      = starts_with("corr_"),
    names_to  = "district_group",
    values_to = "correlation"
  ) %>%
  filter(!is.na(correlation)) %>%
  mutate(
    district_group = recode(district_group,
      corr_all       = "All districts",
      corr_agestrat  = "Age-stratified only",
      corr_aggregate = "Aggregate-only"
    ),
    district_group = factor(district_group,
      levels = c("All districts", "Age-stratified only", "Aggregate-only")
    )
  )

# Compute TRUE cross-district correlation between mean FOI and rho from DGP
true_foi_df <- synthetic_data_complete$true_params$district_foi %>%
  group_by(district_id, province_id) %>%
  summarise(mean_foi = mean(lam_t), .groups = "drop")
true_rho_df <- synthetic_data_complete$true_params$reporting_params %>%
  select(district_id, province_id, rho)
true_combined <- true_foi_df %>% left_join(true_rho_df, by = c("district_id", "province_id"))

# For each scenario, compute true correlation per district group
true_corr_list <- list()
for (sc in scenario_nums) {
  # Get age-stratification flags from any covariate level (same districts)
  sd_key <- sc
  age_strat_flag <- stan_data[[sd_key]]$age_stratified
  is_agestrat <- apply(age_strat_flag, 1, function(r) any(r == 1))
  is_aggregate <- !is_agestrat

  safe_cor_vec <- function(x, y) {
    if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) return(NA_real_)
    cor(x, y)
  }

  true_corr_list[[length(true_corr_list) + 1]] <- tibble(
    scenario = sc,
    district_group = "All districts",
    true_corr = safe_cor_vec(true_combined$mean_foi, true_combined$rho)
  )
  true_corr_list[[length(true_corr_list) + 1]] <- tibble(
    scenario = sc,
    district_group = "Age-stratified only",
    true_corr = safe_cor_vec(true_combined$mean_foi[is_agestrat],
                             true_combined$rho[is_agestrat])
  )
  true_corr_list[[length(true_corr_list) + 1]] <- tibble(
    scenario = sc,
    district_group = "Aggregate-only",
    true_corr = safe_cor_vec(true_combined$mean_foi[is_aggregate],
                             true_combined$rho[is_aggregate])
  )
}
true_corr_ref <- bind_rows(true_corr_list) %>%
  filter(!is.na(true_corr)) %>%
  mutate(
    scenario = factor(scenario, levels = scenario_nums),
    district_group = factor(district_group,
      levels = c("All districts", "Age-stratified only", "Aggregate-only"))
  )

cat("True FOI-rho correlation by scenario:\n")
print(true_corr_ref)

fig_B4 <- fig_B4_data %>%
  ggplot(aes(x = cov_level, y = correlation, fill = cov_level)) +
  geom_violin(scale = "width", alpha = 0.8, linewidth = 0.3) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white",
               linewidth = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "gray40",
             linewidth = 0.4) +
  geom_hline(data = true_corr_ref, aes(yintercept = true_corr),
             linetype = "solid", colour = "purple", linewidth = 0.6) +
  facet_grid(district_group ~ scenario,
             labeller = labeller(scenario = scenario_labels_full)) +
  scale_fill_manual(
    values = c("Full" = "#386cb0", "Some" = "#fdb462", "None" = "#ef3b2c"),
    name   = "Covariate level"
  ) +
  scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5)) +
  theme_Publication(base_size = 8) +
  theme(
    legend.position = "bottom",
    axis.text.x     = element_text(angle = 30, hjust = 1)
  ) +
  labs(
    x = NULL,
    y = "Posterior correlation: mean FOI vs reporting rate"
  )

ggsave("figures/supplementary/figS10_somecov_foi_rho_correlation.pdf",
       fig_B4, width = 18.4, height = 16, units = "cm")
ggsave("figures/supplementary/figS10_somecov_foi_rho_correlation.png",
       fig_B4, width = 18.4, height = 16, units = "cm", dpi = 300)
cat("Saved: figS10_somecov_foi_rho_correlation\n")

write_csv(foi_rho_corr_summary, "output/tables/somecov_foi_rho_correlation.csv")
cat("Saved: output/tables/somecov_foi_rho_correlation.csv\n")

#==============================================================================
# 6. SUMMARY
#==============================================================================

cat("\n============================================================\n")
cat("SOMECOVARIATES ROBUSTNESS SUMMARY\n")
cat("============================================================\n")

cat("\nB1 — Metrics by covariate level (averaged across scenarios):\n")
metrics_combined %>%
  group_by(cov_level) %>%
  summarise(
    mean_rmse_foi  = mean(rmse_foi),
    mean_rmse_rho  = mean(rmse_rho),
    mean_rmse_sero = mean(rmse_sero),
    mean_cov_foi   = mean(coverage_foi),
    mean_cov_rho   = mean(coverage_rho),
    mean_cov_sero  = mean(coverage_sero),
    .groups = "drop"
  ) %>%
  print()

cat("\nB2 — Covariate coefficient bias summary:\n")
print(coef_summary)

cat("\nB3 — Mean % RMSE degradation:\n")
print(degradation_avg %>% mutate(across(starts_with("mean"), ~ round(.x, 1))))

cat("\nB4 — Posterior FOI–rho correlation (median across draws, all districts):\n")
foi_rho_corr_summary %>%
  filter(district_group == "All districts") %>%
  select(scenario, cov_level, median_corr) %>%
  pivot_wider(names_from = cov_level, values_from = median_corr) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print()

cat("\nDone. All outputs saved to figures/supplementary/ and output/tables/\n")
