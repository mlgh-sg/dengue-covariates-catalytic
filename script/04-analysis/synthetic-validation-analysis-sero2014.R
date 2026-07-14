#==============================================================================
# SYNTHETIC DATA VALIDATION — SEROPREVALENCE 2014 (PRE-SURVEILLANCE)
# Produces Figures 1 & 2 equivalent for the 8 sero-2014 fits
#==============================================================================
#
# Outputs:
#   figures/supplementary/figS2_parameter_recovery_sero2014.pdf / .png
#   figures/supplementary/figS3_sero_covariate_recovery_sero2014.pdf / .png
#
#==============================================================================

#==============================================================================
# 0. SETUP
#==============================================================================

library(tidyverse)
library(posterior)
library(patchwork)
library(cowplot)
library(scales)

source("script/00-functions.R")

scenario_levels <- c("S1", "S1-nc", "S2", "S2-nc", "S3", "S3-nc", "S4", "S4-nc")
years_data      <- 2016:2024
province_labels <- c("1" = "Province 1", "2" = "Province 2", "3" = "Province 3",
                      "4" = "Province 4", "5" = "Province 5")

scenario_facet_labels <- c(
  "S1\n(5×9 ages)", "S1-nc", "S2\n(5×4 ages)", "S2-nc",
  "S3\n(2×9 + 3×4)", "S3-nc", "S4\n(mixed)", "S4-nc"
)

#==============================================================================
# 1. LOAD DATA
#==============================================================================

cat("Loading true parameters and stan data...\n")

synthetic_data_complete <- readRDS("output/synthetic_dengue_data_all_scenarios.rds")

stan_data <- list(
  S1      = readRDS("data/stan/synthetic/stan_data_scenario_1.rds"),
  S2      = readRDS("data/stan/synthetic/stan_data_scenario_2.rds"),
  S3      = readRDS("data/stan/synthetic/stan_data_scenario_3.rds"),
  S4      = readRDS("data/stan/synthetic/stan_data_scenario_4.rds"),
  `S1-nc` = readRDS("data/stan/synthetic/stan_data_scenario_1_nocovariates.rds"),
  `S2-nc` = readRDS("data/stan/synthetic/stan_data_scenario_2_nocovariates.rds"),
  `S3-nc` = readRDS("data/stan/synthetic/stan_data_scenario_3_nocovariates.rds"),
  `S4-nc` = readRDS("data/stan/synthetic/stan_data_scenario_4_nocovariates.rds")
)

cat("Loading sero-2014 fits...\n")

fits <- list(
  S1      = readRDS("output/fits/synthetic/with_sero/fit_proper_scenario_1_sero2014.rds"),
  S2      = readRDS("output/fits/synthetic/with_sero/fit_proper_scenario_2_sero2014.rds"),
  S3      = readRDS("output/fits/synthetic/with_sero/fit_proper_scenario_3_sero2014.rds"),
  S4      = readRDS("output/fits/synthetic/with_sero/fit_proper_scenario_4_sero2014.rds"),
  `S1-nc` = readRDS("output/fits/synthetic/with_sero/fit_proper_scenario_1_nocovariates_sero2014.rds"),
  `S2-nc` = readRDS("output/fits/synthetic/with_sero/fit_proper_scenario_2_nocovariates_sero2014.rds"),
  `S3-nc` = readRDS("output/fits/synthetic/with_sero/fit_proper_scenario_3_nocovariates_sero2014.rds"),
  `S4-nc` = readRDS("output/fits/synthetic/with_sero/fit_proper_scenario_4_nocovariates_sero2014.rds")
)

cat("Loaded.\n")

#==============================================================================
# 2. METRIC FUNCTIONS
#==============================================================================

calculate_foi_metrics <- function(fit, scenario_name) {
  fit$summary %>%
    filter(grepl("^lam_t\\[", variable)) %>%
    mutate(indices = str_remove_all(str_extract(variable, "\\[.*\\]"), "[\\[\\]]")) %>%
    separate(indices, into = c("district_id", "year_idx"), sep = ",", convert = TRUE) %>%
    select(district_id, year_idx, median, q5, q95) %>%
    left_join(
      synthetic_data_complete$true_params$district_foi %>%
        select(district_id, province_id, year_idx, true_foi = lam_t),
      by = c("district_id", "year_idx")
    ) %>%
    mutate(
      scenario      = scenario_name,
      bias          = median - true_foi,
      squared_error = bias^2,
      in_ci         = (q5 <= true_foi) & (true_foi <= q95)
    )
}

calculate_rho_metrics <- function(fit, scenario_name) {
  fit$summary %>%
    filter(grepl("^rho\\[", variable)) %>%
    mutate(district_id = as.integer(str_extract(variable, "\\d+"))) %>%
    select(district_id, median, q5, q95) %>%
    left_join(
      synthetic_data_complete$true_params$reporting_params %>%
        select(district_id, province_id, true_rho = rho),
      by = "district_id"
    ) %>%
    mutate(
      scenario               = scenario_name,
      bias                   = median - true_rho,
      relative_bias          = bias / true_rho,
      squared_error          = bias^2,
      relative_squared_error = (bias / true_rho)^2,
      in_ci                  = (q5 <= true_rho) & (true_rho <= q95)
    )
}

calculate_seroprev_by_age <- function(fit, stan_data_scenario, scenario_name,
                                       target_age = 9) {
  nD_total   <- stan_data_scenario$nD_total
  nT_total   <- stan_data_scenario$nT_total
  draws      <- fit$draws
  n_draws    <- ndraws(draws)
  sample_idx <- sample(1:n_draws, min(500, n_draws))

  results_list <- list()
  for (d in 1:nD_total) {
    for (t in 1:nT_total) {
      current_year <- years_data[t]
      foi_samples  <- matrix(0, nrow = length(sample_idx), ncol = target_age)

      for (age in 1:target_age) {
        exposure_year <- current_year - target_age + age
        if (exposure_year >= 2016 && exposure_year <= 2024) {
          year_idx   <- exposure_year - 2015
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

      seroprev_samples <- 1 - exp(-4 * rowSums(foi_samples))
      results_list[[paste(d, t, sep = "_")]] <- tibble(
        district_id     = d,
        year            = current_year,
        age             = target_age,
        seroprev_median = median(seroprev_samples),
        seroprev_q5     = quantile(seroprev_samples, 0.05),
        seroprev_q95    = quantile(seroprev_samples, 0.95),
        scenario        = scenario_name
      )
    }
  }
  bind_rows(results_list)
}

calculate_true_seroprev_by_age <- function(target_age = 9) {
  true_foi       <- synthetic_data_complete$true_params$district_foi
  historical_foi <- synthetic_data_complete$true_params$historical_foi

  results_list <- list()
  for (d in unique(true_foi$district_id)) {
    district_foi      <- true_foi %>% filter(district_id == d)
    district_hist_foi <- historical_foi %>% filter(district_id == d)
    province_id       <- district_foi$province_id[1]

    for (t in 1:9) {
      current_year   <- years_data[t]
      birth_year     <- current_year - target_age
      cumulative_foi <- 0

      for (age in 1:target_age) {
        exposure_year <- birth_year + age
        if (exposure_year >= 2016 && exposure_year <= 2024) {
          foi_year <- district_foi %>% filter(year == exposure_year) %>% pull(lam_t)
          if (length(foi_year) > 0) cumulative_foi <- cumulative_foi + foi_year
        } else if (exposure_year >= 1956 && exposure_year <= 2015) {
          foi_year <- district_hist_foi %>%
            filter(year_hist == exposure_year) %>% pull(lam_H)
          if (length(foi_year) > 0) cumulative_foi <- cumulative_foi + foi_year
        }
      }

      results_list[[paste(d, t, target_age, sep = "_")]] <- tibble(
        district_id   = d,
        province_id   = province_id,
        year          = current_year,
        age           = target_age,
        true_seroprev = 1 - exp(-4 * cumulative_foi)
      )
    }
  }
  bind_rows(results_list)
}

#==============================================================================
# 3. FOI VALIDATION
#==============================================================================

cat("FOI validation...\n")

foi_validation_all <- map2_dfr(fits, names(fits), calculate_foi_metrics) %>%
  mutate(scenario = factor(scenario, levels = scenario_levels))

foi_summary <- foi_validation_all %>%
  group_by(scenario) %>%
  summarise(rmse = sqrt(mean(squared_error)), coverage = mean(in_ci) * 100,
            .groups = "drop")

#==============================================================================
# 4. REPORTING RATE VALIDATION
#==============================================================================

cat("Reporting rate validation...\n")

rho_validation_all <- map2_dfr(fits, names(fits), calculate_rho_metrics) %>%
  mutate(scenario = factor(scenario, levels = scenario_levels))

rho_summary <- rho_validation_all %>%
  group_by(scenario) %>%
  summarise(relative_rmse = sqrt(mean(relative_squared_error)),
            coverage = mean(in_ci) * 100, .groups = "drop")

#==============================================================================
# 5. SEROPREVALENCE VALIDATION (ages 5, 9, 15)
#==============================================================================

cat("Seroprevalence validation at ages 5, 9, 15 (this may take a few minutes)...\n")

key_ages  <- c(5, 9, 15)
true_sero <- map_dfr(key_ages, calculate_true_seroprev_by_age)

seroprev_validation_all_ages <- map_dfr(key_ages, function(age) {
  map2_dfr(fits, names(fits), function(fit, sc) {
    stan_key <- gsub("-nc", "", sc)
    calculate_seroprev_by_age(fit, stan_data[[stan_key]], sc, age)
  })
}) %>%
  left_join(true_sero, by = c("district_id", "year", "age")) %>%
  mutate(
    scenario      = factor(scenario, levels = scenario_levels),
    bias          = seroprev_median - true_seroprev,
    squared_error = bias^2,
    in_ci         = (seroprev_q5 <= true_seroprev) & (true_seroprev <= seroprev_q95)
  )

seroprev_summary_2024 <- seroprev_validation_all_ages %>%
  filter(year == 2024, age == 9) %>%
  group_by(scenario) %>%
  summarise(rmse = sqrt(mean(squared_error)), coverage = mean(in_ci) * 100,
            .groups = "drop")

seroprev_rmse_by_year <- seroprev_validation_all_ages %>%
  filter(age == 9) %>%
  group_by(scenario, year) %>%
  summarise(rmse = sqrt(mean(squared_error)), .groups = "drop")

cat("Seroprevalence validation complete.\n")

#==============================================================================
# 6. COVARIATE VALIDATION
#==============================================================================

cat("Covariate validation...\n")

true_covariates <- tibble(
  parameter   = c("alpha_X_prov[1]", "alpha_X_prov[2]",
                  "alpha_X_dist[1]", "alpha_X_dist[2]", "alpha_X_dist[3]",
                  "alpha_surv_prov", "alpha_surv_dist"),
  param_label = c("Rainfall (prov)", "Temperature (prov)",
                  "Urbanisation (dist)", "Pop. density (dist)", "Humidity (dist)",
                  "Surveillance (prov)", "Surveillance (dist)"),
  true_value  = c(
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

covariate_validation_all <- map_dfr(c("S1", "S2", "S3", "S4"), function(sc) {
  fits[[sc]]$summary %>%
    filter(variable %in% true_covariates$parameter) %>%
    select(parameter = variable, median, q5, q95) %>%
    left_join(true_covariates, by = "parameter") %>%
    mutate(scenario = sc, bias = median - true_value,
           in_ci = (q5 <= true_value) & (true_value <= q95))
}) %>%
  mutate(scenario = factor(scenario, levels = c("S1", "S2", "S3", "S4")))

#==============================================================================
# 7. FIGURE 1: PARAMETER RECOVERY & METRICS
#==============================================================================

cat("Building Figure 1...\n")

# Panel A: FOI scatter
fig1a_with_legend <- foi_validation_all %>%
  mutate(
    province_label = province_labels[as.character(province_id)],
    scenario_label = factor(scenario, levels = scenario_levels,
                             labels = scenario_facet_labels)
  ) %>%
  ggplot(aes(x = true_foi * 4, y = median * 4, color = province_label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "gray40", linewidth = 0.4) +
  geom_linerange(aes(ymin = q5 * 4, ymax = q95 * 4), alpha = 0.2, linewidth = 0.3) +
  geom_point(alpha = 0.5, size = 0.6) +
  facet_wrap(~scenario_label, nrow = 2, ncol = 4) +
  scale_colour_Publication() +
  xlim(0, 0.4) + ylim(0, 0.4) +
  labs(x = "True FOI", y = "Estimated FOI (posterior median)",
       color = "Province", tag = "A") +
  theme_Publication(base_size = 7) +
  theme(legend.position = "bottom", legend.key.size = unit(0.3, "cm"),
        strip.text = element_text(size = 6))

fig1_legend <- get_legend(fig1a_with_legend)
fig1a <- fig1a_with_legend + theme(legend.position = "none")

# Panel B: Rho scatter
fig1b <- rho_validation_all %>%
  mutate(
    province_label = province_labels[as.character(province_id)],
    scenario_label = factor(scenario, levels = scenario_levels,
                             labels = scenario_facet_labels)
  ) %>%
  ggplot(aes(x = true_rho, y = median, color = province_label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "gray40", linewidth = 0.4) +
  geom_linerange(aes(ymin = q5, ymax = q95), alpha = 0.3, linewidth = 0.4) +
  geom_point(alpha = 0.6, size = 1) +
  facet_wrap(~scenario_label, nrow = 2, ncol = 4) +
  scale_colour_Publication() +
  scale_x_continuous(labels = percent) +
  scale_y_continuous(labels = percent) +
  xlim(0, 0.45) + ylim(0, 0.45) +
  labs(x = "True reporting rate", y = "Estimated reporting rate (posterior median)",
       color = "Province", tag = "B") +
  theme_Publication(base_size = 7) +
  theme(legend.position = "none", strip.text = element_text(size = 6))

# Panel C: RMSE
fig1c <- bind_rows(
  foi_summary %>% select(scenario, rmse) %>% mutate(parameter = "FOI"),
  rho_summary %>% select(scenario, rmse = relative_rmse) %>%
    mutate(parameter = "Reporting rate"),
  seroprev_summary_2024 %>% select(scenario, rmse) %>%
    mutate(parameter = "Seroprevalence")
) %>%
  mutate(parameter = factor(parameter,
                             levels = c("FOI", "Reporting rate", "Seroprevalence"))) %>%
  ggplot(aes(x = scenario, y = rmse, fill = parameter)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = c("FOI" = "#386cb0", "Reporting rate" = "#fdb462",
                                "Seroprevalence" = "#7fc97f")) +
  facet_wrap(~parameter, scales = "free_y") +
  labs(x = "Scenario", y = "RMSE", fill = NULL, tag = "C") +
  theme_Publication(base_size = 8) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7),
        legend.position = "none")

# Panel D: Coverage
fig1d <- bind_rows(
  foi_summary %>% select(scenario, coverage) %>% mutate(parameter = "FOI"),
  rho_summary %>% select(scenario, coverage) %>% mutate(parameter = "Reporting rate"),
  seroprev_summary_2024 %>% select(scenario, coverage) %>%
    mutate(parameter = "Seroprevalence")
) %>%
  mutate(parameter = factor(parameter,
                             levels = c("FOI", "Reporting rate", "Seroprevalence"))) %>%
  ggplot(aes(x = scenario, y = coverage, fill = parameter)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_hline(yintercept = 95, linetype = "dashed", color = "red", linewidth = 0.5) +
  scale_fill_manual(values = c("FOI" = "#386cb0", "Reporting rate" = "#fdb462",
                                "Seroprevalence" = "#7fc97f")) +
  facet_wrap(~parameter) +
  ylim(0, 100) +
  labs(x = "Scenario", y = "Coverage (%)", fill = NULL, tag = "D") +
  theme_Publication(base_size = 8) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7),
        legend.position = "none")

fig1 <- (fig1a | fig1b) / fig1_legend / (fig1c | fig1d) +
  plot_layout(heights = c(1, 0.1, 0.6))

ggsave("figures/supplementary/figS2_parameter_recovery_sero2014.pdf",
       fig1, width = 18.4, height = 11, dpi = 600, units = "cm")
ggsave("figures/supplementary/figS2_parameter_recovery_sero2014.png",
       fig1, width = 18.4, height = 11, dpi = 600, units = "cm")
cat("Figure S2 saved.\n")

#### poster
fig_poster_synthetic <- (fig1c + labs(tag=NULL) + theme_Publication(base_size = 15) +
                           theme(axis.text.x = element_text(angle = 90, hjust = 1),
                                 legend.position = "none")  | 
                           fig1d + labs(tag=NULL) + theme_Publication(base_size = 15) +
                           theme(axis.text.x = element_text(angle = 90, hjust = 1),
                                 legend.position = "none"))
ggsave("figures/main/fig_poster_synthetic.jpg",
       fig_poster_synthetic, width = 27.81, height = 8.5, dpi = 600, units = "cm")

#==============================================================================
# 8. FIGURE 2: TEMPORAL CONVERGENCE & VALIDATION
#==============================================================================

cat("Building Figure 2...\n")

# Panel A: Temporal RMSE
fig2a <- seroprev_rmse_by_year %>%
  ggplot(aes(x = year, y = rmse, color = as.character(scenario))) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.5) +
  scale_colour_Publication() +
  scale_x_continuous(breaks = c(2016, 2018, 2020, 2022, 2024)) +
  annotate("rect", xmin = 2020, xmax = 2024, ymin = -Inf, ymax = Inf,
           fill = "gray90", alpha = 0.3) +
  labs(x = "Year", y = "RMSE (Seroprevalence, age 9)", color = "Scenario", tag = "A") +
  theme_Publication(base_size = 8) +
  theme(legend.position = "bottom", legend.key.size = unit(0.3, "cm"))

# Panel B: Seroprevalence scatter at ages 5, 9, 15 in 2024
fig2b <- seroprev_validation_all_ages %>%
  filter(year == 2024, age %in% c(5, 9, 15)) %>%
  mutate(
    scenario_label = factor(scenario, levels = scenario_levels,
                             labels = scenario_facet_labels),
    age_label      = factor(age, levels = c(5, 9, 15),
                             labels = c("Age 5", "Age 9", "Age 15"))
  ) %>%
  ggplot(aes(x = true_seroprev, y = seroprev_median, color = age_label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "gray40", linewidth = 0.4) +
  geom_linerange(aes(ymin = seroprev_q5, ymax = seroprev_q95),
                 alpha = 0.3, linewidth = 0.4) +
  geom_point(alpha = 0.7, size = 1.2) +
  facet_wrap(~scenario_label, nrow = 2, ncol = 4) +
  scale_color_manual(values = c("Age 5" = "#386cb0", "Age 9" = "#fdb462",
                                 "Age 15" = "#7fc97f")) +
  scale_x_continuous(labels = percent) +
  scale_y_continuous(labels = percent) +
  labs(x = "True seroprevalence",
       y = "Estimated seroprevalence (posterior median)",
       color = NULL, tag = "B") +
  theme_Publication(base_size = 7) +
  theme(strip.text = element_text(size = 6), legend.position = "bottom",
        legend.key.size = unit(0.3, "cm"))

# Panel C: Covariate coefficient recovery
fig2c <- covariate_validation_all %>%
  select(scenario, param_label, type, median, q5, q95, true_value) %>%
  mutate(estimate_type = "Estimated") %>%
  bind_rows(
    covariate_validation_all %>%
      select(param_label, type, true_value) %>% distinct() %>%
      mutate(scenario = "True value", median = true_value,
             q5 = true_value, q95 = true_value, estimate_type = "True")
  ) %>%
  mutate(scenario = factor(scenario,
                            levels = c("S1", "S2", "S3", "S4", "True value"))) %>%
  ggplot(aes(x = param_label, y = median, color = scenario, shape = estimate_type)) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
  geom_point(position = position_dodge(0.7), size = 2.5) +
  geom_errorbar(aes(ymin = q5, ymax = q95), width = 0.3,
                position = position_dodge(0.7), linewidth = 0.4) +
  facet_wrap(~type, scales = "free_x", nrow = 1) +
  scale_color_manual(values = c("S1" = "#386cb0", "S2" = "#fdb462",
                                 "S3" = "#7fc97f", "S4" = "#ef3b2c",
                                 "True value" = "black")) +
  scale_shape_manual(values = c("Estimated" = 16, "True" = 17), guide = "none") +
  labs(x = NULL, y = "Coefficient estimate", color = NULL, tag = "C") +
  theme_Publication(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom", strip.text = element_text(size = 7))

fig2 <- fig2a / fig2b / fig2c + plot_layout(heights = c(0.8, 1.2, 0.8))

ggsave("figures/supplementary/figS3_sero_covariate_recovery_sero2014.pdf",
       fig2, width = 18.4, height = 22, dpi = 600, units = "cm")
ggsave("figures/supplementary/figS3_sero_covariate_recovery_sero2014.png",
       fig2, width = 18.4, height = 22, dpi = 600, units = "cm")
cat("Figure S3 saved.\n")

cat("\nDone. Outputs in figures/supplementary/.\n")

#### poster
fig_poster_synthetic2 <- fig2c + facet_wrap(~type, scales = "free", ncol = 1) + labs(tag=NULL) +
  theme_Publication(base_size = 15) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom")

ggsave("figures/main/fig_poster_synthetic2.jpg",
       fig_poster_synthetic2, width = 13.915, height = 16, dpi = 600, units = "cm")

fig_poster_synthetic3 <- fig2a + labs(tag=NULL, y="RMSE (sero age 9)") +
  theme_Publication(base_size = 15)

ggsave("figures/main/fig_poster_synthetic3.jpg",
       fig_poster_synthetic3, width = 13.915, height = 8, dpi = 600, units = "cm")

#==============================================================================
# SAVE SUMMARIES FOR 3-WAY COMPARISON FIGURE
#==============================================================================

saveRDS(list(
  sero_condition        = "Seroprevalence 2014",
  foi_summary           = foi_summary %>% select(scenario, rmse, coverage),
  rho_summary           = rho_summary %>% select(scenario, rmse = relative_rmse, coverage),
  seroprev_summary_2024 = seroprev_summary_2024 %>% select(scenario, rmse, coverage),
  seroprev_rmse_by_year = seroprev_rmse_by_year
), "output/validation_summaries_sero2014.rds")

cat("Summaries saved to output/validation_summaries_sero2014.rds\n")
