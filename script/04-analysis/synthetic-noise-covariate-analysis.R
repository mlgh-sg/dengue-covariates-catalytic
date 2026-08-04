#==============================================================================
# NOISE COVARIATE ROBUSTNESS ANALYSIS
#==============================================================================
#
# Tests that the model correctly assigns a coefficient near zero to an
# uncorrelated (white noise) district-level FOI covariate, while recovering
# the original 3 real covariate coefficients and 2 reporting coefficients
# accurately. Runs across 4 data scenarios (S1-S4) and 3 seroprevalence
# conditions (none, 2014, 2019).
#
# Inputs:
#   output/fits/synthetic/noise/fit_proper_scenario_{N}_noise{_sero2014|_sero2019}.rds
#   output/synthetic_dengue_data_all_scenarios.rds
#
# Outputs:
#   figures/supplementary/figS7_noise_covariate_robustness.pdf
#   figures/supplementary/figS7_noise_covariate_robustness.png
#==============================================================================

library(tidyverse)
library(patchwork)

source("script/00-functions.R")

#==============================================================================
# 1. LOAD DATA
#==============================================================================

cat("Loading true parameters...\n")
synthetic_data_complete <- readRDS("output/synthetic_dengue_data_all_scenarios.rds")

cat("Loading noise model fits...\n")
fits_noise <- list(
  nosero = list(
    S1 = readRDS("output/fits/synthetic/noise/fit_proper_scenario_1_noise.rds"),
    S2 = readRDS("output/fits/synthetic/noise/fit_proper_scenario_2_noise.rds"),
    S3 = readRDS("output/fits/synthetic/noise/fit_proper_scenario_3_noise.rds"),
    S4 = readRDS("output/fits/synthetic/noise/fit_proper_scenario_4_noise.rds")
  ),
  sero2014 = list(
    S1 = readRDS("output/fits/synthetic/noise/fit_proper_scenario_1_noise_sero2014.rds"),
    S2 = readRDS("output/fits/synthetic/noise/fit_proper_scenario_2_noise_sero2014.rds"),
    S3 = readRDS("output/fits/synthetic/noise/fit_proper_scenario_3_noise_sero2014.rds"),
    S4 = readRDS("output/fits/synthetic/noise/fit_proper_scenario_4_noise_sero2014.rds")
  ),
  sero2019 = list(
    S1 = readRDS("output/fits/synthetic/noise/fit_proper_scenario_1_noise_sero2019.rds"),
    S2 = readRDS("output/fits/synthetic/noise/fit_proper_scenario_2_noise_sero2019.rds"),
    S3 = readRDS("output/fits/synthetic/noise/fit_proper_scenario_3_noise_sero2019.rds"),
    S4 = readRDS("output/fits/synthetic/noise/fit_proper_scenario_4_noise_sero2019.rds")
  )
)

cat("All fits loaded.\n")

#==============================================================================
# 2. DEFINE COVARIATE LABELS AND TRUE VALUES
#==============================================================================

# True values from synthetic data generation (alpha_X_dist[4] = 0 by construction)
true_covariates <- tibble(
  parameter = c(
    "alpha_X_prov[1]", "alpha_X_prov[2]",
    "alpha_X_dist[1]", "alpha_X_dist[2]", "alpha_X_dist[3]", "alpha_X_dist[4]",
    "alpha_surv_prov", "alpha_surv_dist"
  ),
  param_label = c(
    "Rainfall\n(prov)", "Temperature\n(prov)",
    "Urbanisation\n(dist)", "Pop. density\n(dist)", "Humidity\n(dist)", "Noise\n(dist)",
    "Surveillance\n(prov)", "Surveillance\n(dist)"
  ),
  true_value = c(
    synthetic_data_complete$true_params$alpha_X_prov[1],
    synthetic_data_complete$true_params$alpha_X_prov[2],
    synthetic_data_complete$true_params$alpha_X_dist[1],
    synthetic_data_complete$true_params$alpha_X_dist[2],
    synthetic_data_complete$true_params$alpha_X_dist[3],
    0,  # noise covariate: true coefficient is zero
    synthetic_data_complete$true_params$alpha_surv_prov,
    synthetic_data_complete$true_params$alpha_surv_dist
  ),
  type = c("FOI", "FOI", "FOI", "FOI", "FOI", "FOI", "Reporting", "Reporting"),
  is_noise = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE)
)

# Fix x-axis ordering: province covariates first, then district (real then noise), then reporting
param_order <- true_covariates$param_label

#==============================================================================
# 3. EXTRACT COEFFICIENTS FROM ALL 12 FITS
#==============================================================================

cat("Extracting covariate coefficients...\n")

sero_conditions <- c("nosero", "sero2014", "sero2019")
scenarios       <- c("S1", "S2", "S3", "S4")

coef_list <- list()

for (sero in sero_conditions) {
  for (scenario in scenarios) {

    fit_summary <- fits_noise[[sero]][[scenario]]$summary

    estimates <- fit_summary %>%
      filter(variable %in% true_covariates$parameter) %>%
      select(parameter = variable, median, q5, q95) %>%
      left_join(true_covariates, by = "parameter") %>%
      mutate(
        scenario = scenario,
        sero     = sero
      )

    coef_list[[paste(sero, scenario, sep = "_")]] <- estimates
  }
}

coef_all <- bind_rows(coef_list) %>%
  mutate(
    scenario = factor(scenario, levels = scenarios),
    sero     = factor(sero, levels = sero_conditions,
                      labels = c("No seroprevalence", "Seroprevalence 2014", "Seroprevalence 2019")),
    param_label = factor(param_label, levels = param_order),
    estimate_type = "Estimated"
  )

# Add true value rows (one per covariate, shared across scenarios)
true_rows <- true_covariates %>%
  cross_join(tibble(sero = factor(levels(coef_all$sero), levels = levels(coef_all$sero)))) %>%
  mutate(
    scenario      = "True value",
    median        = true_value,
    q5            = true_value,
    q95           = true_value,
    estimate_type = "True",
    param_label   = factor(param_label, levels = param_order)
  )

coef_combined <- bind_rows(coef_all, true_rows) %>%
  mutate(scenario = factor(scenario, levels = c(scenarios, "True value")))

#==============================================================================
# 4. BUILD FIGURE
#==============================================================================

cat("Building figure...\n")

scenario_colours <- c(
  "S1"         = "#386cb0",
  "S2"         = "#fdb462",
  "S3"         = "#7fc97f",
  "S4"         = "#ef3b2c",
  "True value" = "black"
)

make_panel <- function(data, sero_label, tag) {

  # Shade only the Noise column, only in the FOI facet.
  # Using geom_rect with typed data (type == "FOI") so the Reporting facet's
  # x-axis is not expanded by the rect coordinates.
  noise_x    <- which(param_order == "Noise\n(dist)")
  shade_data <- data.frame(type = "FOI",
                           xmin = noise_x - 0.5, xmax = noise_x + 0.5,
                           ymin = -Inf,           ymax = Inf)

  ggplot(data, aes(x = param_label, y = median, color = scenario, shape = estimate_type)) +
    geom_rect(data = shade_data,
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              inherit.aes = FALSE, fill = "grey90", alpha = 0.6) +
    geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.3) +
    geom_point(position = position_dodge(width = 0.7), size = 2) +
    geom_errorbar(aes(ymin = q5, ymax = q95), width = 0.25,
                  position = position_dodge(width = 0.7), linewidth = 0.35) +
    facet_wrap(~type, nrow = 1, scales = "free_x") +
    scale_color_manual(values = scenario_colours) +
    scale_shape_manual(values = c("Estimated" = 16, "True" = 17), guide = "none") +
    theme_Publication(base_size = 8) +
    labs(
      x     = NULL,
      y     = "Coefficient estimate",
      color = NULL,
      tag   = tag,
      title = sero_label
    ) +
    theme(
      axis.text.x  = element_text(angle = 45, hjust = 1, size = 6.5),
      legend.position = "bottom",
      strip.text   = element_text(size = 7),
      plot.title   = element_text(size = 8, face = "bold", hjust = 0),
      plot.tag     = element_text(size = 9, face = "bold")
    )
}

panel_A <- make_panel(
  filter(coef_combined, sero == "No seroprevalence"),
  "A  No seroprevalence", tag = NULL
)

panel_B <- make_panel(
  filter(coef_combined, sero == "Seroprevalence 2014"),
  "B  Seroprevalence 2014", tag = NULL
)

panel_C <- make_panel(
  filter(coef_combined, sero == "Seroprevalence 2019"),
  "C  Seroprevalence 2019", tag = NULL
)

# Stack panels; collect shared legend from bottom panel
fig <- panel_A / panel_B / panel_C +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

#==============================================================================
# 5. SAVE
#==============================================================================

ggsave("figures/supplementary/figS7_noise_covariate_robustness.pdf", fig,
       width = 18.4, height = 20, dpi = 300, units = "cm")

ggsave("figures/supplementary/figS7_noise_covariate_robustness.png", fig,
       width = 18.4, height = 20, dpi = 300, units = "cm")

cat("Saved figures/supplementary/figS7_noise_covariate_robustness.pdf/.png\n")
