#==============================================================================
# CrI WIDTH ANALYSIS
# Calibration check: wide intervals vs overconfident posteriors
#==============================================================================
#
# Purpose: Determine whether S4's 100% coverage reflects good calibration
# or just wide intervals, and whether S1-S3 under-coverage reflects
# overconfident posteriors.
#
# For each scenario (S1-S4, with/without covariates) and each parameter class
# (FOI, reporting rate, seroprevalence at age 9 in 2024), compute per unit:
#   cri_width = q95 - q5
#   bias      = median - true_value
#   coverage  = (true_value >= q5) & (true_value <= q95)
#
# POST-PROCESSING ONLY — does not re-fit any models or overwrite existing files.
#
# Outputs (new files only):
#   figures/exploratory/cri_width_analysis.pdf / .png   — summary 3×3 grid
#   figures/exploratory/cri_width_distribution.pdf / .png — width distributions
#
#==============================================================================

#==============================================================================
# 0. SETUP
#==============================================================================

library(tidyverse)
library(posterior)
library(patchwork)

source("script/00-functions.R")

# Scenario metadata
scenario_levels <- c("S1", "S1-nc", "S2", "S2-nc", "S3", "S3-nc", "S4", "S4-nc")
scenario_num_map <- c(S1 = 1, `S1-nc` = 1, S2 = 2, `S2-nc` = 2,
                       S3 = 3, `S3-nc` = 3, S4 = 4, `S4-nc` = 4)
has_cov_map <- c(S1 = TRUE, `S1-nc` = FALSE, S2 = TRUE, `S2-nc` = FALSE,
                  S3 = TRUE, `S3-nc` = FALSE, S4 = TRUE, `S4-nc` = FALSE)

#==============================================================================
# 1. LOAD DATA
#==============================================================================

cat("Loading true parameters and model fits...\n")

synthetic_data_complete <- readRDS("output/synthetic_dengue_data_all_scenarios.rds")

# True parameters (shared across scenarios — same DGP)
true_foi_all <- synthetic_data_complete$true_params$district_foi    # district_id, province_id, year_idx, year, lam_t
true_rho_all <- synthetic_data_complete$true_params$reporting_params # district_id, province_id, rho

fits <- list(
  S1      = readRDS("output/fits/synthetic/fit_proper_scenario_1.rds"),
  S2      = readRDS("output/fits/synthetic/fit_proper_scenario_2.rds"),
  S3      = readRDS("output/fits/synthetic/fit_proper_scenario_3.rds"),
  S4      = readRDS("output/fits/synthetic/fit_proper_scenario_4.rds"),
  `S1-nc` = readRDS("output/fits/synthetic/fit_proper_scenario_1_nocovariates.rds"),
  `S2-nc` = readRDS("output/fits/synthetic/fit_proper_scenario_2_nocovariates.rds"),
  `S3-nc` = readRDS("output/fits/synthetic/fit_proper_scenario_3_nocovariates.rds"),
  `S4-nc` = readRDS("output/fits/synthetic/fit_proper_scenario_4_nocovariates.rds")
)

cat("Loaded.\n")

#==============================================================================
# 2. HELPER: FOI CALIBRATION (from summary — no draw loading needed)
#==============================================================================

compute_foi_calibration <- function(fit, scenario_name) {
  fit$summary %>%
    filter(grepl("^lam_t\\[", variable)) %>%
    mutate(
      indices = str_remove_all(str_extract(variable, "\\[.*\\]"), "[\\[\\]]")
    ) %>%
    separate(indices, into = c("district_id", "year_idx"), sep = ",", convert = TRUE) %>%
    select(district_id, year_idx, median, q5, q95) %>%
    left_join(
      true_foi_all %>% select(district_id, year_idx, true_val = lam_t),
      by = c("district_id", "year_idx")
    ) %>%
    filter(!is.na(true_val)) %>%
    transmute(
      district_id, year_idx,
      cri_width = q95 - q5,
      bias      = median - true_val,
      covered   = (true_val >= q5) & (true_val <= q95),
      scenario  = scenario_name,
      param     = "FOI (λ)"
    )
}

#==============================================================================
# 3. HELPER: RHO CALIBRATION (from summary)
#==============================================================================

compute_rho_calibration <- function(fit, scenario_name) {
  fit$summary %>%
    filter(grepl("^rho\\[", variable)) %>%
    mutate(district_id = as.integer(str_extract(variable, "\\d+"))) %>%
    select(district_id, median, q5, q95) %>%
    left_join(
      true_rho_all %>% select(district_id, true_val = rho),
      by = "district_id"
    ) %>%
    filter(!is.na(true_val)) %>%
    transmute(
      district_id,
      cri_width = q95 - q5,
      bias      = median - true_val,
      covered   = (true_val >= q5) & (true_val <= q95),
      scenario  = scenario_name,
      param     = "Reporting Rate (ρ)"
    )
}

#==============================================================================
# 4. HELPER: SEROPREVALENCE AT AGE 9, YEAR 2024 (from draws)
#
# For age 9 in year 2024: birth year = 2015, exposure years = 2016-2024
# (year_idx 1-9 in the surveillance period). All exposure years fall within
# the surveillance window, so no historical draws are needed.
#
# True value: 1 - exp(-4 * sum(true_lam_t[d, year_idx 1:9]))
#==============================================================================

# Pre-compute true seroprevalence at age 9 in year 2024 (same for all scenarios)
true_sero9 <- true_foi_all %>%
  filter(year_idx %in% 1:9) %>%
  group_by(district_id) %>%
  summarise(cum_foi = sum(lam_t), .groups = "drop") %>%
  mutate(true_val = 1 - exp(-4 * cum_foi))

compute_sero9_calibration <- function(fit, scenario_name) {
  nD    <- nrow(true_sero9)
  draws <- fit$draws  # use all draws for deterministic, stable estimates

  sero9_post <- map_dfr(seq_len(nD), function(d) {
    # lam_t[d, 1:9] covers exposure years 2016-2024 for age 9 in 2024
    foi_mat <- sapply(1:9, function(yr) {
      as.vector(draws[, , paste0("lam_t[", d, ",", yr, "]")])
    })  # n_draws x 9

    sero9 <- 1 - exp(-4 * rowSums(foi_mat))

    tibble(
      district_id = d,
      median = median(sero9),
      q5     = quantile(sero9, 0.05),
      q95    = quantile(sero9, 0.95)
    )
  })

  sero9_post %>%
    left_join(true_sero9 %>% select(district_id, true_val), by = "district_id") %>%
    filter(!is.na(true_val)) %>%
    transmute(
      district_id,
      cri_width = q95 - q5,
      bias      = median - true_val,
      covered   = (true_val >= q5) & (true_val <= q95),
      scenario  = scenario_name,
      param     = "Seroprevalence (age 9, 2024)"
    )
}

#==============================================================================
# 5. RUN FOR ALL SCENARIOS
#==============================================================================

cat("Running calibration analysis for all 8 scenarios...\n")

all_calibration <- map2_dfr(fits, names(fits), function(fit, sc) {
  cat("  Processing", sc, "...\n")
  bind_rows(
    compute_foi_calibration(fit, sc),
    compute_rho_calibration(fit, sc),
    compute_sero9_calibration(fit, sc)
  )
}) %>%
  mutate(
    scenario       = factor(scenario, levels = scenario_levels),
    has_covariates = has_cov_map[as.character(scenario)],
    scenario_num   = scenario_num_map[as.character(scenario)],
    cov_label      = if_else(has_covariates, "With covariates", "Without covariates"),
    param          = factor(param, levels = c("FOI (λ)",
                                               "Reporting Rate (ρ)",
                                               "Seroprevalence (age 9, 2024)"))
  )

cat("All scenarios complete.\n")

#==============================================================================
# 6. SUMMARY TABLE
#==============================================================================

cri_summary <- all_calibration %>%
  group_by(scenario, param, has_covariates, cov_label, scenario_num) %>%
  summarise(
    n             = n(),
    mean_width    = mean(cri_width),
    median_width  = median(cri_width),
    mean_abs_bias = mean(abs(bias)),
    coverage_pct  = mean(covered) * 100,
    .groups       = "drop"
  ) %>%
  mutate(
    scenario = factor(scenario, levels = scenario_levels),
    param    = factor(param, levels = c("FOI (λ)",
                                         "Reporting Rate (ρ)",
                                         "Seroprevalence (age 9, 2024)"))
  )

cat("\n=== CrI Width Analysis Summary ===\n")
print(cri_summary %>% select(scenario, param, mean_width, mean_abs_bias, coverage_pct), n = 30)

#==============================================================================
# 7. PLOT A — 3 x 3 summary grid (mean width, mean |bias|, coverage)
#==============================================================================

summary_long <- cri_summary %>%
  pivot_longer(
    cols = c(mean_width, mean_abs_bias, coverage_pct),
    names_to  = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric = recode(metric,
      mean_width    = "Mean 90% CrI Width",
      mean_abs_bias = "Mean |Bias|",
      coverage_pct  = "Coverage (%)"
    ),
    metric = factor(metric, levels = c("Mean 90% CrI Width", "Mean |Bias|", "Coverage (%)"))
  )

cov_colors <- c("With covariates" = "#386cb0", "Without covariates" = "#fdb462")

# Reference line data: 90% nominal coverage line, only in the Coverage panel
ref_line <- summary_long %>%
  filter(metric == "Coverage (%)") %>%
  distinct(param, metric) %>%
  mutate(yintercept = 90)

p_summary <- ggplot(summary_long, aes(x = scenario, y = value,
                                        color = cov_label, group = cov_label)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.8) +
  geom_hline(data = ref_line, aes(yintercept = yintercept),
             linetype = "dashed", color = "gray40", linewidth = 0.4,
             inherit.aes = FALSE) +
  scale_color_manual(values = cov_colors) +
  labs(x = NULL, y = NULL, color = NULL) +
  theme_Publication(base_size = 11) +
  theme(
    legend.position  = "bottom",
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 7),
    strip.text.x     = element_text(size = 7),
    strip.text.y     = element_text(size = 6.5)
  ) +
  facet_wrap(param ~ metric, scales = "free_y")

#==============================================================================
# 8. PLOT B — distribution of CrI widths (boxplot) per scenario x param
#    Shows whether wider S4 intervals are uniformly wide or skewed
#==============================================================================

p_dist <- ggplot(all_calibration,
                 aes(x = scenario, y = cri_width, fill = cov_label)) +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.4, position = position_dodge(0.7),
               width = 0.6) +
  facet_wrap(~ param, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = cov_colors) +
  labs(x = NULL, y = "90% CrI Width", fill = NULL) +
  theme_Publication(base_size = 8) +
  theme(
    legend.position = "bottom",
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 7),
    strip.text      = element_text(size = 7)
  )

#==============================================================================
# 9. SAVE
#==============================================================================

dir.create("figures/exploratory", showWarnings = FALSE, recursive = TRUE)

ggsave("figures/supplementary/figS1_cri_width_analysis.pdf",
       p_summary, width = 18.4, height = 14, units = "cm")
ggsave("figures/supplementary/figS1_cri_width_analysis.png",
       p_summary, width = 18.4, height = 14, units = "cm", dpi = 300)

ggsave("figures/exploratory/cri_width_distribution.pdf",
       p_dist, width = 12, height = 18, units = "cm")
ggsave("figures/exploratory/cri_width_distribution.png",
       p_dist, width = 12, height = 18, units = "cm", dpi = 300)

cat("\nSaved:\n")
cat("  figures/supplementary/figS1_cri_width_analysis.pdf / .png\n")
cat("  figures/exploratory/cri_width_distribution.pdf / .png\n")
