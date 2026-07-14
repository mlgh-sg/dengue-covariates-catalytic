#==============================================================================
# NULL MODEL COMPARISON — REAL DATA
#==============================================================================
#
# Compares the null / straw-man model (no spatial structure) against the main
# hierarchical model to demonstrate that district-level heterogeneity in FOI
# and reporting rate is real and necessary.
#
# NULL MODEL: single national FOI trajectory + single reporting rate for all
# districts (no AR(2), no covariates, no district random effects).
#
# THREE COMPARISONS:
# ------------------
# A1. Posterior predictive fit — RMSE and 90% CrI coverage by province
#     (null_nosero vs case-data-only vs full model)
# A2. FOI spatial heterogeneity — distribution of district FOI across years
#     (null: identical across districts vs full: district-specific)
# A2b.Reporting rate heterogeneity — range of rho[d] under full model
#     vs single value under null
# A4. LOO/ELPD comparison — in-R log-likelihood computation for null model,
#     combined with existing LOO results for the 4 main models
#
# OUTPUTS:
# --------
# figures/supplementary/figS_null_A1_fit_comparison.pdf/png
# figures/supplementary/figS_null_A2_foi_heterogeneity.pdf/png
# figures/supplementary/figS_null_A2b_rho_heterogeneity.pdf/png
# figures/supplementary/figS_null_A4_elpd_comparison.pdf/png
# output/tables/null_model_rmse_comparison.csv
# output/tables/null_model_loo_comparison.csv
#
#==============================================================================

#==============================================================================
# 0. SETUP
#==============================================================================

library(tidyverse)
library(posterior)
library(patchwork)
library(loo)

source("script/00-functions.R")

# Province order: west to east
province_order <- c(
  "BANTEN", "DKI JAKARTA", "JAWA BARAT",
  "JAWA TENGAH", "DAERAH ISTIMEWA YOGYAKARTA", "JAWA TIMUR", "BALI"
)
province_short <- c(
  "BANTEN"                       = "Banten",
  "DKI JAKARTA"                  = "Jakarta",
  "JAWA BARAT"                   = "West Java",
  "JAWA TENGAH"                  = "Central Java",
  "DAERAH ISTIMEWA YOGYAKARTA"   = "Yogyakarta",
  "JAWA TIMUR"                   = "East Java",
  "BALI"                         = "Bali"
)

years_data <- 2016:2024

#==============================================================================
# 1. LOAD DATA AND MODEL FITS
#==============================================================================

cat("Loading data and model fits...\n")

# Stan data — null model accepts the same data object (unused fields ignored)
stan_data_sero   <- readRDS("data/stan/real/stan_data_hierarchical_covariates_all_java_bali_seroprevalence.rds")
stan_data_nosero <- readRDS("data/stan/real/stan_data_hierarchical_covariates_all_java_bali_noseroprevalence.rds")

# Null model fits
fit_null_sero   <- readRDS("output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence_null.rds")
fit_null_nosero <- readRDS("output/fits/real/fit_proper_model_covariates_java_bali_noseroprevalence_null.rds")

# Main model fits for comparison
fit_full        <- readRDS("output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds")
fit_nosero        <- readRDS("output/fits/real/fit_proper_model_covariates_java_bali_noseroprevalence.rds")
fit_nocov        <- readRDS("output/fits/real/fit_proper_model_nocovariates_java_bali_seroprevalence.rds")
fit_caseonly    <- readRDS("output/fits/real/fit_proper_model_nocovariates_java_bali_noseroprevalence.rds")

cat("Fits loaded.\n")

# District–province lookup
nD_total    <- stan_data_sero$nD_total
province_idx <- stan_data_sero$province_idx  # integer index per district

# Map integer province index to province name (order follows stan_data province list)
provinces_name <- c(
  "DKI JAKARTA", "JAWA BARAT", "JAWA TENGAH",
  "DAERAH ISTIMEWA YOGYAKARTA", "JAWA TIMUR", "BANTEN", "BALI"
)
district_province <- tibble(
  district_id  = 1:nD_total,
  province_int = province_idx
) %>%
  mutate(province = provinces_name[province_int])

#==============================================================================
# 2. A1 — POSTERIOR PREDICTIVE FIT COMPARISON
#
# Metric: RMSE(Ecases_total vs observed cases_total, aggregated over all
#         districts within a province and all years).
# Coverage: % of observed totals falling within posterior 90% CrI of
#           cases_pred_total[d, t].
#==============================================================================

cat("Computing posterior predictive fit comparison (A1)...\n")

#' Compute per-district RMSE and 90% CrI coverage for total cases
#'
#' Uses posterior median of Ecases_total for RMSE and cases_pred_total
#' quantiles for coverage.
#'
#' @param fit CmdStan fit object
#' @param stan_d Stan data list
#' @param model_label Character label for the model
#' @return Tibble with district-year RMSE and coverage columns
compute_fit_metrics <- function(fit, stan_d, model_label) {

  nD <- stan_d$nD_total
  nT <- stan_d$nT_total
  age_strat <- stan_d$age_stratified

  results <- list()

  for (d in 1:nD) {
    for (t in 1:nT) {

      # Use Ecases_total for aggregate and Ecases sum for age-stratified
      if (age_strat[d, t] == -1) next  # missing, skip

      obs <- if (age_strat[d, t] == 0) {
        stan_d$cases_total[d, t]
      } else {
        sum(stan_d$cases_by_age[d, t, 1:stan_d$nA[d]])
      }

      # Expected cases (median)
      ecases_summary <- fit$summary %>%
        filter(variable == paste0("Ecases_total[", d, ",", t, "]")) %>%
        select(median, q5, q95)

      if (nrow(ecases_summary) == 0) next

      results[[paste(d, t, sep = "_")]] <- tibble(
        district_id = d,
        year        = years_data[t],
        model       = model_label,
        observed    = obs,
        predicted   = ecases_summary$median,
        pred_lo     = ecases_summary$q5,
        pred_hi     = ecases_summary$q95,
        se          = (ecases_summary$median - obs)^2,
        in_ci       = obs >= ecases_summary$q5 & obs <= ecases_summary$q95
      )
    }
  }

  bind_rows(results)
}

# Compute for five models
cat("  Null model (no seroprevalence)...\n")
fit_metrics_null <- compute_fit_metrics(fit_null_nosero, stan_data_nosero, "Null model")

cat("  Case data only...\n")
fit_metrics_caseonly <- compute_fit_metrics(fit_caseonly, stan_data_nosero, "Case data only")

cat("  Full model...\n")
fit_metrics_full <- compute_fit_metrics(fit_full, stan_data_sero, "Full model")

cat("  No seroprevalence...\n")
fit_metrics_nosero <- compute_fit_metrics(fit_nosero, stan_data_nosero, "No seroprevalence")

cat("  No covariates...\n")
fit_metrics_nocov <- compute_fit_metrics(fit_nocov, stan_data_sero, "No covariates")

# Combine and join province names
fit_metrics_all <- bind_rows(fit_metrics_null, fit_metrics_caseonly, fit_metrics_full, 
                             fit_metrics_nosero, fit_metrics_nocov) %>%
  left_join(district_province, by = "district_id") %>%
  mutate(
    province_label = province_short[province],
    province_label = factor(province_label, levels = province_short[province_order])
  )

# Summary by province
fit_rmse_by_prov <- fit_metrics_all %>%
  group_by(model, province_label) %>%
  summarise(
    rmse     = sqrt(mean(se, na.rm = TRUE)),
    coverage = mean(in_ci, na.rm = TRUE) * 100,
    .groups  = "drop"
  ) %>%
  mutate(
    model = factor(model, levels = c("Null model", "Full model", "No seroprevalence", "No covariates", "Case data only"))
  )

# Overall summary
fit_rmse_overall <- fit_metrics_all %>%
  group_by(model) %>%
  summarise(
    rmse     = sqrt(mean(se, na.rm = TRUE)),
    coverage = mean(in_ci, na.rm = TRUE) * 100,
    .groups  = "drop"
  )

cat("Fit metrics summary:\n")
print(fit_rmse_overall)

# Save table
write_csv(fit_rmse_by_prov, "output/tables/null_model_rmse_comparison.csv")
cat("Saved: output/tables/null_model_rmse_comparison.csv\n")

# Figure A1a: RMSE by province
fig_A1a <- fit_rmse_by_prov %>%
  ggplot(aes(x = province_label, y = rmse, fill = model)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.65) +
  scale_fill_manual(
    values = c(
      "Null model"     = "#ef3b2c",
      "Case data only" = "#fdb462",
      "Full model"     = "#386cb0"
    ),
    name = NULL
  ) +
  theme_Publication(base_size = 8) +
  theme(
    axis.text.x    = element_text(angle = 30, hjust = 1),
    legend.position = "bottom"
  ) +
  labs(
    x = NULL,
    y = "RMSE (cases)"
  )

# Figure A1b: 90% CrI coverage by province
fig_A1b <- fit_rmse_by_prov %>%
  ggplot(aes(x = province_label, y = coverage, fill = model)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.65) +
  geom_hline(yintercept = 90, linetype = "dashed", colour = "gray40", linewidth = 0.5) +
  scale_fill_manual(
    values = c(
      "Null model"     = "#ef3b2c",
      "Case data only" = "#fdb462",
      "Full model"     = "#386cb0"
    ),
    name = NULL
  ) +
  scale_y_continuous(limits = c(0, 100)) +
  theme_Publication(base_size = 8) +
  theme(
    axis.text.x    = element_text(angle = 30, hjust = 1),
    legend.position = "bottom"
  ) +
  labs(
    x = NULL,
    y = "90% CrI coverage (%)"
  )

fig_A1 <- fig_A1a + fig_A1b +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave("figures/supplementary/figS_null_A1_fit_comparison.pdf",
       fig_A1, width = 18.4, height = 9, units = "cm")
ggsave("figures/supplementary/figS_null_A1_fit_comparison.png",
       fig_A1, width = 18.4, height = 9, units = "cm", dpi = 300)
cat("Saved: figS_null_A1_fit_comparison\n")

#==============================================================================
# 3. A2 — FOI SPATIAL HETEROGENEITY
#
# Compares the distribution of district FOI estimates in a given year across
# the full model (128 distinct values) vs. null model (identical across all
# districts by construction).
#==============================================================================

cat("Computing FOI heterogeneity (A2)...\n")

# Extract lam_t[d, t] summaries for all districts and years
extract_lam_t_summaries <- function(fit, model_label) {
  fit$summary %>%
    filter(grepl("^lam_t\\[", variable)) %>%
    mutate(
      indices     = str_remove_all(str_extract(variable, "\\[.*\\]"), "[\\[\\]]"),
      district_id = as.integer(str_split_fixed(indices, ",", 2)[, 1]),
      year_idx    = as.integer(str_split_fixed(indices, ",", 2)[, 2]),
      year        = years_data[year_idx],
      model       = model_label
    ) %>%
    select(district_id, year, model, median, q5, q95)
}

lam_t_null <- extract_lam_t_summaries(fit_null_sero, "Null model")
lam_t_full <- extract_lam_t_summaries(fit_full,      "Full model")

# Combine and join province labels
lam_t_all <- bind_rows(lam_t_null, lam_t_full) %>%
  left_join(district_province, by = "district_id") %>%
  mutate(
    province_label = province_short[province],
    province_label = factor(province_label, levels = province_short[province_order]),
    model          = factor(model, levels = c("Null model", "Full model"))
  )

# Heterogeneity summary: SD and CV of district FOI per year
foi_heterogeneity <- lam_t_all %>%
  group_by(model, year) %>%
  summarise(
    mean_foi = mean(median),
    sd_foi   = sd(median),
    cv_foi   = sd(median) / mean(median),
    range_foi = max(median) - min(median),
    .groups  = "drop"
  )

cat("FOI heterogeneity across districts (median of posterior medians):\n")
print(foi_heterogeneity)

# Figure A2a: District FOI violin by model, faceted by year
# Use a subset of years to keep figure readable (2016, 2019, 2022, 2024)
years_show <- c(2016, 2019, 2022, 2024)

fig_A2a <- lam_t_all %>%
  filter(year %in% years_show) %>%
  mutate(year = factor(year)) %>%
  ggplot(aes(x = year, y = median * 100, fill = model)) +
  geom_violin(scale = "width", alpha = 0.8, linewidth = 0.3,
              position = position_dodge(width = 0.8)) +
  scale_fill_manual(
    values = c("Null model" = "#ef3b2c", "Full model" = "#386cb0"),
    name = NULL
  ) +
  theme_Publication(base_size = 8) +
  theme(legend.position = "bottom") +
  labs(
    x = "Year",
    y = "District FOI (%)"
  )

# Figure A2b: SD of FOI across districts over time
fig_A2b <- foi_heterogeneity %>%
  ggplot(aes(x = year, y = sd_foi * 100, colour = model, linetype = model)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_colour_manual(
    values = c("Null model" = "#ef3b2c", "Full model" = "#386cb0"),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c("Null model" = "dashed", "Full model" = "solid"),
    name = NULL
  ) +
  theme_Publication(base_size = 8) +
  theme(legend.position = "bottom") +
  labs(
    x = "Year",
    y = "SD of district FOI (%)"
  )

fig_A2 <- fig_A2a + fig_A2b +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave("figures/supplementary/figS_null_A2_foi_heterogeneity.pdf",
       fig_A2, width = 18.4, height = 9, units = "cm")
ggsave("figures/supplementary/figS_null_A2_foi_heterogeneity.png",
       fig_A2, width = 18.4, height = 9, units = "cm", dpi = 300)
cat("Saved: figS_null_A2_foi_heterogeneity\n")

#==============================================================================
# 4. A2b — REPORTING RATE HETEROGENEITY
#
# Under the full model: 128 distinct rho[d] values.
# Under the null model: a single baseline_rho_logit → one rho value for all.
#==============================================================================

cat("Computing reporting rate heterogeneity (A2b)...\n")

# Full model: extract rho[d] summaries
rho_full <- fit_full$summary %>%
  filter(grepl("^rho\\[", variable)) %>%
  mutate(
    district_id = as.integer(str_extract(variable, "\\d+")),
    model       = "Full model"
  ) %>%
  select(district_id, model, median, q5, q95)

# Null model: rho[d] is identical for all d — extract baseline_rho_logit
# and back-transform
baseline_rho_null <- fit_null_sero$summary %>%
  filter(variable == "baseline_rho_logit") %>%
  mutate(
    rho_median = plogis(median),
    rho_lo     = plogis(q5),
    rho_hi     = plogis(q95)
  )

null_rho_value <- baseline_rho_null$rho_median

# Combine rho for full model with province labels
rho_full_prov <- rho_full %>%
  left_join(district_province, by = "district_id") %>%
  mutate(
    province_label = province_short[province],
    province_label = factor(province_label, levels = province_short[province_order])
  )

cat(sprintf(
  "Null model single rho: %.3f (%.3f–%.3f)\n",
  null_rho_value, baseline_rho_null$rho_lo, baseline_rho_null$rho_hi
))
cat(sprintf(
  "Full model rho range: %.3f–%.3f\n",
  min(rho_full$median), max(rho_full$median)
))

# Figure A2b: rho distribution by province (full model) + null reference
fig_A2b_rho <- rho_full_prov %>%
  ggplot(aes(x = province_label, y = median * 100)) +
  geom_boxplot(fill = "#a6cee3", colour = "#386cb0", outlier.size = 0.8,
               linewidth = 0.4) +
  geom_jitter(width = 0.15, size = 0.6, alpha = 0.5, colour = "#386cb0") +
  geom_hline(
    yintercept = null_rho_value * 100,
    colour     = "#ef3b2c",
    linetype   = "dashed",
    linewidth  = 0.8
  ) +
  annotate(
    "text",
    x      = 7.3,
    y      = null_rho_value * 100 + 0.5,
    label  = "Null",
    colour = "#ef3b2c",
    size   = 2.5,
    hjust  = 0
  ) +
  theme_Publication(base_size = 8) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  labs(
    x = NULL,
    y = "Reporting rate, ρ (%)"
  )

ggsave("figures/supplementary/figS_null_A2b_rho_heterogeneity.pdf",
       fig_A2b_rho, width = 12, height = 9, units = "cm")
ggsave("figures/supplementary/figS_null_A2b_rho_heterogeneity.png",
       fig_A2b_rho, width = 12, height = 9, units = "cm", dpi = 300)
cat("Saved: figS_null_A2b_rho_heterogeneity\n")

#==============================================================================
# 5. A4 — LOO/ELPD COMPARISON
#
# Computes pointwise log-likelihood for the null (no-sero) model directly
# in R using dnbinom(), then combines with the existing LOO results for the
# 4 main models saved in output/tables/loo_comparison_cases.csv.
#
# Approach: extract posterior draws of Ecases[d,t,a] / Ecases_total[d,t]
# and phi parameters, then compute:
#   log_lik[draw, obs] = dnbinom(y, mu = Ecases_draw, size = phi_draw, log = TRUE)
#
#==============================================================================

cat("Computing LOO for null model (A4)...\n")

# Use the no-sero null model for case-data LOO (same likelihood scope as
# case-data-only model)
stan_d <- stan_data_nosero

# $draws is a stored draws object (not a callable method) — use subset_draws()
# to extract specific variables, then convert to matrix [n_draws × 1]
draws_null <- fit_null_nosero$draws

phi_withage_draws <- as.vector(as_draws_matrix(subset_draws(draws_null, variable = "phi_withage")))
phi_noage_draws   <- as.vector(as_draws_matrix(subset_draws(draws_null, variable = "phi_noage")))
n_draws <- length(phi_withage_draws)

cat(sprintf("  %d posterior draws available\n", n_draws))

# Extract ALL Ecases_total draws at once (nD × nT = 1152 variables, manageable)
# as_draws_matrix returns [n_draws × n_vars] with cols named "Ecases_total[d,t]"
cat("  Extracting Ecases_total draws...\n")
ecases_total_draws <- as_draws_matrix(subset_draws(draws_null, variable = "Ecases_total"))

# Build valid observation list for aggregate districts (age_stratified == 0)
# and age-stratified (age_stratified == 1)
nD <- stan_d$nD_total
nT <- stan_d$nT_total

cat("  Building log-likelihood matrix...\n")

# Collect log-likelihood columns
ll_cols <- list()

# --- Aggregate (cases_total) observations ---
for (d in 1:nD) {
  for (t in 1:nT) {
    if (stan_d$age_stratified[d, t] != 0) next
    obs <- stan_d$cases_total[d, t]
    var_name <- paste0("Ecases_total[", d, ",", t, "]")
    mu_draws <- ecases_total_draws[, var_name]
    mu_draws <- pmax(mu_draws, 1e-6)
    ll_cols[[length(ll_cols) + 1]] <- dnbinom(
      obs, mu = mu_draws, size = phi_noage_draws, log = TRUE
    )
  }
}

# --- Age-stratified observations: use Ecases[d,t,a] ---
# Extract all Ecases draws (larger: nD × nT × nA_max variables)
# Only do this if there are age-stratified districts
n_age_strat <- sum(stan_d$age_stratified == 1)
if (n_age_strat > 0) {
  cat("  Extracting Ecases (age-stratified) draws...\n")
  ecases_draws <- as_draws_matrix(subset_draws(draws_null, variable = "Ecases"))

  for (d in 1:nD) {
    nA_d <- stan_d$nA[d]
    for (t in 1:nT) {
      if (stan_d$age_stratified[d, t] != 1) next
      for (a in 1:nA_d) {
        obs <- stan_d$cases_by_age[d, t, a]
        var_name <- paste0("Ecases[", d, ",", t, ",", a, "]")
        if (!var_name %in% colnames(ecases_draws)) next
        mu_draws <- pmax(ecases_draws[, var_name], 1e-6)
        ll_cols[[length(ll_cols) + 1]] <- dnbinom(
          obs, mu = mu_draws, size = phi_withage_draws, log = TRUE
        )
      }
    }
  }
  rm(ecases_draws)
  gc()
}

# Build [n_draws × n_obs] matrix
ll_matrix_null <- do.call(cbind, ll_cols)
cat(sprintf("  Log-likelihood matrix: %d draws × %d observations\n",
            nrow(ll_matrix_null), ncol(ll_matrix_null)))

# Compute LOO
loo_null <- loo(ll_matrix_null, cores = 4)

cat("\nNull model LOO result:\n")
print(loo_null)

# Clean up large objects
rm(ecases_total_draws, ll_cols, ll_matrix_null)
gc()

# Load existing LOO results for the 4 main models
existing_loo <- read_csv("output/tables/loo_comparison_cases.csv", show_col_types = FALSE)

# Build null model row
null_loo_row <- tibble(
  model       = "Null model",
  elpd_loo    = round(loo_null$estimates["elpd_loo", "Estimate"], 1),
  elpd_loo_se = round(loo_null$estimates["elpd_loo", "SE"], 1),
  p_loo       = round(loo_null$estimates["p_loo", "Estimate"], 1),
  looic       = round(loo_null$estimates["looic", "Estimate"], 1),
  n_bad_k     = sum(loo_null$diagnostics$pareto_k >= 0.7)
)

# Combine all models
loo_all <- bind_rows(existing_loo, null_loo_row) %>%
  arrange(desc(elpd_loo)) %>%
  mutate(delta_elpd = round(elpd_loo - max(elpd_loo), 1))

cat("\nFull LOO comparison including null model:\n")
print(loo_all)

write_csv(loo_all, "output/tables/null_model_loo_comparison.csv")
cat("Saved: output/tables/null_model_loo_comparison.csv\n")

# Figure A4: ELPD comparison bar chart
loo_plot_data <- loo_all %>%
  mutate(
    model = factor(model, levels = rev(c(
      "Null model", "Case data only", "No covariates",
      "No seroprevalence", "Full model"
    ))),
    is_null = model == "Null model"
  )

fig_A4 <- loo_plot_data %>%
  ggplot(aes(
    x     = model,
    y     = delta_elpd,
    fill  = is_null,
    ymin  = delta_elpd - 2 * elpd_loo_se,
    ymax  = delta_elpd + 2 * elpd_loo_se
  )) +
  geom_col(width = 0.6) +
  geom_errorbar(width = 0.25, linewidth = 0.5, colour = "gray30") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "gray40", linewidth = 0.4) +
  coord_flip() +
  scale_fill_manual(
    values = c("TRUE" = "#ef3b2c", "FALSE" = "#386cb0"),
    guide  = "none"
  ) +
  theme_Publication(base_size = 8) +
  labs(
    x = NULL,
    y = "ΔELPD (relative to best model)"
  )

ggsave("figures/supplementary/figS_null_A4_elpd_comparison.pdf",
       fig_A4, width = 12, height = 8, units = "cm")
ggsave("figures/supplementary/figS_null_A4_elpd_comparison.png",
       fig_A4, width = 12, height = 8, units = "cm", dpi = 300)
cat("Saved: figS_null_A4_elpd_comparison\n")

#==============================================================================
# 6. SUMMARY
#==============================================================================

cat("\n============================================================\n")
cat("NULL MODEL COMPARISON SUMMARY\n")
cat("============================================================\n")

cat("\nOverall RMSE by model:\n")
print(fit_rmse_overall)

cat("\nFOI heterogeneity (SD across districts, full model):\n")
foi_heterogeneity %>%
  filter(model == "Full model") %>%
  select(year, sd_foi, cv_foi, range_foi) %>%
  print()

cat(sprintf("\nReporting rate — null model: %.2f%%\n", null_rho_value * 100))
cat(sprintf(
  "Reporting rate — full model range: %.2f%%–%.2f%%\n",
  min(rho_full$median) * 100, max(rho_full$median) * 100
))

cat("\nLOO comparison:\n")
print(loo_all %>% select(model, elpd_loo, elpd_loo_se, delta_elpd))

cat("\nDone. All outputs saved to figures/supplementary/ and output/tables/\n")
