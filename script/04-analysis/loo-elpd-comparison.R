#==============================================================================
# LOO/ELPD MODEL COMPARISON — REAL DATA SCENARIOS
#==============================================================================
#
# This script computes pointwise log-likelihoods post-hoc using CmdStanR's
# $generate_quantities() method, then performs LOO-IC / ELPD model comparison
# across all 4 real data model scenarios.
#
# No model rerun required — uses existing posterior draws from saved fit objects.
#
# APPROACH:
# ---------
# 1. Compile the GQ Stan model (no sampling, just generated quantities)
# 2. For each fit, run $generate_quantities() using saved posterior draws
# 3. Extract three log-likelihood arrays:
#      log_lik_age[d, t, a]   — age-stratified case observations
#      log_lik_total[d, t]    — aggregate case observations
#      log_lik_sero[s, a]     — seroprevalence observations
# 4. Filter out zero entries (missing/unused) and combine into [n_draws x n_obs]
# 5. Compute LOO via loo::loo() and compare via loo::loo_compare()
#
# THREE LOO COMPARISONS:
# ----------------------
# (A) Case data only      — comparable across all 4 models
# (B) Seroprevalence only — only for models with sero in likelihood (2 models)
# (C) Joint (case + sero) — only for models with sero in likelihood (2 models)
#
# NOTE ON OBSERVATION UNITS:
# --------------------------
# - Each cases_by_age[d,t,a] is one observation (age-stratified districts)
# - Each cases_total[d,t]    is one observation (aggregate districts)
# - Each sero_positive[s,a]  is one observation (seroprevalence surveys)
# - All are conditionally independent given parameters, so joint log-lik
#   = sum of individual log-likelihoods
#
# OUTPUTS:
# --------
# Printed LOO comparison tables
# output/tables/tableS1_loo_comparison_cases.csv
# output/tables/loo_comparison_joint.csv
# output/tables/loo_pareto_k_summary.csv
# figures/supplementary/figS_loo_pareto_k.pdf
#
#==============================================================================

#==============================================================================
# 0. SETUP
#==============================================================================

library(tidyverse)
library(cmdstanr)
library(posterior)
library(loo)
library(patchwork)

source("script/00-functions.R")

provinces_name <- c(
  "DKI JAKARTA", "JAWA BARAT", "JAWA TENGAH",
  "DAERAH ISTIMEWA YOGYAKARTA", "JAWA TIMUR", "BANTEN", "BALI"
)

model_keys <- c("cov + sero", "nocov + sero", "cov + nosero", "nocov + nosero")

model_labels <- c(
  "cov + sero"     = "Full model",
  "nocov + sero"   = "No covariates",
  "cov + nosero"   = "No seroprevalence",
  "nocov + nosero" = "Case data only"
)

# Which models have seroprevalence in the likelihood
has_sero <- c("cov + sero" = TRUE, "nocov + sero" = TRUE,
              "cov + nosero" = FALSE, "nocov + nosero" = FALSE)

#==============================================================================
# 1. LOAD DATA AND MODEL FITS
#==============================================================================

cat("Loading data and model fits...\n")

stan_data <- list(
  `cov + sero`     = readRDS("data/stan/real/stan_data_hierarchical_covariates_all_java_bali_seroprevalence.rds"),
  `nocov + sero`   = readRDS("data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_seroprevalence.rds"),
  `cov + nosero`   = readRDS("data/stan/real/stan_data_hierarchical_covariates_all_java_bali_noseroprevalence.rds"),
  `nocov + nosero` = readRDS("data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_noseroprevalence.rds")
)

fits <- list(
  `cov + sero`     = readRDS("output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds"),
  `nocov + sero`   = readRDS("output/fits/real/fit_proper_model_nocovariates_java_bali_seroprevalence.rds"),
  `cov + nosero`   = readRDS("output/fits/real/fit_proper_model_covariates_java_bali_noseroprevalence.rds"),
  `nocov + nosero` = readRDS("output/fits/real/fit_proper_model_nocovariates_java_bali_noseroprevalence.rds")
)

cat("Fits loaded.\n")

#==============================================================================
# 2. COMPILE GQ MODEL
#==============================================================================

cat("Compiling GQ model...\n")

gq_model <- cmdstan_model(
  "model/bayesian-hierarchical-catalytic-model-covariates-gq.stan"
)

cat("GQ model compiled.\n")

#==============================================================================
# 3. RUN GENERATE_QUANTITIES AND EXTRACT LOG-LIKELIHOODS
#==============================================================================

cat("Running generate_quantities for each model...\n")

#' Extract and reshape log-likelihood arrays from GQ output into
#' a flat [n_draws x n_obs] matrix, filtering out zero/unused entries.
#'
#' Memory-efficient: requests only log_lik_* variables from the draws object
#' to avoid loading large intermediate arrays (lam_t, Ecases, etc.) into R.
#'
#' @param gq CmdStanGQ object from $generate_quantities()
#' @param stan_d Stan data list for this model
#' @return List with matrices: cases [n_draws x n_case_obs],
#'         sero [n_draws x n_sero_obs] (NULL if n_surveys == 0)
extract_log_lik_matrix <- function(gq, stan_d) {

  nD        <- stan_d$nD_total
  nT        <- stan_d$nT_total
  age_strat <- stan_d$age_stratified  # [nD, nT] matrix
  nA        <- stan_d$nA
  n_surveys <- stan_d$n_surveys
  nA_sero   <- stan_d$nA_sero

  # Build valid column names upfront — only request these from draws
  # This avoids loading all GQ variables (lam_t, Ecases, etc.) into memory

  valid_age <- c()
  for (d in 1:nD) {
    for (t in 1:nT) {
      if (age_strat[d, t] == 1) {
        for (a in 1:nA[d]) {
          valid_age <- c(valid_age, paste0("log_lik_age[", d, ",", t, ",", a, "]"))
        }
      }
    }
  }

  valid_total <- c()
  for (d in 1:nD) {
    for (t in 1:nT) {
      if (age_strat[d, t] == 0) {
        valid_total <- c(valid_total, paste0("log_lik_total[", d, ",", t, "]"))
      }
    }
  }

  # Extract only the valid columns directly — no intermediate full matrix
  ll_age   <- as_draws_matrix(gq$draws(variables = valid_age))
  ll_total <- as_draws_matrix(gq$draws(variables = valid_total))
  ll_cases <- cbind(ll_age, ll_total)

  # Seroprevalence (only if surveys exist)
  ll_sero <- NULL
  if (n_surveys > 0) {
    valid_sero <- c()
    for (s in 1:n_surveys) {
      for (a in 1:nA_sero[s]) {
        valid_sero <- c(valid_sero, paste0("log_lik_sero[", s, ",", a, "]"))
      }
    }
    ll_sero <- as_draws_matrix(gq$draws(variables = valid_sero))
  }

  list(cases = ll_cases, sero = ll_sero)
}

# Run GQ and extract log-likelihoods for each model
# Process one model at a time and discard GQ object immediately to save memory
ll_cases     <- list()  # case data only (all 4 models)
ll_sero      <- list()  # seroprevalence only (2 models with sero)
ll_joint     <- list()  # case + sero combined (2 models with sero)

for (model_key in model_keys) {
  model_label <- model_labels[model_key]
  cat(paste0("  Processing: ", model_label, "\n"))

  # Run generate_quantities using posterior draws from existing fit
  gq <- gq_model$generate_quantities(
    fitted_params = fits[[model_key]]$draws,
    data = stan_data[[model_key]]
  )

  # Extract only log_lik variables — discard gq object immediately after
  extracted <- extract_log_lik_matrix(gq, stan_data[[model_key]])
  rm(gq)
  gc()

  ll_cases[[model_key]] <- extracted$cases
  cat(paste0("    Case observations: ", ncol(ll_cases[[model_key]]), "\n"))

  if (has_sero[model_key] && !is.null(extracted$sero)) {
    ll_sero[[model_key]]  <- extracted$sero
    ll_joint[[model_key]] <- cbind(extracted$cases, extracted$sero)
    cat(paste0("    Sero observations: ", ncol(ll_sero[[model_key]]), "\n"))
    cat(paste0("    Joint observations: ", ncol(ll_joint[[model_key]]), "\n"))
  }

  rm(extracted)
  gc()
}

#==============================================================================
# 4. COMPUTE LOO
#==============================================================================

cat("\nComputing LOO...\n")

# (A) Case data LOO — all 4 models
loo_cases <- lapply(ll_cases, function(ll) {
  loo(ll, cores = 4)
})

# (B) Seroprevalence LOO — models with sero only
loo_sero <- lapply(ll_sero, function(ll) {
  loo(ll, cores = 4)
})

# (C) Joint LOO — models with sero only
loo_joint <- lapply(ll_joint, function(ll) {
  loo(ll, cores = 4)
})

#==============================================================================
# 5. COMPARE MODELS
#==============================================================================

cat("\n============================================================\n")
cat("(A) LOO COMPARISON — CASE DATA ONLY (all 4 models)\n")
cat("============================================================\n")

loo_compare_cases <- loo_compare(loo_cases)
print(loo_compare_cases, digits = 2)

cat("\n============================================================\n")
cat("(B) LOO COMPARISON — SEROPREVALENCE ONLY (2 models)\n")
cat("============================================================\n")

loo_compare_sero <- loo_compare(loo_sero)
print(loo_compare_sero, digits = 2)

cat("\n============================================================\n")
cat("(C) LOO COMPARISON — JOINT (case + sero, 2 models)\n")
cat("============================================================\n")

loo_compare_joint <- loo_compare(loo_joint)
print(loo_compare_joint, digits = 2)

#==============================================================================
# 6. PARETO-K DIAGNOSTICS
#==============================================================================

cat("\nPareto-k diagnostic summary (case data LOO):\n")

pareto_summary <- map_dfr(model_keys, function(model_key) {
  k_vals <- loo_cases[[model_key]]$diagnostics$pareto_k
  tibble(
    model        = model_labels[model_key],
    n_obs        = length(k_vals),
    k_good       = sum(k_vals < 0.5),
    k_ok         = sum(k_vals >= 0.5 & k_vals < 0.7),
    k_bad        = sum(k_vals >= 0.7 & k_vals < 1.0),
    k_very_bad   = sum(k_vals >= 1.0),
    pct_bad      = round(100 * sum(k_vals >= 0.7) / length(k_vals), 1)
  )
})

print(pareto_summary)

#==============================================================================
# 7. SUMMARY TABLES
#==============================================================================

# Case LOO summary table
loo_cases_table <- map_dfr(model_keys, function(model_key) {
  l <- loo_cases[[model_key]]
  tibble(
    model         = model_labels[model_key],
    elpd_loo      = round(l$estimates["elpd_loo", "Estimate"], 1),
    elpd_loo_se   = round(l$estimates["elpd_loo", "SE"], 1),
    p_loo         = round(l$estimates["p_loo", "Estimate"], 1),
    looic         = round(l$estimates["looic", "Estimate"], 1),
    n_bad_k       = sum(l$diagnostics$pareto_k >= 0.7)
  )
}) %>%
  arrange(desc(elpd_loo)) %>%
  mutate(delta_elpd = round(elpd_loo - max(elpd_loo), 1))

cat("\nCase data LOO summary:\n")
print(loo_cases_table)

# Joint LOO summary table (sero models only)
loo_joint_table <- map_dfr(names(ll_joint), function(model_key) {
  l <- loo_joint[[model_key]]
  tibble(
    model         = model_labels[model_key],
    elpd_loo      = round(l$estimates["elpd_loo", "Estimate"], 1),
    elpd_loo_se   = round(l$estimates["elpd_loo", "SE"], 1),
    p_loo         = round(l$estimates["p_loo", "Estimate"], 1),
    looic         = round(l$estimates["looic", "Estimate"], 1),
    n_bad_k       = sum(l$diagnostics$pareto_k >= 0.7)
  )
}) %>%
  arrange(desc(elpd_loo)) %>%
  mutate(delta_elpd = round(elpd_loo - max(elpd_loo), 1))

cat("\nJoint (case + sero) LOO summary:\n")
print(loo_joint_table)

# Save tables
write_csv(loo_cases_table,  "output/tables/tableS1_loo_comparison_cases.csv")   # Table S1
write_csv(loo_joint_table,  "output/tables/loo_comparison_joint.csv")
write_csv(pareto_summary,   "output/tables/loo_pareto_k_summary.csv")

cat("\nTables saved to output/tables/\n")

#==============================================================================
# 8. PARETO-K DIAGNOSTIC PLOT
#==============================================================================

cat("Creating Pareto-k diagnostic figure...\n")

# Combine Pareto-k values across all models for plotting
pareto_plot_data <- map_dfr(model_keys, function(model_key) {
  k_vals <- loo_cases[[model_key]]$diagnostics$pareto_k
  tibble(
    model   = model_labels[model_key],
    obs_idx = seq_along(k_vals),
    k       = k_vals
  )
}) %>%
  mutate(
    model = factor(model, levels = model_labels),
    k_category = case_when(
      k < 0.5  ~ "Good (< 0.5)",
      k < 0.7  ~ "OK (0.5-0.7)",
      k < 1.0  ~ "Bad (0.7-1.0)",
      TRUE     ~ "Very bad (≥ 1.0)"
    ),
    k_category = factor(k_category, levels = c("Good (< 0.5)", "OK (0.5-0.7)",
                                                "Bad (0.7-1.0)", "Very bad (≥ 1.0)"))
  )

fig_pareto <- pareto_plot_data %>%
  ggplot(aes(x = obs_idx, y = k, color = k_category)) +
  geom_point(size = 0.8, alpha = 0.6) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray40", linewidth = 0.5) +
  geom_hline(yintercept = 0.7, linetype = "dashed", color = "#ef3b2c", linewidth = 0.5) +
  facet_wrap(~model, ncol = 2) +
  scale_color_manual(
    values = c("Good (< 0.5)"    = "#386cb0",
               "OK (0.5-0.7)"    = "#fdb462",
               "Bad (0.7-1.0)"   = "#ef3b2c",
               "Very bad (≥ 1.0)" = "#662506"),
    name = "Pareto-k"
  ) +
  theme_Publication(base_size = 8) +
  labs(x = "Observation index", y = "Pareto-k") +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 7))

ggsave("figures/supplementary/figS_loo_pareto_k.pdf",
       fig_pareto, width = 18.4, height = 12, units = "cm")
ggsave("figures/supplementary/figS_loo_pareto_k.png",
       fig_pareto, width = 18.4, height = 12, units = "cm", dpi = 300)

cat("Saved: figS_loo_pareto_k\n")
cat("Done.\n")
