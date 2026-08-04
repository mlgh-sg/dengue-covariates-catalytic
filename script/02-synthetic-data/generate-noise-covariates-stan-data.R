#==============================================================================
# GENERATE NOISE COVARIATE STAN DATA FILES
#==============================================================================
#
# Adds one uncorrelated (white noise) district-level FOI covariate to the
# existing synthetic Stan data files. Used to test that the model correctly
# assigns a coefficient near zero to a covariate with no relationship to the
# true data-generating process.
#
# Noise design:
#   - iid standard normal draws, shape [nT=9, nD=50]
#   - Explicitly standardised (mean 0, SD 1)
#   - Same noise matrix applied to all 12 files (4 scenarios × 3 sero
#     conditions) so differences in the recovered coefficient across scenarios
#     reflect data richness, not different noise realisations
#
# What changes in each Stan data file:
#   - X_dist:        [3, 9, 50] → [4, 9, 50]  (noise appended as 4th slice)
#   - n_X_dist:      3 → 4
#   - n_X_dist_dim:  3 → 4
#   - All other fields unchanged
#
# Outputs (12 files):
#   data/stan/synthetic/noise/stan_data_scenario_{N}_noise.rds
#   data/stan/synthetic/noise/stan_data_scenario_{N}_noise_sero2014.rds
#   data/stan/synthetic/noise/stan_data_scenario_{N}_noise_sero2019.rds
#   (for N = 1, 2, 3, 4)
#==============================================================================

library(tidyverse)

# ------------------------------------------------------------------------------
# 1. Generate noise matrix (once, shared across all 12 files)
# ------------------------------------------------------------------------------

set.seed(42)

nT <- 9
nD <- 50

noise_raw <- matrix(rnorm(nT * nD), nrow = nT, ncol = nD)
noise_mat  <- (noise_raw - mean(noise_raw)) / sd(noise_raw)

cat("Noise matrix summary:\n")
cat("  mean:", round(mean(noise_mat), 6), "\n")
cat("  sd:  ", round(sd(noise_mat), 6), "\n")

# ------------------------------------------------------------------------------
# 2. Sanity check: correlation with existing covariates in scenario 1
# ------------------------------------------------------------------------------

d_check <- readRDS("data/stan/synthetic/stan_data_scenario_1.rds")

cat("\nCorrelation of noise with existing X_dist covariates (scenario 1):\n")
for (k in 1:d_check$n_X_dist) {
  existing_k <- as.vector(d_check$X_dist[k, , ])  # [nT × nD] → vector
  noise_vec  <- as.vector(noise_mat)
  cat("  X_dist[", k, "]: r =", round(cor(noise_vec, existing_k), 4), "\n")
}

# ------------------------------------------------------------------------------
# 3. Define the 12 source → output file pairs
# ------------------------------------------------------------------------------

file_map <- tibble(
  scenario = rep(1:4, times = 3),
  sero     = rep(c("nosero", "sero2014", "sero2019"), each = 4),
  source   = case_when(
    sero == "nosero"   ~ paste0("data/stan/synthetic/stan_data_scenario_", scenario, ".rds"),
    sero == "sero2014" ~ paste0("data/stan/synthetic/with_sero/stan_data_scenario_", scenario, "_sero2014.rds"),
    sero == "sero2019" ~ paste0("data/stan/synthetic/with_sero/stan_data_scenario_", scenario, "_sero2019.rds")
  ),
  output   = case_when(
    sero == "nosero"   ~ paste0("data/stan/synthetic/noise/stan_data_scenario_", scenario, "_noise.rds"),
    sero == "sero2014" ~ paste0("data/stan/synthetic/noise/stan_data_scenario_", scenario, "_noise_sero2014.rds"),
    sero == "sero2019" ~ paste0("data/stan/synthetic/noise/stan_data_scenario_", scenario, "_noise_sero2019.rds")
  )
)

# ------------------------------------------------------------------------------
# 4. Add noise covariate and save
# ------------------------------------------------------------------------------

cat("\nGenerating noise data files:\n")

for (i in seq_len(nrow(file_map))) {

  stan_data <- readRDS(file_map$source[i])

  # Build new X_dist: [4, nT, nD] with noise in the 4th slice
  X_dist_new        <- array(NA_real_, dim = c(4, nT, nD))
  X_dist_new[1:3, , ] <- stan_data$X_dist
  X_dist_new[4, , ]   <- noise_mat

  stan_data$X_dist       <- X_dist_new
  stan_data$n_X_dist     <- 4L
  stan_data$n_X_dist_dim <- 4L

  saveRDS(stan_data, file_map$output[i])
  cat("  Saved:", file_map$output[i], "\n")
}

cat("\nDone. 12 noise Stan data files written to data/stan/synthetic/noise/\n")
