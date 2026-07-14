#==============================================================================
# RUN ALL MODEL FITS SEQUENTIALLY
#==============================================================================
#
# This script runs all 12 model fits sequentially. For HPC, submit individual
# run-*.R scripts as separate jobs instead.
#
# Scenarios:
#   Real data (4):     Full model, Seroprevalence only, Covariates only, Case data only
#   Synthetic data (8): S1, S1-nc, S2, S2-nc, S3, S3-nc, S4, S4-nc
#
#==============================================================================

source("script/03-model-run/00-config.R")

# Compile model once for all fits
cat("Compiling Stan model...\n")
model <- cmdstan_model(MODEL_FILE)
cat("Model compiled.\n\n")

#------------------------------------------------------------------------------
# REAL DATA
#------------------------------------------------------------------------------

cat("============================================================\n")
cat("REAL DATA: Full model\n")
cat("============================================================\n")
fit_model(
  data_path = "data/stan/real/stan_data_hierarchical_covariates_all_java_bali_seroprevalence.rds",
  output_path = "output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds",
  model = model
)

cat("============================================================\n")
cat("REAL DATA: Seroprevalence only\n")
cat("============================================================\n")
fit_model(
  data_path = "data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_seroprevalence.rds",
  output_path = "output/fits/real/fit_proper_model_nocovariates_java_bali_seroprevalence.rds",
  model = model
)

cat("============================================================\n")
cat("REAL DATA: Covariates only\n")
cat("============================================================\n")
fit_model(
  data_path = "data/stan/real/stan_data_hierarchical_covariates_all_java_bali_noseroprevalence.rds",
  output_path = "output/fits/real/fit_proper_model_covariates_java_bali_noseroprevalence.rds",
  model = model
)

cat("============================================================\n")
cat("REAL DATA: Case data only\n")
cat("============================================================\n")
fit_model(
  data_path = "data/stan/real/stan_data_hierarchical_nocovariates_all_java_bali_noseroprevalence.rds",
  output_path = "output/fits/real/fit_proper_model_nocovariates_java_bali_noseroprevalence.rds",
  model = model
)

#------------------------------------------------------------------------------
# SYNTHETIC DATA
#------------------------------------------------------------------------------

cat("============================================================\n")
cat("SYNTHETIC: S1 (5 prov x 9 age groups, with covariates)\n")
cat("============================================================\n")
fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_1.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_1.rds",
  model = model
)

cat("============================================================\n")
cat("SYNTHETIC: S1-nc (5 prov x 9 age groups, no covariates)\n")
cat("============================================================\n")
fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_1_nocovariates.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_1_nocovariates.rds",
  model = model
)

cat("============================================================\n")
cat("SYNTHETIC: S2 (5 prov x 4 age groups, with covariates)\n")
cat("============================================================\n")
fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_2.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_2.rds",
  model = model
)

cat("============================================================\n")
cat("SYNTHETIC: S2-nc (5 prov x 4 age groups, no covariates)\n")
cat("============================================================\n")
fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_2_nocovariates.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_2_nocovariates.rds",
  model = model
)

cat("============================================================\n")
cat("SYNTHETIC: S3 (2 prov x 9 + 3 prov x 4, with covariates)\n")
cat("============================================================\n")
fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_3.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_3.rds",
  model = model
)

cat("============================================================\n")
cat("SYNTHETIC: S3-nc (2 prov x 9 + 3 prov x 4, no covariates)\n")
cat("============================================================\n")
fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_3_nocovariates.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_3_nocovariates.rds",
  model = model
)

cat("============================================================\n")
cat("SYNTHETIC: S4 (1x9 + 1x4 + 3 aggregate, with covariates)\n")
cat("============================================================\n")
fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_4.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_4.rds",
  model = model
)

cat("============================================================\n")
cat("SYNTHETIC: S4-nc (1x9 + 1x4 + 3 aggregate, no covariates)\n")
cat("============================================================\n")
fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_4_nocovariates.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_4_nocovariates.rds",
  model = model
)

#------------------------------------------------------------------------------
# DONE
#------------------------------------------------------------------------------

cat("============================================================\n")
cat("ALL FITS COMPLETE\n")
cat("============================================================\n")
cat("Completed at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
