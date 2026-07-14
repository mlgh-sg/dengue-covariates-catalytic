#==============================================================================
# SYNTHETIC DATA: S1-nc (5 provinces x 9 age groups, no covariates)
#==============================================================================

source("script/03-model-run/00-config.R")

fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_1_nocovariates.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_1_nocovariates.rds"
)
