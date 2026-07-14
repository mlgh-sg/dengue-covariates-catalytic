#==============================================================================
# SYNTHETIC DATA: S2-nc (5 provinces x 4 age groups, no covariates)
#==============================================================================

source("script/03-model-run/00-config.R")

fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_2_nocovariates.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_2_nocovariates.rds"
)
