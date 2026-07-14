#==============================================================================
# SYNTHETIC DATA: S1 (5 provinces x 9 age groups, with covariates)
#==============================================================================

source("script/03-model-run/00-config.R")

fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_1.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_1.rds"
)
