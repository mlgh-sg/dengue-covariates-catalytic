#==============================================================================
# SYNTHETIC DATA: S2 (5 provinces x 4 age groups, with covariates)
#==============================================================================

source("script/03-model-run/00-config.R")

fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_2.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_2.rds"
)
