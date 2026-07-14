#==============================================================================
# SYNTHETIC DATA: S4-nc (1 prov x 9 groups + 1 prov x 4 groups + 3 prov aggregate, no covariates)
#==============================================================================

source("script/03-model-run/00-config.R")

fit_model(
  data_path = "data/stan/synthetic/stan_data_scenario_4_nocovariates.rds",
  output_path = "output/fits/synthetic/fit_proper_scenario_4_nocovariates.rds"
)
