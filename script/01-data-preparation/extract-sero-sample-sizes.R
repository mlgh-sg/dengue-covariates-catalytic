#==============================================================================
# EXTRACT SEROSURVEY SAMPLE SIZES (2014 national serosurvey, Java-Bali)
#==============================================================================
#
# Saves the number of individuals tested per survey and single-year age cell
# (sero_n) from the real Stan data, so that the synthetic serosurvey generators
# (script/02-synthetic-data/generate-synthetic-seroprevalence-het*.R) can match
# the real survey size without reading the real Stan data, which also contain
# non-public dengue case counts. The output holds sample sizes only.
#
# INPUTS:  data/stan/real/stan_data_hierarchical_covariates_all_java_bali_seroprevalence.rds
# OUTPUTS: data/processed/sero_n_2014_national.rds
#          (matrix [surveys × age cells]; 0 = no data in that cell)
#==============================================================================

real_stan <- readRDS("data/stan/real/stan_data_hierarchical_covariates_all_java_bali_seroprevalence.rds")

saveRDS(real_stan$sero_n, "data/processed/sero_n_2014_national.rds")
