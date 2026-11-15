#==============================================================================
# REAL DATA — POSTERIOR SUMMARIES (cache for Figures 3–8 and S8)
#==============================================================================
#
# Extracts everything the real-data figures need from the fitted models, once,
# and saves it to a single cache file. The figure scripts only read the cache,
# so they run in seconds and can be re-styled without touching the fits.
#
# Contents of the cache (list):
#   meta                    — fit files, constant-era source, policy year, date
#   baseline_foi_comparison — national baseline FOI by year, all available models
#   baseline_rho_comparison — national baseline reporting rate, all available models
#   covariate_comparison    — covariate coefficients, models with covariates
#   foi_district            — district-year FOI (full model)
#   foi_district_mean       — district FOI averaged over 2016–2024 (full model)
#   foi_province            — population-weighted province FOI by year (full model)
#   rho_district, gamma_district — district reporting rate and relative primary reporting
#   sero9                   — district sero9 at the end of POLICY_YEAR: median, 90% CrI,
#                             P(sero9 > SERO_THRESHOLD)
#   sero9_draws             — matrix [draws × 128] of sero9 (for prioritisation uncertainty)
#   sero_validation         — predicted vs observed seroprevalence for every survey age group
#   heldout_observed, heldout_predicted — held-out surveys and predicted age curves (Fig 7B)
#
# Conventions: FOI values are per serotype (lam_t); figures multiply by 4 for total FOI.
# Seroprevalence uses the start-of-year survey convention (helpers/sero-history.R);
# the policy target is age 9 at the END of POLICY_YEAR (exposure 2016–2024).
# All intervals are 90% CrI; all posterior draws are used (deterministic).
#
# HOW TO RUN: open the RStudio project and Source this file (about 1–2 minutes;
# loading the four fits takes most of it). Re-run if the fits change.
#
# INPUTS:  output/fits/real/fit_proper_model_*.rds (missing models are skipped)
#          data/raw/* (lookup, population, serosurveys), data/raw/sero_wolbachia_yogyakarta.xls
# OUTPUT:  output/cache/real_posteriors.rds
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETTINGS
#------------------------------------------------------------------------------

source("script/04-analysis/helpers/real-data-setup.R")
source("script/04-analysis/helpers/sero-history.R")

# Fits to summarise (named by model; see MODEL_LABELS). Missing files are skipped.
FIT_FILES <- REAL_FIT_FILES

CACHE_FILE     <- "output/cache/real_posteriors.rds"
POLICY_YEAR    <- 2024   # sero9 at the end of this year (exposure 2016–2024)
SERO_THRESHOLD <- 0.60   # WHO seroprevalence threshold for TAK-003 / Dengvaxia
NATIONAL_SURVEY_YEAR <- 2015   # 2014 national survey (Oct–Nov 2014) = start of 2015; matches the Stan data
PRIMARY_MODEL  <- "cov + sero"
COVARIATE_NAMES <- c(
  "alpha_X_prov[1]" = "ONI (prov)",
  "alpha_X_dist[1]" = "Urbanisation (dist)",
  "alpha_X_dist[2]" = "Elevation (dist)",
  "alpha_X_dist[3]" = "Rainfall (dist)",
  "alpha_surv_prov" = "Surveillance (prov)",
  "alpha_surv_dist" = "Surveillance (dist)"
)

#------------------------------------------------------------------------------
# 1. LOAD LOOKUPS AND FITS
#------------------------------------------------------------------------------

district_lookup <- load_district_lookup()
pop             <- load_population(district_lookup)
n_districts     <- nrow(district_lookup)

available <- FIT_FILES[file.exists(FIT_FILES)]
if (length(available) < length(FIT_FILES)) {
  warning("Skipping missing fits: ", paste(names(FIT_FILES)[!file.exists(FIT_FILES)], collapse = ", "))
}
stopifnot(PRIMARY_MODEL %in% names(available))

# Keep only the summaries of the comparison models (draws are large)
summaries   <- map(available, ~ readRDS(.x)$summary)
primary_fit <- readRDS(available[[PRIMARY_MODEL]])

#------------------------------------------------------------------------------
# 2. MODEL COMPARISON: BASELINES AND COVARIATES (all available models)
#------------------------------------------------------------------------------

# Baseline FOI: lam = 0.25 * inv_logit(logit), so inv_logit(baseline) is the
# TOTAL (4-serotype) baseline FOI, on the same scale as 4 * lam_t in Fig 5
baseline_foi_comparison <- imap_dfr(summaries, function(s, m) {
  s %>%
    filter(grepl("^baseline_foi_logit\\[", variable)) %>%
    mutate(year        = YEARS_DATA[as.integer(str_extract(variable, "\\d+"))],
           foi_median  = plogis(median), foi_q5 = plogis(q5), foi_q95 = plogis(q95),
           model = m, model_label = MODEL_LABELS[m]) %>%
    select(model, model_label, year, foi_median, foi_q5, foi_q95)
})

baseline_rho_comparison <- imap_dfr(summaries, function(s, m) {
  s %>%
    filter(variable == "baseline_rho_logit") %>%
    transmute(model = m, model_label = MODEL_LABELS[m],
              rho_median = plogis(median), rho_q5 = plogis(q5), rho_q95 = plogis(q95))
})

covariate_comparison <- imap_dfr(summaries[names(summaries) %in% c("cov + sero", "cov + nosero")],
                                 function(s, m) {
  s %>%
    filter(variable %in% names(COVARIATE_NAMES)) %>%
    transmute(model = m, model_label = MODEL_LABELS[m],
              covariate = COVARIATE_NAMES[variable],
              type = if_else(grepl("surv", variable), "Reporting", "FOI"),
              median, q5, q95)
})

#------------------------------------------------------------------------------
# 3. FULL MODEL: DISTRICT FOI, REPORTING RATE, GAMMA
#------------------------------------------------------------------------------

s_primary <- primary_fit$summary

foi_district <- s_primary %>%
  filter(grepl("^lam_t\\[", variable)) %>%
  mutate(idx = str_remove_all(str_extract(variable, "\\[.*\\]"), "[\\[\\]]")) %>%
  separate(idx, into = c("district_idx", "year_idx"), sep = ",", convert = TRUE) %>%
  mutate(year = YEARS_DATA[year_idx]) %>%
  select(district_idx, year, foi_median = median, foi_q5 = q5, foi_q95 = q95) %>%
  left_join(district_lookup, by = "district_idx")

rho_district <- s_primary %>%
  filter(grepl("^rho\\[", variable)) %>%
  transmute(district_idx = as.integer(str_extract(variable, "\\d+")),
            rho_median = median, rho_q5 = q5, rho_q95 = q95) %>%
  left_join(district_lookup, by = "district_idx")

gamma_district <- s_primary %>%
  filter(grepl("^gamma\\[", variable)) %>%
  transmute(district_idx = as.integer(str_extract(variable, "\\d+")),
            gamma_median = median, gamma_q5 = q5, gamma_q95 = q95) %>%
  left_join(district_lookup, by = "district_idx")

# FOI history arrays from all draws (lam_t, lam_H_recent, district constant era)
hist <- extract_foi_history(primary_fit$draws, nD = n_districts, years_data = YEARS_DATA)

# District FOI averaged over 2016–2024 (per draw, then summarised)
foi_district_mean <- map_dfr(seq_len(n_districts), function(d) {
  s <- summarise_vec(rowMeans(hist$lam_t[, d, ]))
  tibble(district_idx = d, foi_mean = s$median, foi_mean_q5 = s$q5, foi_mean_q95 = s$q95)
}) %>%
  left_join(district_lookup, by = "district_idx")

# Province FOI by year: population-weighted mean over districts, per draw
foi_province <- expand_grid(admin1 = PROVINCES_NAME, year = YEARS_DATA) %>%
  mutate(s = map2(admin1, year, function(prov, yr) {
    w <- pop %>% filter(admin1 == prov, year == yr) %>% arrange(district_idx)
    draws <- hist$lam_t[, w$district_idx, yr - min(YEARS_DATA) + 1, drop = FALSE][, , 1]
    v <- as.vector(draws %*% (w$pop / sum(w$pop)))
    tibble(foi_median = median(v),
           foi_q5 = quantile(v, 0.05, names = FALSE), foi_q95 = quantile(v, 0.95, names = FALSE))
  })) %>%
  unnest(s) %>%
  mutate(admin1_label = factor(PROVINCE_LABELS[admin1], levels = PROVINCE_ORDER))

#------------------------------------------------------------------------------
# 4. SERO9 AT THE END OF POLICY_YEAR (vaccine eligibility)
#------------------------------------------------------------------------------

sero9_draws <- sapply(seq_len(n_districts), function(d) {
  seroprev_draws(hist, d, end_of_year(POLICY_YEAR), age = 9)
})   # draws × districts

sero9 <- tibble(
  district_idx   = seq_len(n_districts),
  sero9_median   = apply(sero9_draws, 2, median),
  sero9_q5       = apply(sero9_draws, 2, quantile, 0.05),
  sero9_q95      = apply(sero9_draws, 2, quantile, 0.95),
  prob_above_threshold = colMeans(sero9_draws > SERO_THRESHOLD)
) %>%
  left_join(district_lookup, by = "district_idx")

#------------------------------------------------------------------------------
# 5. SEROSURVEY VALIDATION (Fig 7A) AND HELD-OUT AGE CURVES (Fig 7B)
#------------------------------------------------------------------------------

sero_surveys <- load_sero_surveys(district_lookup, national_survey_year = NATIONAL_SURVEY_YEAR)

# Predicted seroprevalence for every observed survey age group (Fig 7A) and the
# predicted age curve of each held-out survey (Fig 7B); see helpers/sero-history.R
sero_validation   <- predict_survey_seroprev(hist, sero_surveys)
heldout_observed  <- load_heldout_surveys(sero_surveys, district_lookup)
heldout_predicted <- predict_heldout_curves(hist, heldout_observed)

#------------------------------------------------------------------------------
# 6. SAVE CACHE
#------------------------------------------------------------------------------

real_posteriors <- list(
  meta = list(fit_files = available, const_source = hist$const_source,
              policy_year = POLICY_YEAR, sero_threshold = SERO_THRESHOLD,
              national_survey_year = NATIONAL_SURVEY_YEAR,
              created = Sys.time()),
  baseline_foi_comparison = baseline_foi_comparison,
  baseline_rho_comparison = baseline_rho_comparison,
  covariate_comparison    = covariate_comparison,
  foi_district            = foi_district,
  foi_district_mean       = foi_district_mean,
  foi_province            = foi_province,
  rho_district            = rho_district,
  gamma_district          = gamma_district,
  sero9                   = sero9,
  sero9_draws             = sero9_draws,
  sero_validation         = sero_validation,
  heldout_observed        = heldout_observed,
  heldout_predicted       = heldout_predicted
)

dir.create(dirname(CACHE_FILE), showWarnings = FALSE, recursive = TRUE)
saveRDS(real_posteriors, CACHE_FILE)
cat("Saved", CACHE_FILE, "— models:", paste(names(available), collapse = ", "), "\n")
