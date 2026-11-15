#==============================================================================
# FIGURE S14: SEROPREVALENCE CALIBRATION ACROSS THE FOUR REAL-DATA MODELS
#==============================================================================
#
# Repeats the seroprevalence validation of main Fig 7A/B for all four models:
#   Full model (covariates + sero), No covariates (sero only),
#   No seroprevalence (covariates only), Case data only.
# For the two models without seroprevalence in the likelihood, every survey is
# out-of-sample, so the comparison shows how much the 2014 national survey adds.
#
#   (A) predicted vs observed seroprevalence for every survey age group,
#       one panel per model (R² and RMSE per model); as Fig 7A
#   (B) held-out surveys (Kota Yogyakarta 2016 / 2019 / 2024, Kota Denpasar 2020):
#       observed age groups and the predicted age curve of each model; as Fig 7B
#
# Seroprevalence uses the start-of-year survey convention (helpers/sero-history.R)
# and all posterior draws; intervals are 90% CrI.
#
# HOW TO RUN: open the RStudio project and Source this file. The first run (or
# RECOMPUTE = TRUE) loads the four fits and takes a few minutes; later runs read
# the cache and take seconds.
#
# INPUTS:  output/fits/real/fit_proper_model_*.rds (missing models are skipped)
#          data/raw/* (serosurveys), data/raw/sero_wolbachia_yogyakarta.xls
# OUTPUTS: output/cache/sero_calibration_models.rds
#          figures/supplementary/figS14_sero_calibration_models.pdf / .png
#          output/tables/sero_calibration_models_summary.csv
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETTINGS
#------------------------------------------------------------------------------

library(patchwork)

source("script/04-analysis/helpers/real-data-setup.R")
source("script/04-analysis/helpers/sero-history.R")
source("script/04-analysis/figure-numbers.R")

FIT_FILES  <- REAL_FIT_FILES   # all four models (names = model keys)
CACHE_FILE <- "output/cache/sero_calibration_models.rds"
RECOMPUTE  <- FALSE           # TRUE = recompute predictions from the fits
OUT_DIR    <- NULL             # NULL = figures/supplementary; set a folder for test runs
TABLE_DIR  <- "output/tables"
# survey_year of the 2014 national survey in the fitted Stan data (as in
# main/real-data-posteriors.R): fieldwork Oct–Nov 2014 = start of 2015
NATIONAL_SURVEY_YEAR <- 2015

AGE_GROUP_COLOURS <- c("0-4 yrs" = "#fdb462", "5-9 yrs" = "#386cb0",
                       "10-14 yrs" = "#7fc97f", "15+ yrs" = "#ef3b2c")

#------------------------------------------------------------------------------
# 1. PREDICTIONS FOR EACH MODEL (cached)
#------------------------------------------------------------------------------

district_lookup  <- load_district_lookup()
sero_surveys     <- load_sero_surveys(district_lookup, national_survey_year = NATIONAL_SURVEY_YEAR)
heldout_observed <- load_heldout_surveys(sero_surveys, district_lookup)

if (!RECOMPUTE && file.exists(CACHE_FILE)) {
  predictions <- readRDS(CACHE_FILE)
} else {
  available <- FIT_FILES[file.exists(FIT_FILES)]
  if (length(available) < length(FIT_FILES)) {
    warning("Skipping missing fits: ", paste(names(FIT_FILES)[!file.exists(FIT_FILES)], collapse = ", "))
  }

  # One fit at a time (each is ~0.5 GB): FOI history -> survey and held-out predictions
  predictions <- imap(available, function(path, model) {
    hist <- extract_foi_history(readRDS(path)$draws, nD = nrow(district_lookup),
                                years_data = YEARS_DATA)
    list(sero_validation   = predict_survey_seroprev(hist, sero_surveys),
         heldout_predicted = predict_heldout_curves(hist, heldout_observed))
  })
  attr(predictions, "national_survey_year") <- NATIONAL_SURVEY_YEAR

  dir.create(dirname(CACHE_FILE), showWarnings = FALSE, recursive = TRUE)
  saveRDS(predictions, CACHE_FILE)
}

#------------------------------------------------------------------------------
# 2. COMBINE ACROSS MODELS AND SUMMARISE
#------------------------------------------------------------------------------

model_levels <- MODEL_LABELS[names(predictions)]

sero_validation <- imap_dfr(predictions, ~ mutate(.x$sero_validation, model = MODEL_LABELS[[.y]])) %>%
  mutate(model     = factor(model, levels = model_levels),
         age_group = cut(age_mid, breaks = c(0, 5, 10, 15, 100),
                         labels = names(AGE_GROUP_COLOURS)),
         heldout   = study_id %in% c("KOTA YOGYAKARTA_2016", "KOTA DENPASAR_2020")) %>%
  # Panel A and the fit statistics use the fitted 2014 survey only (as Fig 7A);
  # the held-out surveys are evaluated separately (heldout_validation, panel B)
  filter(!heldout)

# Facet labels: district and year only (as Fig 7B)
heldout_predicted <- imap_dfr(predictions, ~ mutate(.x$heldout_predicted, model = MODEL_LABELS[[.y]])) %>%
  mutate(model = factor(model, levels = model_levels),
         study_label = str_remove(study_label, " \\(.*\\)$"))
heldout_plot_obs <- heldout_observed %>%
  mutate(study_label = str_remove(study_label, " \\(.*\\)$"))
study_levels <- unique(heldout_predicted$study_label)

# Held-out age groups with each model's prediction (age band average, as in panel A)
heldout_validation <- imap_dfr(predictions, function(p, model) {
  heldout_observed %>%
    left_join(p$heldout_predicted %>% select(study_label, age, pred_median, pred_q5, pred_q95),
              by = "study_label", relationship = "many-to-many") %>%
    filter(age >= ceiling(age_lo), age <= floor(age_up)) %>%
    group_by(study_label, age_lo, age_up, seroprev) %>%
    summarise(across(c(pred_median, pred_q5, pred_q95), mean), .groups = "drop") %>%
    mutate(model = MODEL_LABELS[[model]])
})

# Fit statistics per model: all survey age groups (panel A) and the held-out surveys.
# No CrI coverage: the CrI is for the true seroprevalence, while the observed
# proportions (often 2-10 people per age group) also carry sampling noise.
calibration_summary <- sero_validation %>%
  group_by(model) %>%
  summarise(n_age_groups = n(),
            r2           = cor(seroprev, pred_median)^2,
            rmse         = sqrt(mean((seroprev - pred_median)^2)),
            .groups = "drop") %>%
  left_join(heldout_validation %>%
              group_by(model) %>%
              summarise(heldout_rmse = sqrt(mean((seroprev - pred_median)^2)), .groups = "drop"),
            by = "model")
print(calibration_summary, width = Inf)

dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)
write_csv(calibration_summary, file.path(TABLE_DIR, "sero_calibration_models_summary.csv"))

#------------------------------------------------------------------------------
# 3. FIGURE S14
#------------------------------------------------------------------------------

# Panel A: predicted vs observed, one panel per model (as Fig 7A)
stat_labels <- calibration_summary %>%
  mutate(model = factor(model, levels = model_levels),
         label = sprintf("R² = %.3f\nRMSE = %.3f", r2, rmse))

figS15a <- sero_validation %>%
  ggplot(aes(x = seroprev, y = pred_median)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.6) +
  geom_errorbar(aes(ymin = pred_q5, ymax = pred_q95, color = age_group),
                alpha = 0.3, linewidth = 0.3) +
  geom_point(aes(color = age_group, size = tests), alpha = 0.6) +
  geom_text(data = stat_labels, aes(x = 0.03, y = 0.97, label = label),
            hjust = 0, vjust = 1, size = 3, lineheight = 0.9) +
  facet_wrap(~model, ncol = 2) +
  scale_color_manual(values = AGE_GROUP_COLOURS) +
  scale_size_continuous(range = c(0.8, 3.5), breaks = c(2, 5, 10)) +   # 2014 age groups: 1–13 people
  scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  theme_Publication(base_size = 11) +
  labs(x = "Observed seroprevalence", y = "Model-predicted seroprevalence",
       color = "Age group", size = "Sample size", tag = "A") +
  theme(legend.position = "bottom", legend.box = "vertical",
        strip.text = element_text(size = 9)) +
  guides(color = guide_legend(order = 1, nrow = 1, override.aes = list(size = 3)),
         size  = guide_legend(order = 2, nrow = 1))

# Panel B: held-out surveys, observed (black, 95% Wilson CI) and each model's curve
figS15b <- heldout_plot_obs %>%
  mutate(study_label = factor(study_label, study_levels)) %>%
  ggplot(aes(x = age_mid)) +
  geom_line(data = heldout_predicted %>% mutate(study_label = factor(study_label, study_levels)),
            aes(x = age, y = pred_median, color = model), linewidth = 0.8) +
  geom_errorbar(aes(ymin = seroprev_lower, ymax = seroprev_upper), width = 0.5, alpha = 0.6) +
  geom_point(aes(y = seroprev), size = 1.8) +
  facet_wrap(~study_label, ncol = 2, scales = "free_x") +
  scale_color_manual(values = MODEL_COLORS[model_levels], name = NULL) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  theme_Publication(base_size = 11) +
  labs(x = "Age (years)", y = "Seroprevalence", tag = "B") +
  theme(legend.position = "bottom", strip.text = element_text(size = 9)) +
  guides(color = guide_legend(nrow = 1))

figS15 <- figS15a / figS15b + plot_layout(heights = c(1.4, 1))

save_fig(figS15, "sero_calibration_models", width = 17.8, height = 26, out_dir = OUT_DIR)
