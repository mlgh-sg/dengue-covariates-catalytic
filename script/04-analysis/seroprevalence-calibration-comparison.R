#==============================================================================
# SEROPREVALENCE CALIBRATION COMPARISON ACROSS ALL 4 MODEL SCENARIOS
# Supplementary figures: predicted vs observed seroprevalence for each model
#==============================================================================
#
# This script produces supplementary figures comparing seroprevalence calibration
# across all 4 real data model scenarios:
#   - Full model (covariates + seroprevalence)
#   - No covariates (no covariates + seroprevalence)
#   - No seroprevalence (covariates + no seroprevalence)
#   - Case data only (no covariates + no seroprevalence)
#
# For models without seroprevalence in the likelihood, posterior predictive
# seroprevalence is generated from FOI posterior draws — this serves as an
# external validation (simulation-based calibration).
#
# OUTPUTS:
# --------
# figures/supplementary/figS_sero_calibration_full.pdf
# figures/supplementary/figS_sero_calibration_nocov.pdf
# figures/supplementary/figS_sero_calibration_nosero.pdf
# figures/supplementary/figS_sero_calibration_caseonly.pdf
# figures/supplementary/figS_sero_curves_combined.pdf  (combined age curves, no CrI)
#
#==============================================================================

#==============================================================================
# 0. SETUP
#==============================================================================

library(tidyverse)
library(posterior)
library(patchwork)
library(binom)
library(readxl)

source("script/00-functions.R")

# Province names and metadata
provinces_name <- c(
  "DKI JAKARTA", "JAWA BARAT", "JAWA TENGAH",
  "DAERAH ISTIMEWA YOGYAKARTA", "JAWA TIMUR", "BANTEN", "BALI"
)

province_labels <- c(
  "DKI JAKARTA" = "Jakarta",
  "JAWA BARAT" = "West Java",
  "JAWA TENGAH" = "Central Java",
  "DAERAH ISTIMEWA YOGYAKARTA" = "Yogyakarta",
  "JAWA TIMUR" = "East Java",
  "BANTEN" = "Banten",
  "BALI" = "Bali"
)

province_order <- c("Banten", "Jakarta", "West Java", "Central Java",
                    "Yogyakarta", "East Java", "Bali")

# Model labels and colors (consistent with main analysis)
model_keys <- c("cov + sero", "nocov + sero", "cov + nosero", "nocov + nosero")

model_labels <- c(
  "cov + sero"     = "Full model",
  "nocov + sero"   = "No covariates",
  "cov + nosero"   = "No seroprevalence",
  "nocov + nosero" = "Case data only"
)

model_colors <- c(
  "Full model"        = "#386cb0",
  "No covariates"     = "#fdb462",
  "No seroprevalence" = "#7fc97f",
  "Case data only"    = "#ef3b2c"
)

# Models that include seroprevalence in the likelihood (fitted models)
# vs models where seroprevalence is purely posterior predictive (external validation)
sero_in_likelihood <- c("cov + sero" = TRUE, "nocov + sero" = TRUE,
                        "cov + nosero" = FALSE, "nocov + nosero" = FALSE)

#==============================================================================
# 1. LOAD DATA AND MODEL FITS
#==============================================================================

cat("Loading data and model fits...\n")

admin2_list <- read_csv("data/raw/admin2_list.csv") %>% janitor::clean_names()

district_lookup <- admin2_list %>%
  filter(admin1 %in% provinces_name) %>%
  group_by(admin1) %>%
  mutate(district_idx_in_prov = row_number()) %>%
  ungroup() %>%
  mutate(district_idx = row_number()) %>%
  select(district_idx, idadmin1, idadmin2, admin1, admin2, district_idx_in_prov, region) %>%
  mutate(admin1_label = factor(province_labels[admin1], levels = province_order))

fits <- list(
  `cov + sero`     = readRDS("output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds"),
  `nocov + sero`   = readRDS("output/fits/real/fit_proper_model_nocovariates_java_bali_seroprevalence.rds"),
  `cov + nosero`   = readRDS("output/fits/real/fit_proper_model_covariates_java_bali_noseroprevalence.rds"),
  `nocov + nosero` = readRDS("output/fits/real/fit_proper_model_nocovariates_java_bali_noseroprevalence.rds")
)

# Load seroprevalence survey data
seroprev_observed <- read_excel("data/raw/seroprev_study_data_bali.xlsx") %>%
  left_join(district_lookup %>% select(admin2, district_idx, admin1, admin1_label),
            by = "admin2") %>%
  filter(!is.na(district_idx)) %>%
  mutate(
    age_mid = (age_lo + age_up) / 2,
    study_id = paste0(admin2, "_", year),
    seroprev_lower = binom.confint(pos, tests, methods = "wilson")$lower,
    seroprev_upper = binom.confint(pos, tests, methods = "wilson")$upper
  )

cat(paste0("  Found ", n_distinct(seroprev_observed$study_id), " studies, ",
           nrow(seroprev_observed), " observations\n"))

# Selected studies for Panel B age curves
selected_study_ids <- c("PONOROGO_2014", "TANGERANG_2014",
                        "KOTA YOGYAKARTA_2016", "KOTA DENPASAR_2020")

#==============================================================================
# 2. HELPER FUNCTIONS
#==============================================================================

#' Predict seroprevalence for an age range from posterior FOI draws
#'
#' @param draws Posterior draws object from CmdStanR fit
#' @param district_idx District index in the model
#' @param survey_year Year the survey was conducted
#' @param age_lo Lower bound of age range
#' @param age_up Upper bound of age range
#' @param n_samples Number of posterior samples to use
#' @return Tibble with median and 90% CrI of predicted seroprevalence
predict_seroprev_range <- function(draws, district_idx, survey_year, age_lo, age_up,
                                   n_samples = 500) {
  n_draws <- ndraws(draws)
  sample_idx <- sample(1:n_draws, min(n_samples, n_draws))

  ages <- seq(ceiling(age_lo), floor(age_up))
  if (length(ages) == 0) ages <- round((age_lo + age_up) / 2)

  seroprev_by_age <- sapply(ages, function(age) {
    foi_samples <- matrix(0, nrow = length(sample_idx), ncol = age)

    for (a in 1:age) {
      exposure_year <- survey_year - age + a - 1

      if (exposure_year >= 2016 && exposure_year <= 2024) {
        year_idx <- exposure_year - 2015
        param_name <- paste0("lam_t[", district_idx, ",", year_idx, "]")
        foi_samples[, a] <- as.vector(draws[, , param_name])[sample_idx]
      } else if (exposure_year >= 2006 && exposure_year <= 2015) {
        recent_idx <- 2016 - exposure_year
        param_name <- paste0("lam_H_recent[", district_idx, ",", recent_idx, "]")
        foi_samples[, a] <- as.vector(draws[, , param_name])[sample_idx]
      } else {
        foi_samples[, a] <- as.vector(draws[, , "lam_H_constant"])[sample_idx]
      }
    }

    cumulative_foi <- rowSums(foi_samples)
    1 - exp(-4 * cumulative_foi)
  })

  if (is.matrix(seroprev_by_age)) {
    seroprev_samples <- rowMeans(seroprev_by_age)
  } else {
    seroprev_samples <- seroprev_by_age
  }

  tibble(
    seroprev_pred_median = median(seroprev_samples),
    seroprev_pred_q5     = quantile(seroprev_samples, 0.05),
    seroprev_pred_q95    = quantile(seroprev_samples, 0.95)
  )
}

#==============================================================================
# 3. COMPUTE PREDICTIONS FOR ALL MODELS
#==============================================================================

cat("Computing seroprevalence predictions for all models...\n")

# Get study info for Panel B
selected_studies <- seroprev_observed %>%
  filter(study_id %in% selected_study_ids) %>%
  group_by(study_id, admin2, admin1_label, year, district_idx) %>%
  summarise(
    min_age = min(age_lo),
    max_age = max(age_up),
    .groups = "drop"
  ) %>%
  mutate(
    admin2_title = str_to_title(admin2),
    age_min = case_when(
      study_id %in% c("PONOROGO_2014", "TANGERANG_2014") ~ 1,
      study_id == "KOTA YOGYAKARTA_2016" ~ 1,
      study_id == "KOTA DENPASAR_2020" ~ 18,
      TRUE ~ min_age
    ),
    age_max = case_when(
      study_id %in% c("PONOROGO_2014", "TANGERANG_2014") ~ 18,
      study_id == "KOTA YOGYAKARTA_2016" ~ 10,
      study_id == "KOTA DENPASAR_2020" ~ 70,
      TRUE ~ max_age
    )
  )

# Compute predictions for each model
all_validation   <- list()
all_age_curves   <- list()

for (model_key in model_keys) {
  model_label <- model_labels[model_key]
  cat(paste0("  Processing: ", model_label, "\n"))

  draws <- fits[[model_key]]$draws

  # Panel A: scatter validation — predicted vs observed
  validation <- seroprev_observed %>%
    rowwise() %>%
    mutate(
      pred_result = list(predict_seroprev_range(draws, district_idx, year, age_lo, age_up))
    ) %>%
    ungroup() %>%
    unnest(pred_result) %>%
    mutate(model = model_label)

  all_validation[[model_key]] <- validation

  # Panel B: age-seroprevalence curves for selected studies
  age_curves <- map_dfr(1:nrow(selected_studies), function(i) {
    study    <- selected_studies[i, ]
    age_seq  <- seq(study$age_min, study$age_max, by = 1)

    map_dfr(age_seq, function(age) {
      pred <- predict_seroprev_range(draws, study$district_idx,
                                     study$year, age, age, n_samples = 500)
      pred %>% mutate(
        study_id    = study$study_id,
        study_label = paste0(study$admin2_title, " (", study$year, ")"),
        age         = age,
        model       = model_label
      )
    })
  })

  all_age_curves[[model_key]] <- age_curves
}

# Combine across models
validation_all <- bind_rows(all_validation) %>%
  mutate(model = factor(model, levels = model_labels))

age_curves_all <- bind_rows(all_age_curves) %>%
  mutate(model = factor(model, levels = model_labels))

#==============================================================================
# 4. INDIVIDUAL FIGURES PER MODEL (Panel A + Panel B)
#==============================================================================

cat("Creating individual calibration figures per model...\n")

# Age group breaks for Panel A
age_group_colors <- c("0-4 yrs"   = "#fdb462",
                      "5-9 yrs"   = "#386cb0",
                      "10-14 yrs" = "#7fc97f",
                      "15+ yrs"   = "#ef3b2c")

# Observed data for Panel B
seroprev_observed_selected <- seroprev_observed %>%
  filter(study_id %in% selected_study_ids) %>%
  left_join(selected_studies %>% select(study_id, admin2_title), by = "study_id") %>%
  mutate(study_label = paste0(admin2_title, " (", year, ")"))

individual_figs <- list()

for (model_key in model_keys) {
  model_label <- model_labels[model_key]
  in_likelihood <- sero_in_likelihood[model_key]

  # Label to indicate whether seroprevalence was used in fitting
  likelihood_note <- if (in_likelihood) {
    "Seroprevalence included in likelihood"
  } else {
    "External validation — seroprevalence not in likelihood"
  }

  # ---- Panel A: predicted vs observed scatter ----
  vdat <- all_validation[[model_key]] %>%
    mutate(age_group = cut(age_mid,
                           breaks = c(0, 5, 10, 15, 100),
                           labels = c("0-4 yrs", "5-9 yrs", "10-14 yrs", "15+ yrs")))

  rsq  <- cor(vdat$seroprev, vdat$seroprev_pred_median)^2
  rmse <- sqrt(mean((vdat$seroprev - vdat$seroprev_pred_median)^2))

  panel_a <- vdat %>%
    ggplot(aes(x = seroprev, y = seroprev_pred_median)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "gray40", linewidth = 0.8) +
    geom_point(aes(color = age_group, size = tests), alpha = 0.6) +
    geom_errorbar(aes(ymin = seroprev_pred_q5, ymax = seroprev_pred_q95,
                      color = age_group), alpha = 0.3, linewidth = 0.3) +
    scale_color_manual(values = age_group_colors) +
    scale_size_continuous(range = c(1, 4), breaks = c(10, 50, 100, 200)) +
    scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    annotate("text", x = 0.05, y = 0.95,
             label = paste0("R² = ", round(rsq, 3), "\nRMSE = ", round(rmse, 3)),
             hjust = 0, size = 3) +
    annotate("text", x = 0.5, y = 0.02,
             label = likelihood_note, hjust = 0.5, size = 2.5,
             color = ifelse(in_likelihood, "#386cb0", "#ef3b2c"),
             fontface = "italic") +
    theme_Publication(base_size = 8) +
    labs(x = "Observed seroprevalence",
         y = "Model-predicted seroprevalence",
         color = "Age group",
         size = "Sample size",
         tag = "A") +
    theme(legend.position = "inside",
          legend.position.inside = c(0.6, 0.075),
          legend.box = "vertical",
          legend.background = element_rect(fill = "transparent")) +
    guides(color = guide_legend(order = 1, override.aes = list(size = 3)),
           size  = guide_legend(order = 2))

  # ---- Panel B: age-seroprevalence curves ----
  curves_dat <- all_age_curves[[model_key]]

  panel_b <- seroprev_observed_selected %>%
    ggplot(aes(x = age_mid)) +
    geom_ribbon(data = curves_dat,
                aes(x = age, ymin = seroprev_pred_q5, ymax = seroprev_pred_q95),
                fill = "#386cb0", alpha = 0.3) +
    geom_line(data = curves_dat,
              aes(x = age, y = seroprev_pred_median),
              color = "#386cb0", linewidth = 0.8) +
    geom_point(aes(y = seroprev), size = 2, alpha = 0.7) +
    geom_errorbar(aes(ymin = seroprev_lower, ymax = seroprev_upper),
                  width = 0.5, alpha = 0.5) +
    facet_wrap(~study_label, ncol = 1, scales = "free_x") +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    theme_Publication(base_size = 8) +
    labs(x = "Age (years)", y = "Seroprevalence", tag = "B") +
    theme(strip.text = element_text(size = 7))

  # ---- Combine ----
  combined <- panel_a / panel_b +
    plot_layout(heights = c(1.2, 1)) +
    plot_annotation(
      subtitle = paste0("Model: ", model_label),
      theme = theme(plot.subtitle = element_text(size = 9, face = "bold"))
    )

  individual_figs[[model_key]] <- combined

  # Save
  file_suffix <- gsub(" ", "_", gsub("[^a-zA-Z ]", "", model_label))
  ggsave(
    paste0("figures/supplementary/figS_sero_calibration_", tolower(file_suffix), ".pdf"),
    combined, width = 9.2, height = 16, units = "cm"
  )
  ggsave(
    paste0("figures/supplementary/figS_sero_calibration_", tolower(file_suffix), ".png"),
    combined, width = 9.2, height = 16, units = "cm", dpi = 300
  )

  cat(paste0("    Saved: ", model_label, " (R² = ", round(rsq, 3),
             ", RMSE = ", round(rmse, 3), ")\n"))
}

#==============================================================================
# 5. COMBINED FIGURE: AGE-SEROPREVALENCE CURVES FOR ALL MODELS
# All 4 model lines shown together per study, no CrI for clarity
#==============================================================================

cat("Creating combined age-seroprevalence figure...\n")

fig_combined <- seroprev_observed_selected %>%
  ggplot(aes(x = age_mid)) +
  # Observed data points and error bars (black)
  geom_point(aes(y = seroprev), size = 2, color = "black", alpha = 0.8) +
  geom_errorbar(aes(ymin = seroprev_lower, ymax = seroprev_upper),
                width = 0.5, color = "black", alpha = 0.6) +
  # Model lines — one per model, colored by model
  geom_line(data = age_curves_all,
            aes(x = age, y = seroprev_pred_median, color = model),
            linewidth = 0.8) +
  facet_wrap(~study_label, ncol = 2, scales = "free_x") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_color_manual(values = model_colors, name = "Model") +
  theme_Publication(base_size = 8) +
  labs(x = "Age (years)", y = "Seroprevalence") +
  theme(
    legend.position = "bottom",
    legend.title    = element_text(size = 8),
    legend.text     = element_text(size = 7),
    strip.text      = element_text(size = 7)
  ) +
  guides(color = guide_legend(nrow = 2))

ggsave("figures/supplementary/figS_sero_curves_combined.pdf",
       fig_combined, width = 18.4, height = 14, units = "cm")
ggsave("figures/supplementary/figS_sero_curves_combined.png",
       fig_combined, width = 18.4, height = 14, units = "cm", dpi = 300)

cat("Saved: figS_sero_curves_combined\n")

#==============================================================================
# 6. SUMMARY TABLE OF FIT STATISTICS ACROSS MODELS
#==============================================================================

cat("\nSeroprevalence calibration summary:\n")

fit_stats <- map_dfr(model_keys, function(model_key) {
  vdat <- all_validation[[model_key]]
  tibble(
    model          = model_labels[model_key],
    in_likelihood  = sero_in_likelihood[model_key],
    n_obs          = nrow(vdat),
    r_squared      = round(cor(vdat$seroprev, vdat$seroprev_pred_median)^2, 3),
    rmse           = round(sqrt(mean((vdat$seroprev - vdat$seroprev_pred_median)^2)), 3),
    coverage_90    = round(mean(vdat$seroprev >= vdat$seroprev_pred_q5 &
                                  vdat$seroprev <= vdat$seroprev_pred_q95), 3)
  )
})

print(fit_stats)

write_csv(fit_stats, "output/tables/sero_calibration_fit_stats.csv")
cat("\nSaved fit statistics to output/tables/sero_calibration_fit_stats.csv\n")
cat("Done.\n")
