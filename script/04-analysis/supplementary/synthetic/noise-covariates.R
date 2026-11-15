#==============================================================================
# FIGURE S8: ROBUSTNESS TO AN UNINFORMATIVE (NOISE) COVARIATE (het10)
#==============================================================================
#
# Each data scenario (S1–S4) is refitted with one extra district FOI covariate
# that is pure white noise (alpha_X_dist[4], true coefficient = 0), with no
# serosurvey, a serosurvey at the end of 2014, or one at the end of 2019
# (12 fits). The model should give the noise covariate a coefficient near zero
# while still recovering the real covariate coefficients.
#
#   Rows    = serosurvey condition (none / end of 2014 / end of 2019)
#   Columns = FOI coefficients | reporting-rate coefficients
#   Points  = posterior median and 90% CrI per scenario; black triangle = truth;
#             the noise covariate column is shaded
#
# HOW TO RUN: open the RStudio project and Source this file (about a minute;
# loading the 12 fits takes most of it).
#
# INPUTS:  output/fits/synthetic/heterogeneity_10/noise/fit_scenario_<N>_noise[_sero2014|_sero2019].rds
#          output/synthetic_dengue_data_all_scenarios_het10.rds (true parameters)
# OUTPUTS: figures/supplementary/figS8_noise_covariate_robustness.pdf / .png
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETUP
#------------------------------------------------------------------------------

source("script/04-analysis/helpers/synthetic-helpers.R")   # het_jobs(), true_covariate_table()
source("script/04-analysis/figure-numbers.R")              # save_fig()

HET        <- "10"     # heterogeneity level (as main Fig 1–2)
OUT_DIR    <- NULL     # NULL = figures/supplementary; set a folder for test runs
FIG_WIDTH  <- 17.8     # cm
FIG_HEIGHT <- 20       # cm

# Serosurvey conditions (het_jobs() codes -> row labels)
SERO_LABELS <- c("none" = "No seroprevalence",
                 "2014" = "Seroprevalence\nend of 2014",
                 "2019" = "Seroprevalence\nend of 2019")

# Covariate axis labels (true_covariate_table() labels -> two-line labels);
# the noise covariate is added in section 1
COV_LABELS <- c(
  "Rainfall (prov)"     = "Rainfall\n(province)",
  "Temperature (prov)"  = "Temperature\n(province)",
  "Urbanisation (dist)" = "Urbanisation\n(district)",
  "Pop. density (dist)" = "Pop. density\n(district)",
  "Humidity (dist)"     = "Humidity\n(district)",
  "Noise (dist)"        = "Noise\n(district)",
  "Surveillance (prov)" = "Surveillance\n(province)",
  "Surveillance (dist)" = "Surveillance\n(district)"
)

SCENARIO_COLOURS <- c("S1" = "#386cb0", "S2" = "#fdb462", "S3" = "#7fc97f",
                      "S4" = "#ef3b2c", "True value" = "black")

#------------------------------------------------------------------------------
# 1. TRUE COEFFICIENTS (real covariates + the noise covariate, true value 0)
#------------------------------------------------------------------------------

tp <- load_het_truth(HET)

true_cov <- true_covariate_table(tp) %>%
  bind_rows(tibble(parameter = "alpha_X_dist[4]", param_label = "Noise (dist)",
                   true_value = 0, type = "FOI"))

#------------------------------------------------------------------------------
# 2. COEFFICIENT ESTIMATES FROM THE 12 NOISE FITS
#------------------------------------------------------------------------------

jobs <- het_jobs(HET, "noise")
missing <- !file.exists(jobs$fit_path)
if (any(missing)) warning("Missing fits skipped: ", paste(basename(jobs$fit_path[missing]), collapse = ", "))
jobs <- jobs[!missing, ]

# Only the summary is needed from each fit (read one at a time; fits are large)
coef_est <- pmap_dfr(jobs, function(scenario_num, sero, fit_path, ...) {
  readRDS(fit_path)$summary %>%
    filter(variable %in% true_cov$parameter) %>%
    select(parameter = variable, median, q5, q95) %>%
    mutate(scenario = paste0("S", scenario_num), sero = sero)
}) %>%
  left_join(true_cov, by = "parameter") %>%
  mutate(in_ci = q5 <= true_value & true_value <= q95)

# Noise coefficient per fit (for the text): should be near 0 with the CrI covering 0
coef_est %>%
  filter(parameter == "alpha_X_dist[4]") %>%
  select(sero, scenario, median, q5, q95, in_ci) %>%
  mutate(across(c(median, q5, q95), ~ round(.x, 3))) %>%
  arrange(sero, scenario) %>%
  print(n = Inf)

#------------------------------------------------------------------------------
# 3. FIGURE S8
#------------------------------------------------------------------------------

# Estimates plus one "True value" point per covariate and sero condition
plot_data <- bind_rows(
  coef_est %>% mutate(estimate_type = "Estimated"),
  true_cov %>%
    cross_join(tibble(sero = unique(coef_est$sero))) %>%
    mutate(scenario = "True value", median = true_value, q5 = true_value, q95 = true_value,
           estimate_type = "True")
) %>%
  mutate(scenario    = factor(scenario, levels = names(SCENARIO_COLOURS)),
         sero        = factor(SERO_LABELS[sero], levels = SERO_LABELS),
         param_label = factor(COV_LABELS[param_label], levels = COV_LABELS))

# Grey band behind the noise covariate (FOI columns only). Positions on the
# discrete axis are 1, 2, ... within the FOI facet; the FOI covariates come first
# in COV_LABELS, so the noise column sits at its index there
noise_x     <- which(names(COV_LABELS) == "Noise (dist)")
noise_shade <- tibble(type = "FOI", xmin = noise_x - 0.5, xmax = noise_x + 0.5)

# Coefficient recovery with a noise covariate: rows = sero condition, columns = FOI | reporting
figS7 <- plot_data %>%
  ggplot(aes(x = param_label, y = median, color = scenario, shape = estimate_type)) +
  geom_rect(data = noise_shade, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey90") +
  geom_hline(yintercept = 0, linetype = 2, color = "red", linewidth = 0.3) +
  geom_point(position = position_dodge(0.7), size = 2) +
  geom_errorbar(aes(ymin = q5, ymax = q95), width = 0.3,
                position = position_dodge(0.7), linewidth = 0.4) +
  facet_grid(sero ~ type, scales = "free_x", space = "free_x") +
  scale_color_manual(values = SCENARIO_COLOURS) +
  scale_shape_manual(values = c("Estimated" = 16, "True" = 17), guide = "none") +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "Coefficient estimate (standardised)", color = NULL) +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8.5),
        strip.text  = element_text(size = 9))

print(figS7)
save_fig(figS7, "noise_covariate_robustness", width = FIG_WIDTH, height = FIG_HEIGHT, out_dir = OUT_DIR)
