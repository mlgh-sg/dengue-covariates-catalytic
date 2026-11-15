#==============================================================================
# FIGURE S16: PRIOR VS POSTERIOR (real data, full model)
#==============================================================================
#
# Are the key findings data-driven or prior-dominated? For each parameter the
# posterior density is overlaid on its prior, with two summaries:
#   shift     — (posterior median − prior mean) / prior SD
#   narrowing — prior SD / posterior SD (> 1: the data narrowed the prior)
#
# Parameters (priors as in model/bayesian-hierarchical-catalytic-model-covariates.stan):
#   yearly_rho               ~ normal(0.8, 0.05)    AR(2) φ1
#   yearly_rho1              ~ normal(0.1, 0.05)    AR(2) φ2
#   alpha_surv_prov          ~ normal(0.6, 0.4)     surveillance capacity, province
#   alpha_surv_dist          ~ normal(1.0, 0.3)     surveillance capacity, district
#   sigma_lam_H_recent_logit ~ half-normal(0, 0.5)  between-district SD of the history level
#   sigma_prov_gamma_logit   ~ exponential(1)       between-province SD of gamma (non-centred)
# Keep this table in sync with the Stan model if priors change.
#
# HOW TO RUN: open the RStudio project and Source this file (about 20 seconds,
# mostly loading the fit).
#
# INPUT:   output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds
# OUTPUTS: figures/supplementary/figS16_prior_sensitivity_check.pdf / .png
#          output/tables/prior_sensitivity_summary.csv
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETTINGS
#------------------------------------------------------------------------------

library(tidyverse)
library(posterior)

source("script/00-functions.R")
source("script/04-analysis/figure-numbers.R")

FIT_FILE  <- "output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds"
# Panels whose annotation goes top-right (posterior on the left of the panel);
# the others are annotated top-left
ANNOTATION_RIGHT <- c("yearly_rho", "alpha_surv_prov", "alpha_surv_dist", "sigma_prov_gamma_logit")
OUT_DIR   <- NULL    # NULL = figures/supplementary; set a folder for test runs
TABLE_DIR <- "output/tables"

# Prior specifications. dist: "normal" | "half_normal" (normal(0, b) on a <lower=0> parameter)
# | "exponential" (rate a). For each, the prior mean and SD are derived below.
# label = plotmath string (facets use label_parsed), so Greek letters also survive
# in the PDF: text in double quotes, phi[1] = subscripted phi, bold() = strip font
priors <- tribble(
  ~param,                     ~dist,         ~a,   ~b,   ~label,
  "yearly_rho",               "normal",      0.8,  0.05, 'bold("AR(2) "*phi[1]*" (yearly_rho)")',
  "yearly_rho1",              "normal",      0.1,  0.05, 'bold("AR(2) "*phi[2]*" (yearly_rho1)")',
  "alpha_surv_prov",          "normal",      0.6,  0.4,  'bold("Surv. capacity - province (alpha_surv_prov)")',
  "alpha_surv_dist",          "normal",      1.0,  0.3,  'bold("Surv. capacity - district (alpha_surv_dist)")',
  "sigma_lam_H_recent_logit", "half_normal", 0,    0.5,  'bold("History level SD (sigma_lam_H_recent_logit)")',
  "sigma_prov_gamma_logit",   "exponential", 1,    NA,   'bold("Province gamma SD (sigma_prov_gamma_logit)")'
) %>%
  mutate(
    prior_text = case_when(dist == "normal"      ~ sprintf("N(%.2f, %.2f)", a, b),
                           dist == "half_normal" ~ sprintf("Half-N(0, %.2f)", b),
                           dist == "exponential" ~ sprintf("Exp(%.0f)", a)),
    prior_mean = case_when(dist == "normal"      ~ a,
                           dist == "half_normal" ~ b * sqrt(2 / pi),
                           dist == "exponential" ~ 1 / a),
    prior_sd   = case_when(dist == "normal"      ~ b,
                           dist == "half_normal" ~ b * sqrt(1 - 2 / pi),
                           dist == "exponential" ~ 1 / a),
    label = factor(label, levels = label)
  )

#' Prior density on a grid
#'
#' @param dist, a, b Prior specification (see the priors table)
#' @param x Grid of values
#' @return Density values
prior_density <- function(dist, a, b, x) {
  switch(dist,
         normal      = dnorm(x, a, b),
         half_normal = ifelse(x >= 0, 2 * dnorm(x, 0, b), 0),
         exponential = ifelse(x >= 0, dexp(x, a), 0))
}

#------------------------------------------------------------------------------
# 1. POSTERIOR DRAWS
#------------------------------------------------------------------------------

fit      <- readRDS(FIT_FILE)
draws_df <- as_draws_df(subset_draws(fit$draws, variable = priors$param))
rm(fit)

draws_long <- draws_df %>%
  as_tibble() %>%
  select(all_of(priors$param)) %>%
  pivot_longer(everything(), names_to = "param", values_to = "value") %>%
  left_join(priors %>% select(param, label), by = "param")

#------------------------------------------------------------------------------
# 2. SUMMARY: SHIFT AND NARROWING
#------------------------------------------------------------------------------

prior_summary <- draws_long %>%
  group_by(param) %>%
  summarise(post_median = median(value), post_sd = sd(value),
            post_q5 = quantile(value, 0.05), post_q95 = quantile(value, 0.95), .groups = "drop") %>%
  left_join(priors, by = "param") %>%
  mutate(shift_prior_sds = (post_median - prior_mean) / prior_sd,
         narrowing_ratio = prior_sd / post_sd) %>%
  arrange(label)

prior_summary %>%
  select(param, prior_text, post_median, post_q5, post_q95, shift_prior_sds, narrowing_ratio) %>%
  print()

#------------------------------------------------------------------------------
# 3. FIGURE S16: PRIOR VS POSTERIOR DENSITIES
#------------------------------------------------------------------------------

# Prior curves over a range covering both the prior (mean ± 4 SD) and the posterior
prior_curves <- prior_summary %>%
  left_join(draws_long %>% group_by(param) %>%
              summarise(v_min = min(value), v_max = max(value), .groups = "drop"),
            by = "param") %>%
  mutate(x_min = pmin(v_min, prior_mean - 4 * prior_sd),
         x_max = pmax(v_max, prior_mean + 4 * prior_sd),
         x_min = if_else(dist == "normal", x_min, pmax(x_min, 0))) %>%
  rowwise() %>%
  mutate(curve = list(tibble(x = seq(x_min, x_max, length.out = 500)) %>%
                        mutate(density = prior_density(dist, a, b, x)))) %>%
  ungroup() %>%
  select(param, label, curve) %>%
  unnest(curve)

panel_text <- prior_summary %>%
  mutate(annotation = sprintf("Prior: %s\nPosterior: %.3f [%.3f, %.3f]\nShift: %+.1f prior SDs\nNarrowing: %.1f×",
                              prior_text, post_median, post_q5, post_q95,
                              shift_prior_sds, narrowing_ratio)) %>%
  left_join(prior_curves %>% group_by(param) %>%
              summarise(x_left = min(x), x_right = max(x), .groups = "drop"),
            by = "param") %>%
  # Put the text on the side of the panel away from the posterior mass
  mutate(side  = if_else(param %in% ANNOTATION_RIGHT, "right", "left"),
         x_pos = if_else(side == "right", x_right, x_left),
         hjust = if_else(side == "right", 1, 0))

figS13 <- ggplot() +
  geom_density(data = draws_long, aes(x = value, color = "Posterior"),
               fill = alpha("#386cb0", 0.4), linewidth = 0.5) +
  geom_line(data = prior_curves, aes(x = x, y = density, color = "Prior"),
            linetype = "dashed", linewidth = 0.8) +
  geom_vline(data = priors, aes(xintercept = prior_mean),
             linetype = "dotted", color = "gray40", linewidth = 0.4) +
  geom_text(data = panel_text, aes(x = x_pos, y = Inf, label = annotation, hjust = hjust),
            vjust = 1.3, size = 2.2, color = "gray20", lineheight = 1.2) +
  facet_wrap(~label, scales = "free", ncol = 2, labeller = label_parsed) +
  scale_color_manual(values = c("Posterior" = "#386cb0", "Prior" = "#ef3b2c")) +
  guides(color = guide_legend(override.aes = list(fill = c(alpha("#386cb0", 0.4), NA),
                                                  linetype = c("solid", "dashed")))) +
  labs(x = "Parameter value", y = "Density", color = NULL) +
  theme_Publication(base_size = 11) +
  theme(legend.position = "bottom", strip.text = element_text(size = 8.5))

save_fig(figS13, "prior_sensitivity_check", width = 17.8, height = 20, out_dir = OUT_DIR)

#------------------------------------------------------------------------------
# 4. TABLE
#------------------------------------------------------------------------------

dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)
write_csv(prior_summary %>%
            select(param, prior_text, prior_mean, prior_sd, post_median, post_q5, post_q95,
                   post_sd, shift_prior_sds, narrowing_ratio),
          file.path(TABLE_DIR, "prior_sensitivity_summary.csv"))
