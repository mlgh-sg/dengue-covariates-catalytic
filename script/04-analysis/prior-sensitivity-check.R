#==============================================================================
# PRIOR SENSITIVITY CHECK
# Are AR(2) and surveillance capacity findings data-driven or prior-dominated?
#==============================================================================
#
# For each key parameter, overlay posterior density with prior density.
# If posterior ≈ prior → prior-dominated (need sensitivity runs).
# If posterior shifts and narrows → data-driven finding.
#
# Parameters checked (priors from Stan model):
#   yearly_rho      ~ Normal(0.8, 0.05)   [constrained to (-0.99, 0.99)]
#   yearly_rho1     ~ Normal(0.1, 0.05)   [constrained to (-0.99, 0.99)]
#   alpha_surv_prov ~ Normal(0.6, 0.4)
#   alpha_surv_dist ~ Normal(1.0, 0.3)
#
# POST-PROCESSING ONLY — reads from existing fit, writes only to
# figures/supplementary/figS12_prior_sensitivity_check.pdf / .png
#
#==============================================================================

#==============================================================================
# 0. SETUP
#==============================================================================

library(tidyverse)
library(posterior)
library(patchwork)

source("script/00-functions.R")

#==============================================================================
# 1. LOAD FULL MODEL FIT (real data, covariates + seroprevalence)
#==============================================================================

cat("Loading full model fit...\n")
fit <- readRDS("output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds")

# Extract draws for the 4 parameters of interest
params <- c("yearly_rho", "yearly_rho1", "alpha_surv_prov", "alpha_surv_dist")

draws_df <- as_draws_df(subset_draws(fit$draws, variable = params))

cat("Draws extracted.\n")

#==============================================================================
# 2. DEFINE PRIOR SPECIFICATIONS
#==============================================================================

priors <- tribble(
  ~param,            ~prior_mean, ~prior_sd,  ~label,
  "yearly_rho",      0.8,         0.05,        "AR(2) φ₁ (yearly_rho)",
  "yearly_rho1",     0.1,         0.05,        "AR(2) φ₂ (yearly_rho1)",
  "alpha_surv_prov", 0.6,         0.4,         "Surv. capacity – province (α_surv_prov)",
  "alpha_surv_dist", 1.0,         0.3,         "Surv. capacity – district (α_surv_dist)"
)

#==============================================================================
# 3. COMPUTE SUMMARY METRICS
# Shift: how many prior SDs has the posterior median moved from the prior mean?
# Narrowing: ratio of prior SD to posterior SD (>1 = posterior is narrower)
#==============================================================================

posterior_summary <- draws_df %>%
  pivot_longer(cols = all_of(params), names_to = "param", values_to = "value") %>%
  group_by(param) %>%
  summarise(
    post_mean   = mean(value),
    post_median = median(value),
    post_sd     = sd(value),
    post_q5     = quantile(value, 0.05),
    post_q95    = quantile(value, 0.95),
    .groups     = "drop"
  ) %>%
  left_join(priors, by = "param") %>%
  mutate(
    shift_prior_sds = (post_median - prior_mean) / prior_sd,
    narrowing_ratio = prior_sd / post_sd
  )

cat("\n=== Prior Sensitivity Summary ===\n")
posterior_summary %>%
  select(label, prior_mean, prior_sd, post_median, post_q5, post_q95,
         shift_prior_sds, narrowing_ratio) %>%
  print(n = 10)

#==============================================================================
# 4. BUILD DENSITY PLOT (prior vs posterior overlay per parameter)
#==============================================================================

# Pivot posterior draws to long form
draws_long <- draws_df %>%
  pivot_longer(cols = all_of(params), names_to = "param", values_to = "value") %>%
  left_join(priors, by = "param") %>%
  mutate(param = factor(param, levels = params))

# Generate prior density curves over a grid spanning both prior and posterior
make_prior_curve <- function(prior_mean, prior_sd, x_min, x_max, n = 500) {
  x <- seq(x_min, x_max, length.out = n)
  tibble(x = x, density = dnorm(x, mean = prior_mean, sd = prior_sd))
}

prior_curves <- draws_long %>%
  group_by(param, prior_mean, prior_sd, label) %>%
  summarise(
    x_min = min(min(value), prior_mean - 4 * prior_sd),
    x_max = max(max(value), prior_mean + 4 * prior_sd),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(curve = list(make_prior_curve(prior_mean, prior_sd, x_min, x_max))) %>%
  unnest(curve) %>%
  mutate(param = factor(param, levels = params))

# Panel labels with prior annotation
panel_labels <- posterior_summary %>%
  mutate(
    annotation = sprintf(
      "Prior: N(%.2f, %.2f)\nPosterior: %.3f [%.3f–%.3f]\nShift: %+.1f prior SDs\nNarrowing: %.1f×",
      prior_mean, prior_sd, post_median, post_q5, post_q95,
      shift_prior_sds, narrowing_ratio
    ),
    param = factor(param, levels = params)
  ) %>%
  left_join(
    draws_long %>% group_by(param) %>% summarise(x_pos = quantile(value, 0.02)),
    by = "param"
  )

# Main plot
p <- ggplot() +
  # Posterior density (filled)
  geom_density(
    data = draws_long,
    aes(x = value, fill = "Posterior", color = "Posterior"),
    alpha = 0.4, linewidth = 0.5
  ) +
  # Prior density curve
  geom_line(
    data = prior_curves,
    aes(x = x, y = density, color = "Prior"),
    linetype = "dashed", linewidth = 0.8
  ) +
  # Prior mean reference line
  geom_vline(
    data = priors %>% mutate(param = factor(param, levels = params)),
    aes(xintercept = prior_mean),
    linetype = "dotted", color = "gray40", linewidth = 0.4
  ) +
  # Annotation text
  geom_text(
    data = panel_labels,
    aes(x = x_pos, y = Inf, label = annotation),
    hjust = 0, vjust = 1.3, size = 2.2, color = "gray20",
    lineheight = 1.2
  ) +
  facet_wrap(~ label, scales = "free", ncol = 2) +
  scale_fill_manual(values = c("Posterior" = "#386cb0")) +
  scale_color_manual(values = c("Posterior" = "#386cb0", "Prior" = "#ef3b2c")) +
  labs(x = "Parameter value", y = "Density", fill = NULL, color = NULL) +
  theme_Publication(base_size = 8) +
  theme(
    legend.position  = "bottom",
    strip.text       = element_text(size = 7),
    axis.text.x      = element_text(size = 7)
  )

#==============================================================================
# 5. SAVE
#==============================================================================

ggsave("figures/supplementary/figS12_prior_sensitivity_check.pdf",
       p, width = 18.4, height = 14, units = "cm")
ggsave("figures/supplementary/figS12_prior_sensitivity_check.png",
       p, width = 18.4, height = 14, units = "cm", dpi = 300)

cat("\nSaved:\n")
cat("  figures/supplementary/figS12_prior_sensitivity_check.pdf / .png\n")
