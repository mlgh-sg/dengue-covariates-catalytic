#==============================================================================
# FOI UPPER BOUND CHECK
# Confirm that λ_max = 0.25 constraint is not restrictive
#==============================================================================
#
# Checks:
#   1. Maximum lam_t value observed across all draws (absolute ceiling check)
#   2. Distribution of district-year posterior medians and q95 values
#   3. Proportion of district-year posteriors with q95 approaching 0.25
#
# POST-PROCESSING ONLY — reads from existing fit, writes only to
# figures/supplementary/figS11_foi_upper_bound_check.pdf / .png
#
#==============================================================================

library(tidyverse)
library(posterior)
library(patchwork)

source("script/00-functions.R")

LAM_MAX <- 0.25  # upper bound from the logit transformation in Stan

#==============================================================================
# 1. LOAD FULL MODEL FIT
#==============================================================================

cat("Loading full model fit...\n")
fit <- readRDS("output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds")

#==============================================================================
# 2. CHECK 1: MAXIMUM lam_t VALUE ACROSS ALL DRAWS
#    Uses a sample of draws to keep memory manageable
#==============================================================================

cat("Extracting lam_t draws for maximum check...\n")

lam_draws <- as_draws_matrix(subset_draws(fit$draws, variable = "lam_t"))

max_draw   <- max(lam_draws)
p99_draw   <- quantile(lam_draws, 0.999)
p999_draw  <- quantile(lam_draws, 0.9999)
pct_above_020 <- mean(lam_draws > 0.20) * 100
pct_above_022 <- mean(lam_draws > 0.22) * 100
pct_above_024 <- mean(lam_draws > 0.24) * 100

cat("\n=== Draw-level statistics ===\n")
cat(sprintf("  Maximum draw value:          %.4f  (%.1f%% of λ_max)\n", max_draw, max_draw / LAM_MAX * 100))
cat(sprintf("  99.9th percentile of draws:  %.4f  (%.1f%% of λ_max)\n", p99_draw, p99_draw / LAM_MAX * 100))
cat(sprintf("  99.99th percentile:          %.4f  (%.1f%% of λ_max)\n", p999_draw, p999_draw / LAM_MAX * 100))
cat(sprintf("  %% of draws > 0.20:           %.3f%%\n", pct_above_020))
cat(sprintf("  %% of draws > 0.22:           %.3f%%\n", pct_above_022))
cat(sprintf("  %% of draws > 0.24:           %.3f%%\n", pct_above_024))

#==============================================================================
# 3. CHECK 2: POSTERIOR SUMMARY PER DISTRICT-YEAR
#    Using fit$summary (fast — no draw loading needed)
#==============================================================================

cat("\nExtracting district-year posterior summaries...\n")

foi_summary <- fit$summary %>%
  filter(grepl("^lam_t\\[", variable)) %>%
  mutate(
    indices = str_remove_all(str_extract(variable, "\\[.*\\]"), "[\\[\\]]")
  ) %>%
  separate(indices, into = c("district_id", "year_idx"), sep = ",", convert = TRUE) %>%
  select(district_id, year_idx, median, q5, q95) %>%
  mutate(
    pct_of_max_median = median / LAM_MAX * 100,
    pct_of_max_q95    = q95    / LAM_MAX * 100
  )

# Thresholds for "approaching" the bound
thresholds <- c(0.15, 0.18, 0.20, 0.22, 0.24)
approach_summary <- map_dfr(thresholds, function(thr) {
  tibble(
    threshold      = thr,
    pct_of_max     = thr / LAM_MAX * 100,
    n_above_median = sum(foi_summary$median > thr),
    n_above_q95    = sum(foi_summary$q95    > thr),
    pct_above_median = mean(foi_summary$median > thr) * 100,
    pct_above_q95    = mean(foi_summary$q95    > thr) * 100
  )
})

cat("\n=== District-year posterior summaries ===\n")
cat(sprintf("  Total district-years: %d\n", nrow(foi_summary)))
cat(sprintf("  Max posterior median: %.4f  (%.1f%% of λ_max)\n",
            max(foi_summary$median), max(foi_summary$median) / LAM_MAX * 100))
cat(sprintf("  Max posterior q95:    %.4f  (%.1f%% of λ_max)\n",
            max(foi_summary$q95),    max(foi_summary$q95)    / LAM_MAX * 100))

cat("\n  Proportion of district-year posteriors approaching λ_max = 0.25:\n")
print(approach_summary, n = 10)

#==============================================================================
# 4. PLOT
#==============================================================================

# Panel A: histogram of posterior medians, coloured by how close to 0.25
p_median <- ggplot(foi_summary, aes(x = median)) +
  geom_histogram(aes(fill = median > 0.15), binwidth = 0.002,
                 color = "white", linewidth = 0.2) +
  geom_vline(xintercept = LAM_MAX, linetype = "dashed", color = "#ef3b2c",
             linewidth = 0.7) +
  annotate("text", x = LAM_MAX - 0.001, y = Inf,
           label = "λ_max = 0.25", hjust = 1, vjust = 1.5,
           size = 2.5, color = "#ef3b2c") +
  scale_fill_manual(values = c("FALSE" = "#386cb0", "TRUE" = "#fdb462"),
                    labels = c("FALSE" = "≤ 0.15", "TRUE" = "> 0.15"),
                    name = "Posterior median") +
  scale_x_continuous(limits = c(0, 0.26), breaks = seq(0, 0.25, 0.05)) +
  labs(x = "Posterior median of λ", y = "Number of district-years",
       subtitle = "Posterior medians") +
  theme_Publication(base_size = 8) +
  theme(legend.position = "bottom")

# Panel B: histogram of q95 values (upper end of 90% CrI)
p_q95 <- ggplot(foi_summary, aes(x = q95)) +
  geom_histogram(aes(fill = q95 > 0.20), binwidth = 0.003,
                 color = "white", linewidth = 0.2) +
  geom_vline(xintercept = LAM_MAX, linetype = "dashed", color = "#ef3b2c",
             linewidth = 0.7) +
  annotate("text", x = LAM_MAX - 0.001, y = Inf,
           label = "λ_max = 0.25", hjust = 1, vjust = 1.5,
           size = 2.5, color = "#ef3b2c") +
  scale_fill_manual(values = c("FALSE" = "#386cb0", "TRUE" = "#fdb462"),
                    labels = c("FALSE" = "≤ 0.20", "TRUE" = "> 0.20"),
                    name = "Upper 95th pctile") +
  scale_x_continuous(limits = c(0, 0.26), breaks = seq(0, 0.25, 0.05)) +
  labs(x = "Upper 90% CrI bound (q95) of λ", y = "Number of district-years",
       subtitle = "Upper 90% CrI bounds (q95)") +
  theme_Publication(base_size = 8) +
  theme(legend.position = "bottom")

# Panel C: scatter — median vs q95, with 0.25 reference lines
p_scatter <- ggplot(foi_summary, aes(x = median, y = q95)) +
  geom_point(alpha = 0.5, size = 1, color = "#386cb0") +
  geom_hline(yintercept = LAM_MAX, linetype = "dashed", color = "#ef3b2c",
             linewidth = 0.5) +
  geom_vline(xintercept = LAM_MAX, linetype = "dashed", color = "#ef3b2c",
             linewidth = 0.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted",
              color = "gray50", linewidth = 0.4) +
  scale_x_continuous(limits = c(0, 0.26), breaks = seq(0, 0.25, 0.05)) +
  scale_y_continuous(limits = c(0, 0.26), breaks = seq(0, 0.25, 0.05)) +
  labs(x = "Posterior median of λ", y = "Upper 90% CrI bound (q95) of λ",
       subtitle = "Median vs q95 per district-year") +
  theme_Publication(base_size = 8)

p_combined <- (p_median | p_q95 | p_scatter) +
  plot_annotation(
    caption = sprintf(
      "Max draw: %.4f (%.1f%% of λ_max = 0.25)  |  Max q95: %.4f (%.1f%% of λ_max)",
      max_draw, max_draw / LAM_MAX * 100,
      max(foi_summary$q95), max(foi_summary$q95) / LAM_MAX * 100
    ),
    theme = theme(plot.caption = element_text(size = 7, hjust = 0.5))
  )

#==============================================================================
# 5. SAVE
#==============================================================================

ggsave("figures/supplementary/figS11_foi_upper_bound_check.pdf",
       p_combined, width = 18.4, height = 7, units = "cm")
ggsave("figures/supplementary/figS11_foi_upper_bound_check.png",
       p_combined, width = 18.4, height = 7, units = "cm", dpi = 300)

cat("\nSaved:\n")
cat("  figures/supplementary/figS11_foi_upper_bound_check.pdf / .png\n")
