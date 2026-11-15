#==============================================================================
# FIGURE S15: FOI UPPER BOUND CHECK (real data, full model)
#==============================================================================
#
# The model links FOI through a bounded logit: lam_t = 0.25 * inv_logit(...),
# i.e. at most 0.25 per serotype (total FOI 1, about a 63% annual infection
# risk for a fully susceptible person). The exact per-year immunity step does
# not need the bound for numerical reasons; it serves as a plausible ceiling. This check shows that it does not constrain the estimates:
#   (A) posterior medians of district-year FOI
#   (B) upper 90% CrI bounds (q95)
#   (C) median vs q95 per district-year, with the bound marked
# plus draw-level statistics (maximum draw, share of draws above 0.20/0.22/0.24).
#
# FOI here is per serotype (lam_t), the scale on which the bound applies.
#
# HOW TO RUN: open the RStudio project and Source this file (about 20 seconds,
# mostly loading the fit).
#
# INPUT:   output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds
# OUTPUTS: figures/supplementary/figS15_foi_upper_bound_check.pdf / .png
#          output/tables/foi_upper_bound_summary.csv
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETTINGS
#------------------------------------------------------------------------------

library(tidyverse)
library(posterior)
library(patchwork)

source("script/00-functions.R")
source("script/04-analysis/figure-numbers.R")

FIT_FILE   <- "output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds"
OUT_DIR    <- NULL    # NULL = figures/supplementary; set a folder for test runs
TABLE_DIR  <- "output/tables"
LAM_MAX    <- 0.25    # upper bound of lam_t in the Stan model
THRESHOLDS <- c(0.15, 0.20, 0.22, 0.24)

#------------------------------------------------------------------------------
# 1. LOAD FIT
#------------------------------------------------------------------------------

fit       <- readRDS(FIT_FILE)
lam_draws <- as_draws_matrix(subset_draws(fit$draws, variable = "lam_t"))

foi_summary <- fit$summary %>%
  filter(grepl("^lam_t\\[", variable)) %>%
  mutate(idx = str_remove_all(str_extract(variable, "\\[.*\\]"), "[\\[\\]]")) %>%
  separate(idx, into = c("district_idx", "year_idx"), sep = ",", convert = TRUE) %>%
  select(district_idx, year_idx, median, q5, q95)
rm(fit)

#------------------------------------------------------------------------------
# 2. SUMMARY STATISTICS
#------------------------------------------------------------------------------

# Draw level and district-year level, in one table
bound_summary <- bind_rows(
  tibble(statistic = c("max_draw", "q99.9_draws", "max_posterior_median", "max_posterior_q95"),
         value     = c(max(lam_draws), quantile(lam_draws, 0.999, names = FALSE),
                       max(foi_summary$median), max(foi_summary$q95))) %>%
    mutate(pct_of_bound = 100 * value / LAM_MAX),
  map_dfr(THRESHOLDS, function(thr) tibble(
    statistic = c(sprintf("pct_draws_above_%.2f", thr),
                  sprintf("pct_district_years_q95_above_%.2f", thr)),
    value     = c(100 * mean(lam_draws > thr), 100 * mean(foi_summary$q95 > thr))
  ))
)
print(bound_summary, n = Inf)

#------------------------------------------------------------------------------
# 3. FIGURE S15
#------------------------------------------------------------------------------

bound_line <- list(
  geom_vline(xintercept = LAM_MAX, linetype = "dashed", color = "#ef3b2c", linewidth = 0.7),
  annotate("text", x = LAM_MAX - 0.002, y = Inf, label = "Upper bound 0.25",
           hjust = 1, vjust = 1.5, size = 2.8, color = "#ef3b2c")
)
x_scale <- scale_x_continuous(limits = c(0, 0.26), breaks = seq(0, 0.25, 0.05))

# Panel A: posterior medians
figS12a <- ggplot(foi_summary, aes(x = median)) +
  geom_histogram(binwidth = 0.002, fill = "#386cb0", color = "white", linewidth = 0.2) +
  bound_line + x_scale +
  theme_Publication(base_size = 11) +
  labs(x = "Posterior median of FOI (per serotype)", y = "District-years", tag = "A")

# Panel B: upper 90% CrI bounds
figS12b <- ggplot(foi_summary, aes(x = q95)) +
  geom_histogram(binwidth = 0.003, fill = "#fdb462", color = "white", linewidth = 0.2) +
  bound_line + x_scale +
  theme_Publication(base_size = 11) +
  labs(x = "Upper 90% CrI bound of FOI (per serotype)", y = "District-years", tag = "B")

# Panel C: median vs upper bound per district-year
figS12c <- ggplot(foi_summary, aes(x = median, y = q95)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "gray50", linewidth = 0.4) +
  geom_hline(yintercept = LAM_MAX, linetype = "dashed", color = "#ef3b2c", linewidth = 0.5) +
  geom_vline(xintercept = LAM_MAX, linetype = "dashed", color = "#ef3b2c", linewidth = 0.5) +
  geom_point(alpha = 0.5, size = 1, color = "#386cb0") +
  x_scale +
  scale_y_continuous(limits = c(0, 0.26), breaks = seq(0, 0.25, 0.05)) +
  coord_fixed() +
  theme_Publication(base_size = 11) +
  labs(x = "Posterior median of FOI", y = "Upper 90% CrI bound of FOI", tag = "C")

figS12 <- (figS12a / figS12b) | figS12c
save_fig(figS12, "foi_upper_bound_check", width = 17.8, height = 10, out_dir = OUT_DIR)

#------------------------------------------------------------------------------
# 4. TABLE
#------------------------------------------------------------------------------

dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)
write_csv(bound_summary, file.path(TABLE_DIR, "foi_upper_bound_summary.csv"))
