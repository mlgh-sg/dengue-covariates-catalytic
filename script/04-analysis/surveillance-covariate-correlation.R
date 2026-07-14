#==============================================================================
# SURVEILLANCE CAPACITY vs FOI COVARIATES — CROSS-DISTRICT CORRELATION
#==============================================================================
#
# Verifies whether the surveillance capacity covariate (which drives rho) is
# correlated with the FOI covariates (urbanisation, elevation, rainfall) across
# districts. A negative correlation would mean the covariate structure itself
# encodes a negative FOI-rho relationship, partly explaining the negative
# posterior FOI-rho correlation observed in the somecovariates analysis.
#
# Run for BOTH real data (Java-Bali) and synthetic data, so we can
# disentangle how much of the negative FOI-rho correlation is driven by
# the covariate structure vs emergent from fitting.
#
# OUTPUTS:
# --------
# figures/exploratory/figE_surv_cov_correlation_real.pdf/png
# figures/exploratory/figE_surv_cov_correlation_synthetic.pdf/png
# output/tables/surv_cov_correlation_real.csv
# output/tables/surv_cov_correlation_synthetic.csv
#
#==============================================================================

library(tidyverse)
library(patchwork)
library(ggrepel)

source("script/00-functions.R")

province_order <- c(
  "BANTEN", "DKI JAKARTA", "JAWA BARAT",
  "JAWA TENGAH", "DAERAH ISTIMEWA YOGYAKARTA", "JAWA TIMUR", "BALI"
)
province_short <- c(
  "BANTEN"                     = "Banten",
  "DKI JAKARTA"                = "Jakarta",
  "JAWA BARAT"                 = "West Java",
  "JAWA TENGAH"                = "Central Java",
  "DAERAH ISTIMEWA YOGYAKARTA" = "Yogyakarta",
  "JAWA TIMUR"                 = "East Java",
  "BALI"                       = "Bali"
)

#==============================================================================
# 1. REAL DATA — JAVA-BALI
#==============================================================================

cat("Loading real data stan object...\n")
stan_real <- readRDS(
  "data/stan/real/stan_data_hierarchical_covariates_all_java_bali_seroprevalence.rds"
)

nD   <- stan_real$nD_total
nT   <- stan_real$nT_total
nP   <- stan_real$nP
pidx <- stan_real$province_idx

provinces_name <- c(
  "DKI JAKARTA", "JAWA BARAT", "JAWA TENGAH",
  "DAERAH ISTIMEWA YOGYAKARTA", "JAWA TIMUR", "BANTEN", "BALI"
)

# X_dist: [n_cov × nT × nD] — average over time for each district
# Covariate order: 1=urbanisation, 2=elevation, 3=rainfall
# X_dist is [n_cov × nT × nD]: X_dist[k,,] gives [nT × nD], colMeans → length nD
urb_mean  <- colMeans(stan_real$X_dist[1, , ])   # mean over years per district
elev_mean <- colMeans(stan_real$X_dist[2, , ])
rain_mean <- colMeans(stan_real$X_dist[3, , ])
surv_dist <- stan_real$surv_cap_dist

# Province-level: ONI (single province covariate)
oni_mean   <- colMeans(stan_real$X_prov[1, , ])      # [nT × nP] → colMeans → length nP
surv_prov  <- stan_real$surv_cap_prov

# Build district-level tibble
dist_real <- tibble(
  district_id   = seq_len(nD),
  province_int  = pidx,
  province      = provinces_name[pidx],
  province_label = province_short[provinces_name[pidx]],
  urbanisation  = urb_mean,
  elevation     = elev_mean,
  rainfall      = rain_mean,
  surv_cap      = surv_dist
) %>%
  mutate(
    province_label = factor(province_label, levels = province_short[province_order])
  )

# Build province-level tibble
prov_real <- tibble(
  province_int  = seq_len(nP),
  province      = provinces_name,
  province_label = province_short[provinces_name],
  oni           = oni_mean,
  surv_cap_prov = surv_prov
) %>%
  mutate(
    province_label = factor(province_label, levels = province_short[province_order])
  )

# Pearson correlations
corr_real <- tibble(
  covariate   = c("Urbanisation", "Elevation", "Rainfall"),
  covariate_x = c("urbanisation", "elevation", "rainfall"),
  r           = c(
    cor(dist_real$urbanisation, dist_real$surv_cap),
    cor(dist_real$elevation,    dist_real$surv_cap),
    cor(dist_real$rainfall,     dist_real$surv_cap)
  )
) %>%
  mutate(r = round(r, 3))

cat("\nCross-district correlations with surveillance capacity (real data):\n")
print(corr_real)

write_csv(corr_real, "output/tables/surv_cov_correlation_real.csv")
cat("Saved: output/tables/surv_cov_correlation_real.csv\n")

# Figures: scatter plots — surv_cap_dist vs each FOI covariate
make_scatter <- function(data, x_var, x_label, r_val) {
  ggplot(data, aes_string(x = x_var, y = "surv_cap",
                          colour = "province_label")) +
    geom_point(size = 1.5, alpha = 0.8) +
    geom_smooth(method = "lm", se = TRUE, colour = "gray30",
                linewidth = 0.6, linetype = "dashed") +
    annotate(
      "text", x = -Inf, y = Inf,
      label  = paste0("r = ", r_val),
      hjust  = -0.2, vjust = 1.5,
      size   = 2.5, colour = "gray20"
    ) +
    scale_colour_Publication(name = NULL) +
    theme_Publication(base_size = 8) +
    theme(legend.position = "none") +
    labs(x = x_label, y = "Surveillance capacity")
}

p1 <- make_scatter(dist_real, "urbanisation", "Urbanisation (std.)",
                   corr_real$r[1])
p2 <- make_scatter(dist_real, "elevation",    "Elevation (std.)",
                   corr_real$r[2])
p3 <- make_scatter(dist_real, "rainfall",     "Rainfall (std.)",
                   corr_real$r[3])

# Shared legend from a dummy plot
dummy <- ggplot(dist_real,
                aes(x = urbanisation, y = surv_cap, colour = province_label)) +
  geom_point() +
  scale_colour_Publication(name = NULL) +
  theme_Publication(base_size = 8) +
  theme(legend.position = "bottom",
        legend.key.size = unit(0.3, "cm"))

legend_grob <- cowplot::get_legend(dummy)

fig_real <- (p1 | p2 | p3) /
  cowplot::plot_grid(legend_grob) +
  plot_layout(heights = c(1, 0.12))

ggsave("figures/exploratory/figE_surv_cov_correlation_real.pdf",
       fig_real, width = 18.4, height = 9, units = "cm")
ggsave("figures/exploratory/figE_surv_cov_correlation_real.png",
       fig_real, width = 18.4, height = 9, units = "cm", dpi = 300)
cat("Saved: figE_surv_cov_correlation_real\n")

#==============================================================================
# 2. SYNTHETIC DATA
#==============================================================================

cat("\nLoading synthetic data stan object (scenario 1 as representative)...\n")

# Use S1 (full covariates) as representative — all scenarios share same
# covariate structure
stan_synth <- readRDS("data/stan/synthetic/stan_data_scenario_1.rds")

nD_s <- stan_synth$nD_total
nT_s <- stan_synth$nT_total
nP_s <- stan_synth$nP
pidx_s <- stan_synth$province_idx

# Synthetic covariate order:
#   X_dist: 1=urbanisation, 2=pop_density, 3=humidity
#   X_prov: 1=rainfall, 2=temperature_anomaly
urb_s   <- colMeans(stan_synth$X_dist[1, , ])
popd_s  <- colMeans(stan_synth$X_dist[2, , ])
hum_s   <- colMeans(stan_synth$X_dist[3, , ])
surv_s  <- stan_synth$surv_cap_dist

dist_synth <- tibble(
  district_id  = seq_len(nD_s),
  province_id  = pidx_s,
  province_label = paste0("Province ", pidx_s),
  urbanisation = urb_s,
  pop_density  = popd_s,
  humidity     = hum_s,
  surv_cap     = surv_s
) %>%
  mutate(province_label = factor(province_label,
                                 levels = paste0("Province ", 1:nP_s)))

# Pearson correlations
corr_synth <- tibble(
  covariate   = c("Urbanisation", "Pop. density", "Humidity"),
  covariate_x = c("urbanisation", "pop_density", "humidity"),
  r           = c(
    cor(dist_synth$urbanisation, dist_synth$surv_cap),
    cor(dist_synth$pop_density,  dist_synth$surv_cap),
    cor(dist_synth$humidity,     dist_synth$surv_cap)
  )
) %>%
  mutate(r = round(r, 3))

cat("\nCross-district correlations with surveillance capacity (synthetic data):\n")
print(corr_synth)

write_csv(corr_synth, "output/tables/surv_cov_correlation_synthetic.csv")
cat("Saved: output/tables/surv_cov_correlation_synthetic.csv\n")

# Figures
make_scatter_synth <- function(data, x_var, x_label, r_val) {
  ggplot(data, aes_string(x = x_var, y = "surv_cap",
                          colour = "province_label")) +
    geom_point(size = 1.5, alpha = 0.8) +
    geom_smooth(method = "lm", se = TRUE, colour = "gray30",
                linewidth = 0.6, linetype = "dashed") +
    annotate(
      "text", x = -Inf, y = Inf,
      label  = paste0("r = ", r_val),
      hjust  = -0.2, vjust = 1.5,
      size   = 2.5, colour = "gray20"
    ) +
    scale_colour_Publication(name = NULL) +
    theme_Publication(base_size = 8) +
    theme(legend.position = "none") +
    labs(x = x_label, y = "Surveillance capacity")
}

s1 <- make_scatter_synth(dist_synth, "urbanisation", "Urbanisation (std.)",
                         corr_synth$r[1])
s2 <- make_scatter_synth(dist_synth, "pop_density",  "Pop. density (std.)",
                         corr_synth$r[2])
s3 <- make_scatter_synth(dist_synth, "humidity",     "Humidity (std.)",
                         corr_synth$r[3])

dummy_s <- ggplot(dist_synth,
                  aes(x = urbanisation, y = surv_cap, colour = province_label)) +
  geom_point() +
  scale_colour_Publication(name = NULL) +
  theme_Publication(base_size = 8) +
  theme(legend.position = "bottom",
        legend.key.size = unit(0.3, "cm"))

legend_grob_s <- cowplot::get_legend(dummy_s)

fig_synth <- (s1 | s2 | s3) /
  cowplot::plot_grid(legend_grob_s) +
  plot_layout(heights = c(1, 0.12))

ggsave("figures/exploratory/figE_surv_cov_correlation_synthetic.pdf",
       fig_synth, width = 18.4, height = 9, units = "cm")
ggsave("figures/exploratory/figE_surv_cov_correlation_synthetic.png",
       fig_synth, width = 18.4, height = 9, units = "cm", dpi = 300)
cat("Saved: figE_surv_cov_correlation_synthetic\n")

#==============================================================================
# 3. YEAR-BY-YEAR POSTERIOR FOI–RHO CORRELATION (REAL DATA)
#
# Since rho[d] is time-invariant, we test whether the cross-district
# correlation between lam_t[d, t] and rho[d] differs by year. The hypothesis
# is that it is more negative in big-outbreak years (2016, 2024), when
# surveillance systems are more likely to be saturated, than in quieter years.
#
# Approach: draw-level computation (as in somecovariates B4) to get a
# posterior distribution of the correlation for each year t.
#==============================================================================

cat("\nComputing year-by-year FOI-rho correlation (real data)...\n")

library(posterior)

# Load full model fit (with seroprevalence — primary inference model)
fit_full <- readRDS(
  "output/fits/real/fit_proper_model_covariates_java_bali_seroprevalence.rds"
)

nD_r <- stan_real$nD_total
nT_r <- stan_real$nT_total
years_r <- 2016:2024

# Total observed cases per year — used to classify outbreak vs quiet years
total_cases_year <- sapply(seq_len(nT_r), function(t) {
  agestrat_t <- stan_real$age_stratified[, t]
  cases_agestrat <- sum(sapply(which(agestrat_t == 1), function(d) {
    sum(stan_real$cases_by_age[d, t, 1:stan_real$nA[d]])
  }))
  cases_agg <- sum(stan_real$cases_total[which(agestrat_t == 0), t])
  cases_agestrat + cases_agg
})

cases_by_year <- tibble(
  year        = years_r,
  total_cases = total_cases_year,
  year_type   = if_else(year %in% c(2016, 2024), "Outbreak year", "Quieter year")
)

cat("Total observed cases by year:\n")
print(cases_by_year)

# Extract draws as plain data frames (300 samples for speed)
n_sample_r  <- 300
draws_r     <- fit_full$draws
total_dr    <- ndraws(draws_r)
draw_idx_r  <- sample(seq_len(total_dr), min(n_sample_r, total_dr))

lam_df_r <- as.data.frame(
  as_draws_matrix(subset_draws(draws_r, variable = "lam_t"))
)[draw_idx_r, , drop = FALSE]

rho_df_r <- as.data.frame(
  as_draws_matrix(subset_draws(draws_r, variable = "rho"))
)[draw_idx_r, , drop = FALSE]

n_dr_used <- nrow(lam_df_r)

rho_cols_r  <- intersect(paste0("rho[", seq_len(nD_r), "]"), colnames(rho_df_r))
rho_mat_r   <- as.matrix(rho_df_r[, rho_cols_r, drop = FALSE])

safe_cor <- function(x, y) {
  x <- as.numeric(x); y <- as.numeric(y)
  if (length(x) < 3 || sd(x, na.rm = TRUE) == 0 ||
      sd(y, na.rm = TRUE) == 0) return(NA_real_)
  cor(x, y, use = "complete.obs")
}

# For each year, compute posterior distribution of cross-district correlation
cat("  Running per-year correlation across", n_dr_used, "draws...\n")

corr_by_year <- map_dfr(seq_len(nT_r), function(t) {

  lam_cols_t <- intersect(
    paste0("lam_t[", seq_len(nD_r), ",", t, "]"),
    colnames(lam_df_r)
  )
  lam_mat_t <- as.matrix(lam_df_r[, lam_cols_t, drop = FALSE])

  corr_draws <- vapply(seq_len(n_dr_used), function(i) {
    safe_cor(as.numeric(lam_mat_t[i, ]), as.numeric(rho_mat_r[i, ]))
  }, numeric(1))

  tibble(
    year      = years_r[t],
    year_idx  = t,
    corr_med  = median(corr_draws, na.rm = TRUE),
    corr_q10  = quantile(corr_draws, 0.10, na.rm = TRUE),
    corr_q90  = quantile(corr_draws, 0.90, na.rm = TRUE),
    corr_q25  = quantile(corr_draws, 0.25, na.rm = TRUE),
    corr_q75  = quantile(corr_draws, 0.75, na.rm = TRUE)
  )
}) %>%
  left_join(cases_by_year %>% select(year, total_cases, year_type),
            by = "year") %>%
  mutate(
    year_type = factor(year_type, levels = c("Outbreak year", "Quieter year"))
  )

cat("Year-by-year FOI-rho correlation (posterior median):\n")
print(corr_by_year %>%
  select(year, year_type, total_cases, corr_med, corr_q10, corr_q90) %>%
  mutate(across(starts_with("corr"), ~ round(.x, 3))))

write_csv(corr_by_year, "output/tables/foi_rho_corr_by_year.csv")
cat("Saved: output/tables/foi_rho_corr_by_year.csv\n")

# ---- Figure: two-panel -------------------------------------------------------
# Top: total observed cases (context for year classification)
# Bottom: posterior FOI-rho correlation by year

fig_cases <- cases_by_year %>%
  ggplot(aes(x = year, y = total_cases / 1000, fill = year_type)) +
  geom_col(width = 0.7) +
  scale_fill_manual(
    values = c("Outbreak year" = "#ef3b2c", "Quieter year" = "#a6cee3"),
    name   = NULL
  ) +
  scale_x_continuous(breaks = years_r) +
  theme_Publication(base_size = 8) +
  theme(
    axis.text.x    = element_blank(),
    axis.ticks.x   = element_blank(),
    axis.title.x   = element_blank(),
    legend.position = "none"
  ) +
  labs(y = "Total cases (thousands)")

fig_corr_year <- corr_by_year %>%
  ggplot(aes(x = year, colour = year_type, fill = year_type)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "gray40",
             linewidth = 0.4) +
  geom_ribbon(aes(ymin = corr_q10, ymax = corr_q90), alpha = 0.2,
              colour = NA) +
  geom_ribbon(aes(ymin = corr_q25, ymax = corr_q75), alpha = 0.3,
              colour = NA) +
  geom_line(aes(y = corr_med), linewidth = 0.8) +
  geom_point(aes(y = corr_med, shape = year_type), size = 2.5) +
  scale_colour_manual(
    values = c("Outbreak year" = "#ef3b2c", "Quieter year" = "#a6cee3"),
    name   = NULL
  ) +
  scale_fill_manual(
    values = c("Outbreak year" = "#ef3b2c", "Quieter year" = "#a6cee3"),
    name   = NULL
  ) +
  scale_shape_manual(
    values = c("Outbreak year" = 17, "Quieter year" = 16),
    name   = NULL
  ) +
  scale_x_continuous(breaks = years_r) +
  scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5)) +
  theme_Publication(base_size = 8) +
  theme(legend.position = "bottom") +
  labs(
    x = "Year",
    y = "Cross-district correlation\nFOI vs reporting rate"
  )

fig_yearwise <- fig_cases / fig_corr_year +
  plot_layout(heights = c(0.4, 1), guides = "collect") &
  theme(legend.position = "bottom")

ggsave("figures/exploratory/figE_foi_rho_corr_by_year.pdf",
       fig_yearwise, width = 14, height = 12, units = "cm")
ggsave("figures/exploratory/figE_foi_rho_corr_by_year.png",
       fig_yearwise, width = 14, height = 12, units = "cm", dpi = 300)
cat("Saved: figE_foi_rho_corr_by_year\n")

#==============================================================================
# 4. SUMMARY
#==============================================================================

cat("\n============================================================\n")
cat("SURVEILLANCE CAPACITY vs FOI COVARIATES — SUMMARY\n")
cat("============================================================\n")

cat("\nReal data (Java-Bali, n = 128 districts):\n")
print(corr_real %>% select(covariate, r))

cat("\nSynthetic data (n =", nD_s, "districts):\n")
print(corr_synth %>% select(covariate, r))

cat("\nYear-by-year FOI-rho correlation:\n")
print(corr_by_year %>%
  select(year, year_type, corr_med) %>%
  mutate(corr_med = round(corr_med, 3)))

cat("\nInterpretation:\n")
cat("  Urbanisation vs surv_cap r = +0.70 → covariate structure does NOT\n")
cat("  encode negative FOI-rho; negative posterior correlation is emergent.\n")
cat("  Year-by-year test: if more negative in 2016/2024, supports\n")
cat("  surveillance saturation hypothesis in high-outbreak years.\n")
cat("\nDone.\n")
