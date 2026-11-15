#==============================================================================
# FIGURE S13: INCIDENCE-BASED VS MODEL-BASED PRIORITISATION — LENIENT CRITERION
#==============================================================================
#
# Supplementary counterpart of Figure 8 with a broader model criterion:
#   MODEL:     median sero9 > 60% (no probability requirement)
#   INCIDENCE: the K highest-incidence districts, K = number of model-priority
#              districts (matched K, as in Fig 8)
#
# Sero9 = seroprevalence at age 9 at the end of 2024 (exposure 2016–2024).
#
# Because the lenient rule can be applied to each posterior draw, the overlap
# is also computed per draw (K and the matched incidence list change with each
# draw), giving a 90% CrI for the agreement.
#
# Panels: (A) incidence vs median sero9, (B) map of agreement,
#         (C) agreement by province, (D) reporting rate by agreement category
#
# HOW TO RUN: Source main/real-data-posteriors.R first (writes the cache),
# then Source this file (about 10 seconds).
#
# INPUTS:  output/cache/real_posteriors.rds, data/raw/*, data/shapefiles/*
# OUTPUTS: figures/supplementary/figS13_prioritisation_misalignment_lenient.pdf / .png
#          output/tables/prioritisation_agreement_lenient.csv
#          output/tables/prioritisation_agreement_summary_lenient.csv
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETTINGS
#------------------------------------------------------------------------------

library(sf)
library(patchwork)
library(cowplot)

source("script/04-analysis/helpers/real-data-setup.R")
source("script/04-analysis/figure-numbers.R")

CACHE_FILE     <- "output/cache/real_posteriors.rds"
OUT_DIR        <- NULL    # NULL = figures/supplementary; set a folder for test runs
TABLE_DIR      <- "output/tables"
SERO_THRESHOLD <- 0.60    # WHO threshold

#------------------------------------------------------------------------------
# 1. LOAD CACHE AND DATA
#------------------------------------------------------------------------------

rp <- readRDS(CACHE_FILE)

district_lookup <- load_district_lookup()
pop             <- load_population(district_lookup)
incidence       <- load_incidence_district(load_cases(district_lookup), pop)
shp             <- load_shapefiles(district_lookup)
n_districts     <- nrow(district_lookup)

#------------------------------------------------------------------------------
# 2. CLASSIFICATION (matched K)
#------------------------------------------------------------------------------

K_lenient <- sum(rp$sero9$sero9_median > SERO_THRESHOLD)

prioritisation_lenient <- rp$sero9 %>%
  left_join(incidence, by = "district_idx") %>%
  left_join(rp$rho_district %>% select(district_idx, rho_median), by = "district_idx") %>%
  mutate(
    model_priority     = sero9_median > SERO_THRESHOLD,
    incidence_priority = incidence_rank <= K_lenient,
    agreement = factor(case_when(
      model_priority  & incidence_priority  ~ "Both high priority",
      !model_priority & !incidence_priority ~ "Both low priority",
      model_priority  & !incidence_priority ~ "Missed by incidence",
      !model_priority & incidence_priority  ~ "False positive (incidence)"),
      levels = c("Both high priority", "Both low priority",
                 "Missed by incidence", "False positive (incidence)"))
  )

#------------------------------------------------------------------------------
# 3. AGREEMENT STATISTICS (point estimate and per-draw uncertainty)
#------------------------------------------------------------------------------

# Per draw: K_draw districts above 60%, matched against the top K_draw by incidence
inc_rank <- incidence$incidence_rank[order(incidence$district_idx)]
overlap_draws <- apply(rp$sero9_draws, 1, function(s) {
  above <- s > SERO_THRESHOLD
  k <- sum(above)
  if (k == 0) return(NA_real_)
  sum(above & inc_rank <= k) / k
})
k_draws <- rowSums(rp$sero9_draws > SERO_THRESHOLD)

overlap_lenient <- sum(prioritisation_lenient$model_priority & prioritisation_lenient$incidence_priority)

agreement_summary_lenient <- tibble(
  K                  = K_lenient,
  K_q5               = quantile(k_draws, 0.05, names = FALSE),
  K_q95              = quantile(k_draws, 0.95, names = FALSE),
  overlap            = overlap_lenient,
  overlap_pct        = 100 * overlap_lenient / K_lenient,
  overlap_pct_q5     = 100 * quantile(overlap_draws, 0.05, na.rm = TRUE, names = FALSE),
  overlap_pct_q95    = 100 * quantile(overlap_draws, 0.95, na.rm = TRUE, names = FALSE),
  chance_pct         = 100 * K_lenient / n_districts,
  spearman_rho       = cor(prioritisation_lenient$sero9_median,
                           prioritisation_lenient$mean_incidence, method = "spearman")
)
print(agreement_summary_lenient)

#------------------------------------------------------------------------------
# 4. FIGURE S13
#------------------------------------------------------------------------------

agreement_colors <- c("Both high priority" = "#1a9850", "Both low priority" = "#d9d9d9",
                      "Missed by incidence" = "#386cb0", "False positive (incidence)" = "#ef3b2c")

# Incidence cut-off between the K-th and (K+1)-th district (geometric midpoint, log axis)
inc_sorted <- sort(prioritisation_lenient$mean_incidence, decreasing = TRUE)
inc_cut    <- sqrt(inc_sorted[K_lenient] * inc_sorted[K_lenient + 1])

# Panel A: incidence vs median sero9
figS8a <- prioritisation_lenient %>%
  ggplot(aes(x = mean_incidence, y = sero9_median, color = agreement)) +
  geom_vline(xintercept = inc_cut, linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_hline(yintercept = SERO_THRESHOLD, linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_errorbar(aes(ymin = sero9_q5, ymax = sero9_q95), width = 0, alpha = 0.3, linewidth = 0.4) +
  geom_point(size = 2, alpha = 0.75) +
  scale_color_manual(values = agreement_colors, name = "Classification") +
  scale_x_continuous(labels = scales::comma, transform = "log10",
                     name = "Mean reported incidence rate (per 100,000)") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), name = "Median sero9") +
  theme_Publication(base_size = 11) +
  labs(tag = "A") +
  theme(legend.position = "none")

# Panel B: map of agreement
figS8b <- shp$district_sf %>%
  left_join(prioritisation_lenient %>% select(idadmin2, agreement), by = "idadmin2") %>%
  ggplot() +
  geom_sf(aes(fill = agreement), color = "white", size = 0.1) +
  geom_sf(data = shp$province_sf, fill = NA, color = "gray40", size = 0.5) +
  scale_fill_manual(values = agreement_colors, name = "Classification", drop = FALSE) +
  scale_y_continuous(breaks = -9:-5) +   # latitude every 1 degree (small map), as Fig 8B
  theme_Publication(base_size = 11) +
  labs(tag = "B") +
  theme(legend.position = "none")

# Panel C: agreement by province
figS8c <- prioritisation_lenient %>%
  count(admin1_label, agreement) %>%
  ggplot(aes(x = admin1_label, y = n, fill = agreement)) +
  geom_col(position = "stack", width = 0.7) +
  scale_fill_manual(values = agreement_colors, name = "Classification") +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 8)) +
  theme_Publication(base_size = 11) +
  labs(x = NULL, y = "Number of districts", tag = "C") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

# Panel D: reporting rate by agreement category
figS8d <- prioritisation_lenient %>%
  ggplot(aes(x = agreement, y = rho_median, fill = agreement)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, linewidth = 0.4) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.4, color = "gray30") +
  scale_fill_manual(values = agreement_colors, name = "Classification") +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 12)) +
  scale_y_continuous(labels = scales::percent, name = "Estimated reporting rate") +
  theme_Publication(base_size = 11) +
  labs(x = NULL, tag = "D") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))

figS8_legend <- get_legend(figS8a + theme(legend.position = "bottom") +
                             guides(color = guide_legend(nrow = 1, override.aes = list(size = 3))))

figS8 <- ((figS8a | figS8b) / (figS8c | figS8d) / figS8_legend) +
  plot_layout(heights = c(0.8, 1, 0.12))
save_fig(figS8, "prioritisation_misalignment_lenient", width = 17.8, height = 14, out_dir = OUT_DIR)

#------------------------------------------------------------------------------
# 5. TABLES
#------------------------------------------------------------------------------

dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)
write_csv(prioritisation_lenient %>%
            select(district_idx, idadmin2, admin1, admin2, admin1_label, sero9_median, sero9_q5,
                   sero9_q95, prob_above_threshold, mean_incidence, incidence_rank, rho_median,
                   model_priority, incidence_priority, agreement) %>%
            arrange(admin1_label, desc(sero9_median)),
          file.path(TABLE_DIR, "prioritisation_agreement_lenient.csv"))
write_csv(agreement_summary_lenient,
          file.path(TABLE_DIR, "prioritisation_agreement_summary_lenient.csv"))
