#==============================================================================
# FIGURE S12: AGE–SEROPREVALENCE CURVES AT THE 22 SITES OF THE 2014 NATIONAL SURVEY
#==============================================================================
#
# Site-by-site view of the serosurvey fit summarised in main Fig 7A: for each of
# the 22 districts in the 2014 national serosurvey (ages 1–18, single-year age
# groups, ~6 children per age per site), the observed seroprevalence by age with
# the full model's predicted age curve. Same layout as Fig 7B (held-out surveys),
# but these surveys are IN-SAMPLE (they enter the likelihood of the full model).
#
#   Points   = observed seroprevalence per single-year age, Wilson 95% CI bars,
#              point size = number tested
#   Line     = posterior median predicted seroprevalence (full model)
#   Ribbon   = 90% CrI of the predicted (true) seroprevalence; it does not include
#              binomial sampling noise, so observed points are expected to fall
#              outside it more often than 10% of the time
#   Panels   = sites, grouped by province west to east, coloured by province
#
# The predictions are read from the real-data cache: the survey age groups are
# single years, so sero_validation already holds the predicted seroprevalence
# at every observed age (start-of-year convention; survey_year 2015 for the
# Oct–Nov 2014 fieldwork; all posterior draws).
#
# HOW TO RUN: open the RStudio project and Source this file (seconds). Run
# main/real-data-posteriors.R first.
#
# INPUTS:  output/cache/real_posteriors.rds (from main/real-data-posteriors.R)
# OUTPUTS: figures/supplementary/figS12_sero_sites_2014.pdf / .png
#
#==============================================================================

#------------------------------------------------------------------------------
# 0. SETTINGS
#------------------------------------------------------------------------------

source("script/04-analysis/helpers/real-data-setup.R")
source("script/04-analysis/figure-numbers.R")

CACHE_FILE  <- "output/cache/real_posteriors.rds"
OUT_DIR     <- NULL   # NULL = figures/supplementary; set a folder for test runs
# Fieldwork calendar year of the national survey: selects its rows via the `year`
# column. Keep 2014. The model dating (survey_year 2015, start of year) is a
# separate column already used for the cached predictions; checked below.
SURVEY_CALENDAR_YEAR <- 2014
FACET_NCOL  <- 5      # panels per row (22 sites -> 5 rows)
FIG_WIDTH   <- 17.8   # cm
FIG_HEIGHT  <- 21     # cm

#------------------------------------------------------------------------------
# 1. LOAD PREDICTIONS FOR THE 2014 SITES
#------------------------------------------------------------------------------

rp <- readRDS(CACHE_FILE)

# The cache must match the fitted Stan data (2014 survey = survey_year 2015)
stopifnot(rp$meta$national_survey_year == 2015)

sites_2014 <- rp$sero_validation %>%
  filter(year == SURVEY_CALENDAR_YEAR) %>%
  mutate(
    province   = factor(PROVINCE_LABELS[admin1], levels = PROVINCE_ORDER),
    site_label = str_to_title(admin2)
  ) %>%
  arrange(province, site_label) %>%
  mutate(site_label = factor(site_label, levels = unique(site_label)))

stopifnot(n_distinct(sites_2014$admin2) == 22,
          all(sites_2014$age_lo == sites_2014$age_up))   # single-year age groups

#------------------------------------------------------------------------------
# 2. FIGURE S12
#------------------------------------------------------------------------------

# Observed single-year seroprevalence (points + Wilson 95% CI) with the full
# model's predicted curve (median + 90% CrI ribbon), one panel per site
figS16 <- ggplot(sites_2014, aes(x = age_lo)) +
  geom_ribbon(aes(ymin = pred_q5, ymax = pred_q95, fill = province), alpha = 0.3) +
  geom_line(aes(y = pred_median, colour = province), linewidth = 0.8) +
  geom_errorbar(aes(ymin = seroprev_lower, ymax = seroprev_upper),
                width = 0.4, alpha = 0.4, linewidth = 0.3) +
  geom_point(aes(y = seroprev, size = tests), alpha = 0.7) +
  facet_wrap(~site_label, ncol = FACET_NCOL) +
  scale_x_continuous(breaks = c(1, 6, 12, 18)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  scale_colour_manual(values = PROVINCE_COLORS, drop = TRUE) +
  scale_fill_manual(values = PROVINCE_COLORS, drop = TRUE) +
  scale_size_area(max_size = 2, breaks = c(2, 5, 10)) +
  theme_Publication(base_size = 11) +
  labs(x = "Age (years)", y = "Seroprevalence", colour = "Province", fill = "Province",
       size = "Number tested") +
  theme(strip.text  = element_text(size = 7.5),
        axis.text   = element_text(size = 8),
        legend.position = "bottom", legend.box = "vertical",
        legend.spacing.y = unit(0, "cm")) +
  guides(colour = guide_legend(nrow = 1, order = 1),
         fill   = guide_legend(nrow = 1, order = 1),
         size   = guide_legend(order = 2))

print(figS16)
save_fig(figS16, "sero_sites_2014", width = FIG_WIDTH, height = FIG_HEIGHT, out_dir = OUT_DIR)
