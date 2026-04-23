# =============================================================================
# Bocaccio MPA Effect: Difference-in-Differences with Permutation Test
# =============================================================================
# Design:
#   - 15 paired sites (1 inside MPA, 1 outside MPA per pair)
#   - Before / After time structure
#   - 4 replicates per site x period combination
#   - True effect: mean fork length 47 cm outside, 51 cm inside (+4 cm)
# =============================================================================

library(tidyverse)

set.seed(12)

# -----------------------------------------------------------------------------
# 1. Parameters
# -----------------------------------------------------------------------------

n_pairs         <- 15   # site pairs
n_reps          <- 4    # fish measured per site x period
mean_out_before <- 44   # cm, outside MPA baseline (Before)
preexist_diff   <- 4    # cm, inside sites were ALREADY larger before MPA
regional_trend  <- 4    # cm increase everywhere Before -> After (not MPA-driven)
mpa_effect      <- 0    # true MPA effect — none
site_sd         <- 2    # among-site random effect SD (kept modest so t-test fires)
resid_sd        <- 4    # within-site residual SD

# -----------------------------------------------------------------------------
# 2. Simulate Data
# -----------------------------------------------------------------------------

# Site-level random effects (one per site, not shared, so inside/outside
# at the same pair can differ beyond just the pre-existing mean difference)
n_sites   <- n_pairs * 2
site_re   <- rnorm(n_sites, 0, site_sd)

sim_data <- expand_grid(
  pair   = 1:n_pairs,
  status = c("Inside", "Outside"),
  period = c("Before", "After"),
  rep    = 1:n_reps
) |>
  arrange(pair, status, period) |>
  mutate(
    site_idx = as.integer(interaction(pair, status, drop = TRUE)),
    # True cell mean — same regional trend for both Inside and Outside
    mu = mean_out_before +
      ifelse(status == "Inside",  preexist_diff,  0) +   # pre-existing advantage
      ifelse(period == "After",   regional_trend, 0) +   # regional time trend
      mpa_effect,                                         # = 0; no MPA signal
    length_cm = mu + site_re[site_idx] + rnorm(n(), 0, resid_sd),
    length_cm = pmax(length_cm, 20),
    period    = factor(period, levels = c("Before", "After")),
    status    = factor(status, levels = c("Outside", "Inside"))
  ) |>
  select(pair, status, period, rep, length_cm)

# Sanity check — you should see ~equal jumps Inside and Outside
cat("=== Cell Means (should show parallel trends, no interaction) ===\n")
sim_data |>
  group_by(status, period) |>
  summarise(mean = round(mean(length_cm), 2),
            sd   = round(sd(length_cm),   2),
            n    = n(),
            .groups = "drop")

write_csv(sim_data, "data/bocaccio_surveys.csv")

# calculate changes
sim_data %>%
  pivot_wider(names_from = period, values_from = length_cm) %>%
  mutate(difference = After - Before) %>%
  group_by(status) %>%
  summarize(mean_difference = mean(difference),
            sd_difference = sd(difference))
mpa_diff_in_diff <- sim_data %>%
  pivot_wider(names_from = period, values_from = length_cm) %>%
  mutate(difference = After - Before) %>%
  select(-c(After, Before)) %>%
  pivot_wider(names_from = status, values_from = difference) %>%
  mutate(diff_in_diff = Inside - Outside) %>%
  select(-c(Inside, Outside))
mpa_d <- mean(mpa_diff_in_diff$diff_in_diff)
mpa_d
ggplot(mpa_diff_in_diff, aes(diff_in_diff)) +
  geom_histogram()

# H0: D = 0
# H1: D != 0

# Shuffle once
d_shuffle <- sim_data %>%
  group_by(pair, period, rep) %>%
  mutate(status = sample(status)) %>%
  ungroup() %>%
  pivot_wider(names_from = period, values_from = length_cm) %>%
  mutate(difference = After - Before) %>%
  select(-c(After, Before)) %>%
  pivot_wider(names_from = status, values_from = difference) %>%
  mutate(diff_in_diff = Inside - Outside) %>%
  select(-c(Inside, Outside))
ggplot(d_shuffle, aes(diff_in_diff)) +
  geom_histogram()

d_null <- replicate(10000, {
  d_shuffle <- sim_data %>%
    group_by(pair, period, rep) %>%
    mutate(status = sample(status)) %>%
    ungroup() %>%
    pivot_wider(names_from = period, values_from = length_cm) %>%
    mutate(difference = After - Before) %>%
    select(-c(After, Before)) %>%
    pivot_wider(names_from = status, values_from = difference) %>%
    mutate(diff_in_diff = Inside - Outside) %>%
    select(-c(Inside, Outside))
  mean(d_shuffle$diff_in_diff)
})
mpa_null_dist <- tibble(d_null = d_null)
ggplot(mpa_null_dist, aes(d_null)) +
  geom_histogram() +
  geom_vline(xintercept = mpa_d, color = "orchid", linewidth = 1.5)
mpa_p <- mean(abs(mpa_null_dist$d_null) > abs(mpa_d))
mpa_p
