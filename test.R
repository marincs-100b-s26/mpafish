library(tidyverse)

ccfrp <- Hmisc::mdb.get("data/2007-2016ccfrphl061217finalrf.accdb")

trip  <- ccfrp[["1-Trip Information"]]
catch <- ccfrp[["4-Caught Fishes"]]
spp   <- ccfrp[["Fish Species"]]

# Hmisc truncates decimal effort columns to 0 — use mdb-export for drift table
drift_raw <- read.csv(
  pipe("mdb-export data/2007-2016ccfrphl061217finalrf.accdb '3-Drift Information'"),
  check.names = TRUE, stringsAsFactors = FALSE
) |>
  mutate(
    t_start       = as.POSIXct(Start.Time, format = "%m/%d/%y %H:%M:%S"),
    t_end         = as.POSIXct(End.Time,   format = "%m/%d/%y %H:%M:%S"),
    drift_hrs     = as.numeric(difftime(t_end, t_start, units = "hours")),
    off_hrs       = (BAR......mins..Fishing.Time + FLY......mins..Fishing.Time +
                       BAT......mins..Fishing.Time) / 60,
    adj_drift_hrs = pmax(drift_hrs - off_hrs, 0),
    angler_hrs    = adj_drift_hrs * X..Anglers.Fishing
  ) |>
  filter(is.na(Exclude.Gear.Specific.CPUE) | Exclude.Gear.Specific.CPUE == "")

# Join drift -> trip for Area and MPA/REF
drift_info <- drift_raw |>
  select(Drift.ID, Trip.ID, angler_hrs) |>
  left_join(trip |>
              select(Trip.ID, Area, site_type = Site..MPA..REF.) |>
              mutate(across(everything(), as.character)),
            by = "Trip.ID")

# Keep only paired areas (both MPA and REF represented)
paired_areas <- drift_info |>
  count(Area, site_type) |>
  group_by(Area) |>
  filter(all(c("MPA", "REF") %in% site_type)) |>
  ungroup()

drift_paired <- drift_info |>
  semi_join(paired_areas, by = c("Area", "site_type"))

# Total effort per Area x site_type
effort <- drift_paired |>
  group_by(Area, site_type) |>
  summarise(total_angler_hrs = sum(angler_hrs, na.rm = TRUE), .groups = "drop")

# Species lookup
spp_lu <- spp |>
  select(-Rockfish) |>
  mutate(across(everything(), as.character)) |>
  filter(!Species %in% c("", "spp."))

# Catch joined to drift, species info
catch_sp <- catch |>
  select(Fish.ID, Drift.ID, Species.Code) |>
  mutate(across(everything(), as.character)) |>
  right_join(drift_paired, by = "Drift.ID") |>
  filter(!is.na(Area)) |>
  right_join(spp_lu, by = "Species.Code")

# Fish counts per species x Area x site_type
fish_counts <- catch_sp |>
  group_by(Species.Code, Common.Name, Area, site_type) |>
  summarise(n_fish = n(), .groups = "drop")

# CPUE = fish / angler-hrs; add paired outside site label
cpue <- fish_counts |>
  left_join(effort, by = c("Area", "site_type")) |>
  mutate(cpue = n_fish / total_angler_hrs) |>
  group_by(Species.Code, Area) |>
  filter(all(c("MPA", "REF") %in% site_type),
         min(n_fish) >= 20) |>
  ungroup() |>
  select(Species.Code, Common.Name, Area, site_type,
         n_fish, total_angler_hrs, cpue) |>
  arrange(Common.Name, Area, site_type)

# MPA effect
mpa_effect <- cpue |>
  group_by(Species.Code, Common.Name, Area) |>
  summarize(fold_cpue = cpue[site_type == "MPA"] / cpue[site_type == "REF"],
            .groups = "drop") |>
  mutate(log_fold_cpue = log2(fold_cpue))
mean_log_fold_cpue <- mean(mpa_effect$log_fold_cpue)

ggplot(mpa_effect, aes(log_fold_cpue)) +
  geom_histogram(bins = 20) +
  geom_vline(xintercept = 0,
             color = "cornflowerblue",
             linewidth = 1.5) +
  geom_vline(xintercept = mean_log_fold_cpue,
             color = "firebrick",
             linewidth = 1.5) +
  scale_x_continuous(breaks = -2:4,
                     labels = function(x) lapply(x, function(i) bquote(2^.(i)))) +
  facet_wrap(~Area) +
  theme_classic()

# Permutation test
set.seed(1234)
null_log_fold_cpue <- replicate(
  1e5,
  mean(mpa_effect$log_fold_cpue * sample(c(-1, 1), nrow(mpa_effect), replace = TRUE))
)
log_fold_cpue_pval <- sum(null_log_fold_cpue > mean_log_fold_cpue) / 1e6
ggplot(tibble(null_log_fold_cpue), aes(null_log_fold_cpue)) +
  geom_histogram(bins = 20) +
  geom_vline(xintercept = mean(mpa_effect$log_fold_cpue),
             color = "firebrick",
             linewidth = 1.5) +
  theme_classic()
log_fold_cpue_pval

# Questions to ask students. What patterns do you observe across species and/or
# areas? What's the overall pattern in variation? What observations stand out?
# Propose hypotheses to explain the overall pattern, and the exceptions.


