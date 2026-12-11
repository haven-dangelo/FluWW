# Libraries ---------------------------------------------------------------
pacman::p_load(tidyverse,
               lubridate,
               zoo,
               feasts,
               imputeTS,
               tsibble,
               slider,
               plotly,
               patchwork,
               gridExtra,
               surveillance,
               RColorBrewer,
               forecast,
               fable,
               ggforce, update = F)

# Import CHC data and normalize------------------------------------------
county_week_flu_v3_imputed <- readr::read_csv("~/Library/CloudStorage/GoogleDrive-nd672@georgetown.edu/My Drive/Lab Files/GNAR_FLU/Data/Flu/county_week_flu_v3_imputed.csv")

# Clean data and fix formats -----------------------------------------------
county_week_flu_v3_imputed_clean <- county_week_flu_v3_imputed
county_week_flu_v3_imputed_clean$year_week_dt <- as_date(county_week_flu_v3_imputed$year_week_dt, format =
                                                           "%G-%V-%u")
# # Normalization -----------------------------------------------------------
# #Import all-cause data
county_week_ac_v3_imputed <- readr::read_csv("~/Library/CloudStorage/GoogleDrive-nd672@georgetown.edu/My Drive/Lab Files/GNAR_FLU/Data/Flu/county_week_ac_v3_imputed.csv")
#merge ac with flu data by county and year_week

df <- left_join(
  county_week_flu_v3_imputed_clean,
  county_week_ac_v3_imputed,
  by = c("county_fips", "year_week")
) |>
  rename(all_cause_weekly = all_cause_wtd) |>
  mutate(year = sub("-.*", "", year_week)) |>
  group_by(county_fips, year) |>
  # get mean of all cause weekly by county and year
  mutate(
    all_cause_weekly_mean = mean(all_cause_weekly, na.rm = TRUE)
  ) |>
  ungroup()
# calculate weekly factor and scale up cases accordingly

df <- df  |> mutate(all_cause_weekly_mean_factor = all_cause_weekly/all_cause_weekly_mean)
df <- df |> mutate(conf_flu_adjusted = conf_flu/ all_cause_weekly_mean_factor)
df <- df |> mutate(conf_flu_adjusted_norm=conf_flu_adjusted/all_cause_weekly)
# county_flu_ac_season_norm <- readRDS(file = "~/Library/CloudStorage/GoogleDrive-nd672@georgetown.edu/My Drive/Lab Files/GNAR_FLU/Data/Flu/county_flu_ac_season_norm.RDS")

# #Correct date format
df_yw <- mutate(df, year_week=yearweek(year_week_dt))
# #make tsibble
ts <- tsibble(df_yw, index = year_week, key=county_fips)
#toy counties (San Diego CA, Los Angeles CA, DuPage IL, Essex NJ, Orange FL)
# present in CHC, NWSS and WastewaterSCAN; changed 2026-12-10 from LA, Cook, Fulton, Suffolk
counties_CHC_toy<- c("06073", "06037", "17043", "34013", "12095")
# counties_to_keep_CHC <- ts |>
#   as_tibble() |>
#   group_by(county_fips) |>
#   filter(any(season == "2023-2024" & season_all_cause >= 5000 & conf_flu > 10, na.rm = TRUE)) |>
#   ungroup() |>
#   distinct(county_fips) |>
#   pull(county_fips)

# Import inpatient only CHC data
df_inpatient <- read_csv("county_week_conf_flu_inpatient_imputed.csv") |> mutate(year=sub("-.*", "", year_week))

# Compute Inpatient and Outpatient Incidence ------------------------------
df_inpatient_all_cause <- left_join(df_inpatient,county_week_ac_v3_imputed, by=c("county_fips", "year_week"))|> rename(conf_flu_inpatient=conf_flu, all_cause_weekly=all_cause_wtd)
df_inpatient_all_cause_mean <- df_inpatient_all_cause |> group_by(county_fips, year) |>
  # get mean of all cause weekly by county and year
  mutate(
    all_cause_weekly_mean = mean(all_cause_weekly, na.rm = TRUE)
  ) |>
  ungroup()
df_inpatient_all_cause_mean<- df_inpatient_all_cause_mean |> mutate(all_cause_weekly_mean_factor = all_cause_weekly/all_cause_weekly_mean,
                                                                    conf_flu_inpatient_adjusted=conf_flu_inpatient/all_cause_weekly_mean_factor,
                                                                    conf_flu_inpatient_adjusted_norm=conf_flu_inpatient_adjusted/all_cause_weekly)
df_inpatient_outpatient <- left_join(df, df_inpatient_all_cause_mean, by=c("county_fips", "year_week", "year_week_dt")) |> mutate(conf_flu_outpatient=conf_flu - conf_flu_inpatient,
                                                                                                                                  conf_flu_outpatient_adjusted=conf_flu_outpatient/ all_cause_weekly_mean_factor.x,
                                                                                                                                  conf_flu_outpatient_adjusted_norm = conf_flu_outpatient_adjusted / all_cause_weekly.x) #check this



# Plot series before standardization --------------------------------------
df_plot_long <- df_inpatient_outpatient |>
  pivot_longer(
    cols = c(conf_flu_inpatient_adjusted_norm, conf_flu_outpatient_adjusted_norm),
    names_to = "setting",
    values_to = "adjusted_norm"
  ) |>
  mutate(
    setting = recode(setting,
                     conf_flu_inpatient_adjusted_norm = "Inpatient",
                     conf_flu_outpatient_adjusted_norm = "Outpatient")
  ) |>
  arrange(county_fips, year_week_dt)

# base plot used to count the number of pages
make_plot <- function(page) {
  ggplot(df_plot_long,
         aes(x = year_week_dt, y = adjusted_norm, color = setting, group = setting)) +
    geom_line(linewidth = 0.4) +
    facet_wrap_paginate(~ county_fips, ncol = 3, nrow = 3, page = page, scales = "free_y") +
    labs(
      x = "Week",
      y = "Flu cases, adjusted and normalized",
      color = "Setting",
      title = "Adjusted and normalized flu cases by county"
    ) +
    theme_bw() +
    theme(legend.position = "bottom")
}

# [ALL-COUNTY PLOTS OFF] all counties, before standardization; uncomment to save
# n_total_pages <- n_pages(make_plot(1))

# # save all pages to one PDF
# pdf("flu_inpatient_outpatient_by_county.pdf", width = 11, height = 8.5)
# for (i in seq_len(n_total_pages)) {
#   print(make_plot(i))
# }
# dev.off()


# Standardization ---------------------------------------------------------
# Works directly on df_inpatient_outpatient. Total, inpatient and outpatient
# series share the same all-cause adjustment factor and denominator, so they
# are on the same scale going in.

out_dir_ts  <- "~/Library/CloudStorage/GoogleDrive-nd672@georgetown.edu/My Drive/Lab Files/FluWW/Imputed_Time_Series"
out_dir_std <- "~/Library/CloudStorage/GoogleDrive-nd672@georgetown.edu/My Drive/Lab Files/FluWW/Standardized_Time_Series"
fig_dir     <- "Figures"
toy_fig_dir <- file.path(fig_dir, "toy_counties")
dir.create(toy_fig_dir, showWarnings = FALSE, recursive = TRUE)

epi_months <- c(10, 11, 12, 1, 2, 3, 4)

# (x - mean over weeks in complete epidemic seasons) / sd over all weeks, within one county
standardize_epi <- function(x, in_season) {
  s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0 || !any(in_season)) return(rep(NA_real_, length(x)))
  (x - mean(x[in_season], na.rm = TRUE)) / s
}

# [C8] (2026-12-11) Growth-rate epidemic windows ---------------------------------
# Defines each county's season from the data instead of the fixed Oct-Apr months.
# Uses the epidemic-window method defined (but not applied) in flu_WWSCAN_clean.R:
#   - z-score the series within the county, smooth it (3-week centered mean)
#   - weekly growth = change in the smoothed z-score
#   - "sustained growth"  = growth >  epi_g_thresh for at least epi_k weeks in a row
#     "sustained decline" = growth < -epi_g_thresh for at least epi_k weeks in a row
#   - window = first week of sustained growth through the last week of sustained
#     decline after it, searched separately within each July-June year
#   - a window counts only if the series has at least epi_min_obs observed weeks in it
# The window then replaces the Oct-Apr season: it sets the baseline weeks for the
# standardization mean and the seasons shown in the per-season plots.
# [C9] Every season definition listed here is run and saved separately.
season_definitions <- c("growth", "months")   # "growth" = data-defined windows; "months" = fixed Oct-Apr
season_titles <- c(growth = "growth-rate windows", months = "Oct-Apr seasons")
epi_window_series <- "total_norm" # series the windows are found from (any column in the
# combined table, e.g. "cdc_flu_a_wastewater" or
# "wwscan_flu_a_gc_g_dry_weight")
epi_g_thresh <- 0.1   # growth threshold, in SDs per week (on the smoothed z-score)
epi_k        <- 2     # consecutive weeks of growth/decline required to count as "sustained"
epi_min_obs  <- 15    # minimum observed (non-NA) points within the epidemic window
stopifnot(all(season_definitions %in% c("growth", "months")))

# TRUE only for runs of TRUE that last at least k weeks (from flu_WWSCAN_clean.R)
in_run <- function(flag, k) {
  flag[is.na(flag)] <- FALSE
  r <- rle(flag)
  r$values <- r$values & r$lengths >= k
  inverse.rle(r)
}

# Window = first week of sustained growth through the last week of sustained decline
# after it (from flu_WWSCAN_clean.R)
epi_window <- function(growing, declining) {
  idx <- seq_along(growing)
  s <- which(growing)[1]
  if (is.na(s)) return(rep(FALSE, length(idx)))
  e <- which(declining & idx > s)
  if (!length(e)) return(rep(FALSE, length(idx)))
  idx >= s & idx <= max(e)
}

# Replaces season / complete_season with the growth-rate windows.
# Expects one row per county-week with columns county_fips, year_week, month, yr.
apply_growth_epi_windows <- function(df, series_col) {
  df |>
    arrange(county_fips, year_week) |>
    mutate(epi_year_start = if_else(month >= 7, yr, yr - 1L),   # July-June search years
           epi_year       = paste0(epi_year_start, "-", epi_year_start + 1)) |>
    group_by(county_fips) |>
    mutate(
      epi_z        = (.data[[series_col]] - mean(.data[[series_col]], na.rm = TRUE)) /
        sd(.data[[series_col]], na.rm = TRUE),
      epi_z_smooth = slider::slide_dbl(epi_z, ~ mean(.x, na.rm = TRUE),
                                       .before = 1, .after = 1, .complete = FALSE),
      epi_growth   = epi_z_smooth - dplyr::lag(epi_z_smooth)
    ) |>
    group_by(county_fips, epi_year) |>
    mutate(
      epi_growing      = in_run(epi_growth >  epi_g_thresh, epi_k),
      epi_declining    = in_run(epi_growth < -epi_g_thresh, epi_k),
      in_epi_window    = epi_window(epi_growing, epi_declining),
      epi_window_n_obs = sum(in_epi_window & !is.na(.data[[series_col]])),
      epi_window_valid = epi_window_n_obs >= epi_min_obs
    ) |>
    ungroup() |>
    mutate(
      season          = if_else(in_epi_window & epi_window_valid, epi_year, NA_character_),
      complete_season = !is.na(season)
    ) |>
    select(-epi_year_start, -epi_z, -epi_z_smooth)
}

# One tidy table of the series to standardize.
# county_fips is zero-padded so "06037" etc. match if read_csv parsed FIPS as numbers.
flu_series <- df_inpatient_outpatient |>
  transmute(
    county_fips      = str_pad(as.character(county_fips), 5, pad = "0"),
    is_toy           = county_fips %in% counties_CHC_toy,
    year_week_dt,
    year_week        = yearweek(year_week_dt),
    all_cause_weekly = all_cause_weekly.x,
    conf_flu,
    conf_flu_inpatient,
    conf_flu_outpatient,
    total_norm       = conf_flu_adjusted_norm,
    inpatient_norm   = conf_flu_inpatient_adjusted_norm,
    outpatient_norm  = conf_flu_outpatient_adjusted_norm,
    # inpatient share of total confirmed flu, bounded to [0, 1]
    inpatient_prop   = if_else(conf_flu > 0,
                               pmin(conf_flu_inpatient / conf_flu, 1),
                               NA_real_),
    inpatient_all_cause = all_cause_weekly * inpatient_prop
  )

# Checks
n_neg_outpatient <- sum(flu_series$conf_flu_outpatient < 0, na.rm = TRUE)
if (n_neg_outpatient > 0) {
  warning(n_neg_outpatient, " county-weeks have inpatient > total (negative outpatient).")
}
# Negative inpatient values can only come from the imputed inputs:
#   (a) conf_flu_inpatient < 0 in county_week_conf_flu_inpatient_imputed.csv (line 65)
#   (b) all_cause_weekly <= 0 in county_week_ac_v3_imputed.csv (line 27), which can flip
#       the sign of the factor (line 75) or make the yearly mean negative (line 72)
# Either one carries through to inpatient_norm, inpatient_prop and inpatient_all_cause.
neg_checks <- c(
  "raw inpatient < 0"         = sum(flu_series$conf_flu_inpatient < 0, na.rm = TRUE),
  "all-cause weekly <= 0"     = sum(flu_series$all_cause_weekly <= 0, na.rm = TRUE),
  "inpatient_norm < 0"        = sum(flu_series$inpatient_norm < 0, na.rm = TRUE),
  "inpatient_prop < 0"        = sum(flu_series$inpatient_prop < 0, na.rm = TRUE)
)
if (any(neg_checks > 0)) {
  warning("Negative inpatient inputs or outputs (county-weeks): ",
          paste(names(neg_checks), neg_checks, sep = " = ", collapse = "; "))
}
missing_toy <- setdiff(counties_CHC_toy, unique(flu_series$county_fips))
if (length(missing_toy) > 0) {
  warning("Toy counties not found in data: ", paste(missing_toy, collapse = ", "))
}

saveRDS(flu_series, file = file.path(out_dir_ts, "county_flu_total_inpatient_outpatient_norm.RDS"))


# Season all-cause method ---------------------------------------------------
# [C4] (2026-12-10) A second CHC normalization, run alongside the one above.
#   Method "python_method" (above, lines 45-80): the text instructions + Python code
#     conf_flu_adjusted_norm = (conf_flu / (ac_weekly / ac_weekly_mean)) / ac_weekly
#     inpatient and outpatient (= total - inpatient, on raw counts) get the same steps
#   Method "season_allcause" (this block): as in the 06037 toy script
#     inpatient  = conf_flu_inpatient / season_all_cause
#     outpatient = (conf_flu_adj - conf_flu_inpatient) / season_all_cause
#     total      = conf_flu_adj / season_all_cause
#   conf_flu_adj and season_all_cause come from county_flu_ac_season_norm.RDS.
#   Inpatient is NOT adjusted by the weekly factor here; only the total is.
county_flu_ac_season_norm <- readRDS(file = "~/Library/CloudStorage/GoogleDrive-nd672@georgetown.edu/My Drive/Lab Files/GNAR_FLU/Data/Flu/county_flu_ac_season_norm.RDS") |>
  as_tibble() |>
  mutate(county_fips = str_pad(as.character(county_fips), 5, pad = "0"),
         year_week   = yearweek(year_week_dt))

inpatient_weekly <- read_csv("county_week_conf_flu_inpatient_imputed.csv") |>
  transmute(county_fips = str_pad(as.character(county_fips), 5, pad = "0"),
            year_week   = yearweek(year_week_dt),
            conf_flu_inpatient = conf_flu)

flu_series_season <- county_flu_ac_season_norm |>
  left_join(inpatient_weekly, by = c("county_fips", "year_week")) |>
  transmute(
    county_fips,
    is_toy           = county_fips %in% counties_CHC_toy,
    year_week_dt     = as_date(year_week_dt),
    year_week,
    season_all_cause,
    conf_flu,
    conf_flu_adj,
    conf_flu_inpatient,
    conf_flu_outpatient = conf_flu_adj - conf_flu_inpatient,   # adjusted total - raw inpatient
    total_norm       = conf_flu_adj / season_all_cause,
    inpatient_norm   = conf_flu_inpatient / season_all_cause,
    outpatient_norm  = (conf_flu_adj - conf_flu_inpatient) / season_all_cause,
    # inpatient share of the adjusted total, bounded to [0, 1]
    inpatient_prop   = if_else(conf_flu_adj > 0,
                               pmax(pmin(conf_flu_inpatient / conf_flu_adj, 1), 0),
                               NA_real_),
    inpatient_all_cause = season_all_cause * inpatient_prop
  )

n_neg_outpatient_season <- sum(flu_series_season$conf_flu_outpatient < 0, na.rm = TRUE)
if (n_neg_outpatient_season > 0) {
  warning("[season_allcause] ", n_neg_outpatient_season,
          " county-weeks have inpatient > adjusted total (negative outpatient).")
}
missing_toy_season <- setdiff(counties_CHC_toy, unique(flu_series_season$county_fips))
if (length(missing_toy_season) > 0) {
  warning("[season_allcause] Toy counties not found: ", paste(missing_toy_season, collapse = ", "))
}

saveRDS(flu_series_season,
        file = file.path(out_dir_ts, "county_flu_total_inpatient_outpatient_norm_season_allcause.RDS"))

# The two methods, run separately below
flu_methods <- list(
  python_method   = flu_series,          # text instructions + Python code
  season_allcause = flu_series_season    # season all-cause definitions
)
method_titles <- c(python_method   = "Weekly all-cause method",
                   season_allcause = "Season all-cause method")



# Wastewater data ---------------------------------------------------------
# CHANGE LOG (2026-12-10) -------------------------------------------------
# [C1] Wastewater now comes from the saved outputs of flu_NWSS_clean.R and
#      flu_WWSCAN_clean.R, replacing the raw re-aggregation done here before.
#      This brings in their cleaning steps:
#        - NWSS sites listed under several counties are split per county
#        - NWSS sites serving < 5,000 people are dropped
#        - counties with too little data are dropped (each script's own criteria)
#        - weekly sums use na.rm = FALSE (any missing sample -> NA week)
#        - gaps are filled by linear interpolation, clipped at 0
# [C2] The standardized wastewater series is the linear-interpolated one, as in
#      the cleaning scripts. Observed (pre-interpolation) sums are kept as *_observed.
# [C3] Wastewater baseline mean is a switch (ww_baseline below):
#        "epi_season" = mean over complete Oct-Apr seasons (same as CHC; default,
#                       unchanged from the previous version of this script)
#        "june"       = mean over June weeks, as in the cleaning scripts
#      SD is over all weeks in both cases.
# [C6] WastewaterSCAN is now rebuilt in this script from the raw CSV, repeating
#      flu_WWSCAN_clean.R's steps without its "<= 10 missing weeks" county rule.
# [C7] NWSS is now rebuilt in this script too, repeating flu_NWSS_clean.R's steps.
# Neither cleaning script needs to be run first; this script reads the source files
# directly and leaves both cleaning scripts and their outputs untouched.
# --------------------------------------------------------------------------

ww_baseline <- "epi_season"   # [C3] "epi_season" or "june"
stopifnot(ww_baseline %in% c("epi_season", "june"))

# [C5] (2026-12-10) Keep only the period with wastewater data, per county.
#   TRUE:  each county starts at the first flu season (Oct-Apr) in which either
#          wastewater source has data; earlier seasons are dropped before
#          standardization, so CHC means and SDs use only that period.
#          Counties with no wastewater data at all are dropped.
#   FALSE: previous behavior (all weeks of the CHC series).
restrict_to_ww_period <- TRUE

flu_counties <- unique(c(flu_series$county_fips, flu_series_season$county_fips))

# [C7] (2026-12-10) CDC NWSS Influenza A, rebuilt here from the cleaned NWSS RDS.
#      flu_NWSS_clean.R is NOT changed; its steps are repeated below unchanged:
#        - sites listed under several counties split into one row per county
#        - sites serving < 5,000 people dropped
#        - weekly sum per county with na.rm = FALSE
#        - county rule: > 20 observed weeks, > 75% observed, >= 1 summer (Jun-Sep)
#          observation, > 1 season (seasons run July-June, as in that script)
#        - gaps filled inside each county's range by linear interpolation, clipped at 0
#      Only differences: numbers are read with to_num(), which also handles text with
#      thousands separators ("120,000"), and county FIPS are zero-padded.
to_num <- function(x) if (is.numeric(x)) x else readr::parse_number(as.character(x))

nwss_raw <- readRDS("CDC_Wastewater_Data_for_Influenza_A_20260910_clean.RDS") |>
  separate_rows(county_fips, sep = ",") |>
  mutate(county_fips = str_pad(str_trim(county_fips), 5, pad = "0"),
         year_week   = yearweek(sample_collect_date),
         population_served      = to_num(population_served),
         pcr_target_flowpop_lin = to_num(pcr_target_flowpop_lin)) |>
  filter(population_served >= 5000)

nwss_ts <- nwss_raw |>
  group_by(county_fips, year_week) |>
  summarise(pcr_target_flowpop_lin_sum = sum(pcr_target_flowpop_lin, na.rm = FALSE),
            .groups = "drop") |>
  tsibble(key = county_fips, index = year_week)

nwss_counties_keep <- nwss_ts |>
  fill_gaps() |>
  as_tibble() |>
  mutate(
    date   = as.Date(year_week),
    month  = lubridate::month(date),
    season = ifelse(lubridate::month(date) >= 7,
                    paste0(lubridate::year(date), "-", lubridate::year(date) + 1),
                    paste0(lubridate::year(date) - 1, "-", lubridate::year(date)))
  ) |>
  group_by(county_fips) |>
  summarise(
    n_total          = n(),
    n_non_missing    = sum(!is.na(pcr_target_flowpop_lin_sum)),
    prop_non_missing = n_non_missing / n_total,
    n_summer         = sum(!is.na(pcr_target_flowpop_lin_sum) & month %in% 6:9),
    n_seasons        = n_distinct(season),
    .groups = "drop"
  ) |>
  filter(n_non_missing > 20, prop_non_missing > 0.75, n_summer > 0, n_seasons > 1) |>
  pull(county_fips)
message("[C7] NWSS counties kept: ", length(nwss_counties_keep))

nwss_interpolated <- nwss_ts |>
  filter(county_fips %in% nwss_counties_keep) |>
  fill_gaps(.full = FALSE) |>
  group_by_key() |>
  mutate(pcr_target_flowpop_lin_sum_linear_interpolated =
           pmax(0, na_interpolation(pcr_target_flowpop_lin_sum, option = "linear"))) |>
  ungroup()
saveRDS(nwss_interpolated,
        file = file.path(out_dir_ts, "CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated_rebuilt.RDS"))

cdc_wastewater_weekly <- nwss_interpolated |>
  as_tibble() |>
  transmute(
    county_fips,
    year_week,
    cdc_flu_a_wastewater          = pcr_target_flowpop_lin_sum_linear_interpolated,
    cdc_flu_a_wastewater_observed = pcr_target_flowpop_lin_sum
  ) |>
  filter(county_fips %in% flu_counties)

# Previous version, reading the output of flu_NWSS_clean.R:
# # [C1][C2] CDC NWSS Influenza A, cleaned and interpolated in flu_NWSS_clean.R
# cdc_wastewater_weekly <- readRDS(file.path(
#   out_dir_ts, "CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated.RDS")) |>
#   as_tibble() |>
#   ungroup() |>
#   transmute(
#     county_fips = str_pad(as.character(county_fips), 5, pad = "0"),
#     year_week,
#     cdc_flu_a_wastewater          = pcr_target_flowpop_lin_sum_linear_interpolated,
#     cdc_flu_a_wastewater_observed = pcr_target_flowpop_lin_sum
#   ) |>
#   filter(county_fips %in% flu_counties)

# [C6] (2026-12-10) WastewaterSCAN Influenza A, rebuilt here from the raw CSV with
#      a relaxed county rule. flu_WWSCAN_clean.R is NOT changed; its steps are
#      repeated below, with one difference:
#        flu_WWSCAN_clean.R: filter(n_missing <= 10, prop_non_missing > 0.5, n_summer > 0)
#        here:               filter(prop_non_missing > 0.5, n_summer > 0)
#      Same as the cleaning script: NaN -> NA, ISO weeks starting Monday, weekly sum
#      with na.rm = FALSE, lat/lon from the first sample, gaps filled inside each
#      county's range by linear interpolation clipped at 0.
wwscan_raw <- readr::read_csv(
  "wwscan_flu_city_agg_with_county_info.csv",
  col_types = cols(
    collection_date = col_date(format = "%m/%d/%Y"),
    FIPS = col_character()
  ),
  col_select = c("collection_date", "Influenza_A_gc_g_dry_weight_pop_wt", "lat", "lon", "FIPS")
) |>
  mutate(across(where(is.numeric), ~ ifelse(is.nan(.), NA, .))) |>
  rename(county_fips = FIPS) |>
  mutate(county_fips = str_pad(county_fips, 5, pad = "0"),
         year_week   = yearweek(collection_date, week_start = 1)) |>
  filter(county_fips %in% flu_counties)

wwscan_ts <- wwscan_raw |>
  group_by(year_week, county_fips) |>
  summarise(
    Influenza_A_gc_g_dry_weight_pop_wt_sum = sum(Influenza_A_gc_g_dry_weight_pop_wt, na.rm = FALSE),
    lat = first(lat),
    lon = first(lon),
    .groups = "drop"
  ) |>
  as_tsibble(index = year_week, key = county_fips)

wwscan_counties_keep <- wwscan_ts |>
  fill_gaps() |>
  as_tibble() |>
  mutate(month = lubridate::month(as_date(year_week))) |>
  group_by(county_fips) |>
  summarise(
    n_total          = n(),
    n_non_missing    = sum(!is.na(Influenza_A_gc_g_dry_weight_pop_wt_sum)),
    prop_non_missing = n_non_missing / n_total,
    n_summer         = sum(!is.na(Influenza_A_gc_g_dry_weight_pop_wt_sum) & month %in% 6:9),
    .groups = "drop"
  ) |>
  filter(prop_non_missing > 0.5, n_summer > 0) |>   # [C6] "n_missing <= 10" removed
  pull(county_fips)
message("[C6] WastewaterSCAN counties kept with relaxed rule: ", length(wwscan_counties_keep))

wwscan_imputed_relaxed <- wwscan_ts |>
  filter(county_fips %in% wwscan_counties_keep) |>
  fill_gaps(.full = FALSE) |>
  group_by_key() |>
  mutate(Influenza_A_gc_g_dry_weight_pop_wt_linear_interpolated =
           pmax(0, na_interpolation(Influenza_A_gc_g_dry_weight_pop_wt_sum, option = "linear"))) |>
  ungroup()
saveRDS(wwscan_imputed_relaxed,
        file = file.path(out_dir_ts, "wwscan_flu_city_agg_with_county_info_clean_ts_imputed_relaxed.RDS"))

wwscan_weekly <- wwscan_imputed_relaxed |>
  as_tibble() |>
  transmute(
    county_fips,
    year_week,
    wwscan_flu_a_gc_g_dry_weight          = Influenza_A_gc_g_dry_weight_pop_wt_linear_interpolated,
    wwscan_flu_a_gc_g_dry_weight_observed = Influenza_A_gc_g_dry_weight_pop_wt_sum,
    wwscan_lat = lat,
    wwscan_lon = lon
  )

# Previous version, reading the output of flu_WWSCAN_clean.R (strict 10-week rule):
# wwscan_weekly <- readRDS(file.path(
#   out_dir_ts, "wwscan_flu_city_agg_with_county_info_clean_ts_imputed.RDS")) |>
#   as_tibble() |>
#   ungroup() |>
#   transmute(
#     county_fips = str_pad(as.character(county_fips), 5, pad = "0"),
#     year_week,
#     wwscan_flu_a_gc_g_dry_weight          = Influenza_A_gc_g_dry_weight_pop_wt_linear_interpolated,
#     wwscan_flu_a_gc_g_dry_weight_observed = Influenza_A_gc_g_dry_weight_pop_wt_sum,
#     wwscan_lat = lat,
#     wwscan_lon = lon
#   ) |>
#   filter(county_fips %in% flu_counties)


# Plot settings and helpers -------------------------------------------------
series_labels <- c(total_norm                   = "Total",
                   inpatient_norm               = "Inpatient",
                   outpatient_norm              = "Outpatient",
                   inpatient_all_cause          = "Inpatient all-cause",
                   cdc_flu_a_wastewater         = "CDC wastewater",
                   wwscan_flu_a_gc_g_dry_weight = "WWScan wastewater")
series_colors <- c(Total                 = "hotpink3",
                   Inpatient             = "steelblue",
                   Outpatient            = "darkorange",
                   `Inpatient all-cause` = "darkgreen",
                   `CDC wastewater`      = "purple4",
                   `WWScan wastewater`   = "goldenrod3")

# Short title; method, season and page number go in the subtitle
make_pages <- function(data, title, color_var, colors, ncol = 2, nrow = 3,
                       y_lab = "Value", subtitle = NULL) {
  counties <- sort(unique(data$county_label))
  per_page <- ncol * nrow
  n_pg     <- ceiling(length(counties) / per_page)
  map(seq_len(n_pg), function(pg) {
    idx <- ((pg - 1) * per_page + 1):min(pg * per_page, length(counties))
    data |>
      filter(county_label %in% counties[idx]) |>
      ggplot(aes(x = year_week_dt, y = value, color = .data[[color_var]])) +
      geom_line(na.rm = TRUE) +
      facet_wrap(~ county_label, scales = "free_y", ncol = ncol) +
      scale_color_manual(values = colors) +
      labs(title = title,
           subtitle = paste(c(subtitle,
                              if (n_pg > 1) sprintf("Page %d of %d", pg, n_pg)),
                            collapse = "  |  "),
           x = "Week", y = y_lab, color = NULL) +
      theme_minimal(base_size = 11) +
      theme(plot.title.position = "plot",
            plot.title    = element_text(face = "bold", size = 15),
            plot.subtitle = element_text(size = 11, colour = "grey35",
                                         margin = margin(b = 8)),
            strip.text    = element_text(face = "bold", size = 10),
            axis.text.x   = element_text(angle = 45, hjust = 1),
            legend.position = "bottom")
  })
}

# Same as make_pages, but one season (Oct-Apr) per page; May-Sep weeks are dropped
make_pages_by_season <- function(data, title, ..., subtitle = NULL) {
  seasons <- sort(unique(na.omit(data$season)))
  map(seasons, function(ssn) {
    make_pages(filter(data, season == ssn), title, ...,
               subtitle = paste(c(subtitle, paste("Season", ssn)), collapse = "  |  "))
  }) |>
    list_flatten()
}

save_pages <- function(plots, file, width = 12, height = 14) {
  pdf(file, width = width, height = height)
  on.exit(dev.off())
  walk(plots, print)
  invisible(file)
}

# Full plot set for one group of counties
# by_season = TRUE gives one season per page and adds "_by_season" to file names
# label (the method name) goes in every plot subtitle
make_all_plots <- function(dir, prefix, norm_long, std_long, orig_vs_std_long,
                           ncol, nrow, width, height, by_season = FALSE, label = "") {
  three <- c("Total", "Inpatient", "Outpatient")
  make_pages <- if (by_season) make_pages_by_season else make_pages
  sfx <- if (by_season) "_by_season" else ""
  sub <- if (nzchar(label)) label else NULL
  
  # 1. normalized series before standardization
  norm_long |>
    filter(series %in% three) |>
    make_pages("Normalized flu cases", "series", series_colors,
               ncol, nrow, y_lab = "Normalized", subtitle = sub) |>
    save_pages(file.path(dir, paste0(prefix, "_flu_total_inpatient_outpatient_norm_by_county", sfx, ".pdf")),
               width, height)
  
  # 2. original vs standardized, one PDF per series
  for (s in levels(orig_vs_std_long$series)) {
    orig_vs_std_long |>
      filter(series == s) |>
      make_pages(paste0(s, ": original vs standardized"), "type",
                 c(Original = "grey40", Standardized = unname(series_colors[s])),
                 ncol, nrow, subtitle = sub) |>
      save_pages(file.path(dir, paste0(prefix, "_flu_",
                                       str_replace_all(tolower(s), "[^a-z]+", "_"),
                                       "_original_vs_standardized_by_county", sfx, ".pdf")),
                 width, height)
  }
  
  # 3. total, inpatient, outpatient standardized together
  std_long |>
    filter(series %in% three) |>
    make_pages("Standardized flu cases", "series", series_colors,
               ncol, nrow, y_lab = "Standardized value", subtitle = sub) |>
    save_pages(file.path(dir, paste0(prefix, "_flu_total_inpatient_outpatient_standardized_by_county", sfx, ".pdf")),
               width, height)
  
  # 4. clinical vs wastewater, standardized
  std_long |>
    filter(series %in% c(three, "CDC wastewater", "WWScan wastewater")) |>
    make_pages("Standardized flu cases and wastewater", "series",
               series_colors, ncol, nrow, y_lab = "Standardized value", subtitle = sub) |>
    save_pages(file.path(dir, paste0(prefix, "_flu_clinical_and_wastewater_standardized_by_county", sfx, ".pdf")),
               width, height)
  
  # 5. all standardized series, incl. inpatient all-cause
  std_long |>
    make_pages("All standardized series", "series",
               series_colors, ncol, nrow, y_lab = "Standardized value", subtitle = sub) |>
    save_pages(file.path(dir, paste0(prefix, "_flu_all_series_standardized_by_county", sfx, ".pdf")),
               width, height)
}


# Run each method x season definition separately ------------------------------
# [C4] Same wastewater join, standardization and plots for each CHC method.
# [C9] Inside each method, every season definition is run separately.
# Outputs carry both names:
#   combined (before standardization): ..._combined_<method>.RDS   (same for both season definitions)
#   standardized data: ..._standard_<method>_<season definition>.RDS / .csv
#   growth windows:    epi_windows_<method>_growth.csv
#   plots:             Figures/toy_counties/<method>_<season definition>/
#   in memory:         standardized_results[["<method>_<season definition>"]]
standardized_results <- list()   # [C9] one entry per <method>_<season definition>

for (method in names(flu_methods)) {
  
  # Combine flu and wastewater. full_join keeps wastewater weeks with no flu data,
  # restricted to counties present in the flu data.
  combined_series <- flu_methods[[method]] |>
    full_join(cdc_wastewater_weekly, by = c("county_fips", "year_week")) |>
    full_join(wwscan_weekly,         by = c("county_fips", "year_week")) |>
    mutate(
      year_week_dt = coalesce(year_week_dt, as_date(year_week)),
      is_toy       = county_fips %in% counties_CHC_toy
    ) |>
    arrange(county_fips, year_week)
  
  # [C5] Drop seasons before wastewater is available in each county.
  # Cutoff = 1 October of the season in which wastewater starts; if wastewater
  # starts in May-September, the cutoff is the first wastewater week itself.
  if (restrict_to_ww_period) {
    ww_start <- combined_series |>
      filter(!is.na(cdc_flu_a_wastewater) | !is.na(wwscan_flu_a_gc_g_dry_weight)) |>
      group_by(county_fips) |>
      summarise(ww_first_week = min(year_week_dt), .groups = "drop") |>
      mutate(
        ww_m = lubridate::month(ww_first_week),
        ww_y = lubridate::year(ww_first_week),
        ww_season_start_yr = if_else(ww_m <= 4, ww_y - 1, ww_y),
        ww_cutoff = pmin(ww_first_week, lubridate::make_date(ww_season_start_yr, 10, 1))
      ) |>
      select(county_fips, ww_first_week, ww_cutoff)
    
    n_before <- n_distinct(combined_series$county_fips)
    combined_series <- combined_series |>
      inner_join(ww_start, by = "county_fips") |>
      filter(year_week_dt >= ww_cutoff)
    message("[", method, "] kept ", n_distinct(combined_series$county_fips), " of ", n_before,
            " counties with wastewater data; weeks before each county's first wastewater season dropped")
  }
  
  saveRDS(combined_series,
          file = file.path(out_dir_ts, paste0("county_flu_wastewater_combined_", method, ".RDS")))
  
  # [C9] Run each season definition separately; every output name carries
  # <method>_<season definition>, so no run overwrites another.
  for (season_def in season_definitions) {
    run_id    <- paste(method, season_def, sep = "_")
    run_label <- paste0(method_titles[[method]], ", ", season_titles[[season_def]])
    
    # Standardize flu and wastewater series
    flu_series_seasons <- combined_series |>
      mutate(
        month = lubridate::month(year_week_dt),
        yr    = lubridate::year(year_week_dt),   # surveillance masks year()
        # season runs October of year n to April of year n+1; May-September has no season
        season_start = if_else(month >= 10, yr, yr - 1L),
        season = if_else(month %in% epi_months,
                         paste0(season_start, "-", season_start + 1),
                         NA_character_)
      ) |>
      # a season counts only if all seven months (Oct-Apr) are present for that county,
      # which drops partial seasons at the start and end of the series
      group_by(county_fips, season) |>
      mutate(complete_season = !is.na(season) & n_distinct(month) == length(epi_months)) |>
      ungroup()
    
    # [C8] Replace the fixed Oct-Apr seasons with growth-rate epidemic windows
    if (season_def == "growth") {
      flu_series_seasons <- apply_growth_epi_windows(flu_series_seasons, epi_window_series)
      epi_windows <- flu_series_seasons |>
        filter(in_epi_window) |>
        group_by(county_fips, epi_year) |>
        summarise(window_start = min(year_week_dt), window_end = max(year_week_dt),
                  n_weeks = n(), n_obs = first(epi_window_n_obs), valid = first(epi_window_valid),
                  .groups = "drop")
      write_csv(epi_windows, file.path(out_dir_std, paste0("epi_windows_", run_id, ".csv")))
      message("[C8][", run_id, "] growth-rate windows from ", epi_window_series, ": ",
              sum(epi_windows$valid), " valid county-seasons in ",
              n_distinct(epi_windows$county_fips[epi_windows$valid]), " counties")
    }
    
    flu_series_standard <- flu_series_seasons |>
      # [C3] baseline weeks for wastewater
      mutate(ww_in_baseline = if (ww_baseline == "june") month == 6 else complete_season) |>
      group_by(county_fips) |>
      mutate(
        across(c(total_norm, inpatient_norm, outpatient_norm, inpatient_all_cause),
               ~ standardize_epi(.x, complete_season),
               .names = "{.col}_standard"),
        across(c(cdc_flu_a_wastewater, wwscan_flu_a_gc_g_dry_weight),
               ~ standardize_epi(.x, ww_in_baseline),
               .names = "{.col}_standard")
      ) |>
      ungroup() |>
      as_tsibble(key = county_fips, index = year_week)
    
    standardized_results[[run_id]] <- flu_series_standard   # [C9] keep every run in memory
    
    saveRDS(flu_series_standard,
            file = file.path(out_dir_std, paste0("county_flu_wastewater_standard_", run_id, ".RDS")))
    write_csv(as_tibble(flu_series_standard),
              file.path(out_dir_std, paste0("county_flu_wastewater_standard_", run_id, ".csv")), na = "")
    
    # Toy counties: saved separately
    flu_series_standard_toy <- flu_series_standard |> filter(is_toy)
    saveRDS(flu_series_standard_toy,
            file = file.path(out_dir_std, paste0("toy_counties_flu_wastewater_standard_", run_id, ".RDS")))
    write_csv(as_tibble(flu_series_standard_toy),
              file.path(out_dir_std, paste0("toy_counties_flu_wastewater_standard_", run_id, ".csv")), na = "")
    
    # Long tables for plotting
    base_cols <- flu_series_standard |>
      as_tibble() |>
      mutate(county_label = if_else(is_toy, paste0(county_fips, " [toy]"), county_fips))
    
    # normalized (pre-standardization) series
    norm_long <- base_cols |>
      select(county_fips, county_label, is_toy, year_week_dt, season, all_of(names(series_labels))) |>
      pivot_longer(all_of(names(series_labels)), names_to = "series", values_to = "value") |>
      mutate(series = factor(series_labels[series], levels = series_labels))
    
    # standardized series
    std_long <- base_cols |>
      select(county_fips, county_label, is_toy, year_week_dt, season, ends_with("_standard")) |>
      pivot_longer(ends_with("_standard"), names_to = "series", values_to = "value") |>
      mutate(series = factor(series_labels[str_remove(series, "_standard$")], levels = series_labels))
    
    # original vs standardized, per series
    orig_vs_std_long <- bind_rows(
      norm_long |> mutate(type = "Original"),
      std_long  |> mutate(type = "Standardized")
    )
    
    # All counties (toy counties are labeled "[toy]" in facet strips)
    # [ALL-COUNTY PLOTS OFF] all counties; uncomment to save
    # make_all_plots(fig_dir, paste0("chc_", run_id), norm_long, std_long, orig_vs_std_long,
    #                ncol = 2, nrow = 3, width = 12, height = 14, label = run_label)
    # [ALL-COUNTY PLOTS OFF] all counties, one season per page; uncomment to save
    # make_all_plots(fig_dir, paste0("chc_", run_id), norm_long, std_long, orig_vs_std_long,
    #                ncol = 2, nrow = 3, width = 12, height = 14, by_season = TRUE,
    #                label = run_label)
    
    # Toy counties only, saved to Figures/toy_counties/<method>/
    toy_method_dir <- file.path(toy_fig_dir, run_id)
    dir.create(toy_method_dir, showWarnings = FALSE, recursive = TRUE)
    
    make_all_plots(toy_method_dir, paste0("toy_", run_id),
                   filter(norm_long, is_toy),
                   filter(std_long, is_toy),
                   filter(orig_vs_std_long, is_toy),
                   ncol = 2, nrow = 3, width = 11, height = 11,
                   label = run_label)
    
    # Same plot set with one season per page
    make_all_plots(toy_method_dir, paste0("toy_", run_id),
                   filter(norm_long, is_toy),
                   filter(std_long, is_toy),
                   filter(orig_vs_std_long, is_toy),
                   ncol = 2, nrow = 3, width = 11, height = 11, by_season = TRUE,
                   label = run_label)
  }
}



# Faceted plots by Urbanization -------------------------------------------
NCHS_classifications <- read_csv("2023 NCHS classifications.csv") |>
  rename(county_fips = Location) |>
  mutate(county_fips = str_pad(as.character(county_fips), 5, pad = "0"),
         `2023 Code` = as.factor(`2023 Code`))

# [ALL-COUNTY PLOTS OFF] NCHS plots of all counties; uncomment to save
# [C4][C9] std_long exists per run inside the loop above; after the loop it holds the
#      last run (season_allcause_months). Move this block into the inner loop, and add
#      run_id to the file names, to plot every run.
# std_long_urb <- std_long |>
#   filter(series %in% c("Total", "Inpatient", "Outpatient", "CDC wastewater", "WWScan wastewater")) |>
#   left_join(NCHS_classifications |> select(county_fips, `2023 Code`), by = "county_fips")

# nchs_codes <- sort(unique(std_long_urb$`2023 Code`))

# nchs_plots <- map(nchs_codes, function(code) {
#   std_long_urb |>
#     filter(`2023 Code` == code) |>
#     make_pages(paste("NCHS", code, "- standardized flu and wastewater"), "series", series_colors,
#                ncol = 2, nrow = 3, y_lab = "Standardized value")
# }) |>
#   list_flatten()

# save_pages(nchs_plots, file.path(fig_dir, "chc_flu_clinical_and_wastewater_standardized_by_nchs_code.pdf"),
#            width = 14, height = 11)

# # One season per page, within each NCHS code
# nchs_plots_season <- map(nchs_codes, function(code) {
#   std_long_urb |>
#     filter(`2023 Code` == code) |>
#     make_pages_by_season(paste("NCHS", code, "- standardized flu and wastewater"),
#                          "series", series_colors,
#                          ncol = 2, nrow = 3, y_lab = "Standardized value")
# }) |>
#   list_flatten()

# save_pages(nchs_plots_season,
#            file.path(fig_dir, "chc_flu_clinical_and_wastewater_standardized_by_nchs_code_by_season.pdf"),
#            width = 14, height = 11)