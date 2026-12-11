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
               ggforce,
               mgcv,
               st,
               sf)

# Import NWSS Wastewater Data ---------------------------------------------


CDC_Wastewater_Data_for_Influenza_A_20260910_clean <- readRDS("CDC_Wastewater_Data_for_Influenza_A_20260910_clean.RDS")

# Import CHC data for comparison ------------------------------------------
county_flu_ac_season_norm <- readRDS(file = "~/Library/CloudStorage/GoogleDrive-nd672@georgetown.edu/My Drive/Lab Files/GNAR_FLU/Data/Flu/county_flu_ac_season_norm.RDS")|> mutate(year_week=yearweek(year_week_dt))

#detect entries with multiple county FIPS codes
CDC_Wastewater_Data_for_Influenza_A_20260910_clean |> summarise(across(county_fips, ~
                                                                         sum(str_detect(unique(
                                                                           .
                                                                         ), ","))))
#separate multiple fips rows 
CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi <- CDC_Wastewater_Data_for_Influenza_A_20260910_clean |> separate_rows(county_fips, sep =
                                                                                                                                  ",") |> mutate(county_fips = str_trim(county_fips))
# common counties
common_FIPS <- intersect(
  CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi$county_fips,
  county_flu_ac_season_norm$county_fips
)
#Make year_weeks from sample collection dates
CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw <- CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi |> mutate(year_week=yearweek(sample_collect_date))


# Check missingness in population normalized concentration variable -------
CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw|> group_by(county_fips)|>  summarise(n_na=sum(is.na(pcr_target_flowpop_lin))) |> print(n=Inf)


# Drop sites serving fewer than 10,000 ------------------------------------
CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_dropped<- CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw |> group_by(site) |> filter(as.numeric(population_served)>=5000)
n_drop_nwss_site <-  n_distinct(CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw$site) - n_distinct(CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_10k$site)
n_drop_nwss_county <- n_distinct(CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw$county_fips) - n_distinct(CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_10k$county_fips)
# Aggregate to weekly scale -----------------------------------------------
CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate<- CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_dropped |> group_by(county_fips, year_week) |> summarise(pcr_target_flowpop_lin_sum=sum(pcr_target_flowpop_lin,na.rm=F), .groups = "drop")

# Make tsibble object -----------------------------------------------------
CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts <- tsibble(CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate, key=county_fips, index = year_week)

# Check duplicates gaps in aggregated series -----------------------------------------
# duplicates(CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts)
CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_gaps_plot<- CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts|> count_gaps(.full = FALSE)|> filter(.n>5) |> ggplot(aes(x=county_fips, colour=county_fips))+
  geom_linerange(aes(ymin = .from, ymax = .to)) +
  geom_point(aes(y = .from)) +
  geom_point(aes(y = .to)) +
  coord_flip() +
  theme(legend.position = "bottom")
ggplotly(CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_gaps_plot)
ggsave(CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_gaps_plot, file="Figures/CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_gaps_plot.pdf")

# Drop counties with inadequate data --------------------------------------

counties_keep_NWSS <- CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts |> fill_gaps()|>
  as_tibble() |>
  mutate(
    date = as.Date(year_week),
    month = lubridate::month(date), 
    season = ifelse(
      lubridate::month(date) >= 7,
      paste0(lubridate::year(date), "-", lubridate::year(date) + 1),
      paste0(lubridate::year(date) - 1, "-", lubridate::year(date))
    )
  ) |>
  group_by(county_fips) |>
  summarise(
    n_total = n(),
    n_non_missing = sum(!is.na(pcr_target_flowpop_lin_sum)),
    prop_non_missing = n_non_missing / n_total,
    n_summer = sum(!is.na(pcr_target_flowpop_lin_sum) & month %in% 6:9),
    n_seasons = n_distinct(season),
    .groups = "drop"
  ) |>
  filter(
    n_non_missing > 20,
    prop_non_missing > 0.75,
    n_summer > 0,
    n_seasons > 1
  ) |>
  pull(county_fips)
n_dropped_nwss <- n_distinct(CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts$county_fips)-n_distinct(counties_keep_NWSS)

# Sites by county chloropleth ---------------------------------------------
US_county_shape<- st_read("Shapefiles/cb_2020_us_county_5m/cb_2020_us_county_5m.shp")
sites_by_county <- CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_dropped |>
  group_by(county_fips) |>
  summarise(n_sites = n_distinct(site), .groups = "drop") |>
  mutate(GEOID = sprintf("%05s", as.character(county_fips)))

US_county_shape_sites <- US_county_shape |>
  mutate(GEOID = as.character(GEOID)) |>
  left_join(sites_by_county, by = "GEOID")

c<- ggplot(US_county_shape_sites) +
  geom_sf(aes(fill = n_sites), color = NA) +
  scale_fill_viridis_c(
    option = "plasma",
    na.value = "grey90",
    name = "Number of sites"
  ) +
  labs(
    title = "Wastewater Sites per County (Population Served >= 5,000)",
    caption = "Grey counties have no sites in the filtered data"
  ) +
  theme_void()
ggsave(c, file="")


# Linear and Spline/GAM Interpolation -----------------------------------------------------------
CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated <- CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts |> filter(county_fips %in% counties_keep_NWSS) |> fill_gaps(.full = FALSE)|>  group_by_key()|> mutate(pcr_target_flowpop_lin_sum_linear_interpolated=pmax(0,na_interpolation(pcr_target_flowpop_lin_sum, option = "linear")),pcr_target_flowpop_lin_sum_spline_interpolated=pmax(0,na_interpolation(pcr_target_flowpop_lin_sum, option = "spline")))
saveRDS(CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated, file="~/Library/CloudStorage/GoogleDrive-nd672@georgetown.edu/My Drive/Lab Files/FluWW/Imputed_Time_Series/CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated.RDS")
#Plot missingness comparisons by county

plot_data_NWSS <- CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated |>
  as_tibble() |>
  select(year_week, county_fips, 
         original = pcr_target_flowpop_lin_sum,
         spline_imputed = pcr_target_flowpop_lin_sum_spline_interpolated,
         linear_imputed=pcr_target_flowpop_lin_sum_linear_interpolated) |>
  pivot_longer(cols = c(original, spline_imputed, linear_imputed), names_to = "type", values_to = "value")


# Settings: 2 columns, N rows per page 
n_cols <- 2
n_rows <- 4  # counties per page = n_cols * n_rows = 8


n_counties <- n_distinct(plot_data_NWSS$county_fips)
n_pages <- ceiling(n_counties / (n_cols * n_rows))

# Build the paginated plot template
p <- ggplot(plot_data_NWSS, aes(x = year_week, y = value, color = type)) +
  geom_line(linewidth = 0.8) +
  facet_wrap_paginate(~county_fips, scales = "free_y",
                      ncol = n_cols, nrow = n_rows, page = 1) +
  labs(title = "NWSS Influenza A: Original vs Interpolated Data by County",
       x = "Year-Week", y = "Influenza A (flow-population normalized PCR concentration) Weekly sum",
       color = "Data Type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Save all pages into a single multi-page PDF
pdf("Figures/nwss_influenza_spline_interpolations_by_county.pdf", width = 12, height = 10)
for (i in seq_len(n_pages)) {
  print(p + facet_wrap_paginate(~county_fips, scales = "free_y",
                                ncol = n_cols, nrow = n_rows, page = i))
}
dev.off()


# Standardization ---------------------------------------------------------

# CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated_standard <- CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated |> group_by_key()|> mutate(pcr_target_flowpop_lin_sum_interpolated_scaled = 
#                              scale(pcr_target_flowpop_lin_sum_interpolated)[, 1]) |> ungroup()
CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated_standard <- CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated |> 
  mutate(month = month(year_week)) |>
  group_by(county_fips) |>
  mutate(
    summer_mean = mean(pcr_target_flowpop_lin_sum_linear_interpolated[month %in% 6], na.rm = TRUE),
    county_sd = sd(pcr_target_flowpop_lin_sum_linear_interpolated, na.rm = TRUE),
    pcr_target_flowpop_lin_sum_interpolated_scaled = 
      (pcr_target_flowpop_lin_sum_linear_interpolated - summer_mean) / county_sd
  ) |>
  ungroup()
saveRDS(CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated_standard, file="~/Library/CloudStorage/GoogleDrive-nd672@georgetown.edu/My Drive/Lab Files/FluWW/Standardized_Time_Series/CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated_standard.RDS")
# Plot standardized data --------------------------------------------------
plot_data_scaled_NWSS <- CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated_standard |>
  as_tibble() |>
  select(year_week, county_fips, 
         scaled = pcr_target_flowpop_lin_sum_interpolated_scaled) |>
  pivot_longer(cols = c(scaled), 
               names_to = "type", 
               values_to = "value")

# Get unique counties for pagination
counties <- unique(plot_data_scaled_NWSS$county_fips)
counties_per_page <- 6  # 3 rows x 2 columns
n_pages <- ceiling(length(counties) / counties_per_page)

# Create paginated plots
pdf("Figures/nwss_influenza_spline_standardized_by_county.pdf", width = 12, height = 14)

for (page in 1:n_pages) {
  # Subset counties for this page
  start_idx <- (page - 1) * counties_per_page + 1
  end_idx <- min(page * counties_per_page, length(counties))
  counties_page <- counties[start_idx:end_idx]
  
  # Create plot for this page
  p <- plot_data_scaled_NWSS |>
    filter(county_fips %in% counties_page) |>
    ggplot(aes(x = year_week, y = value, color = type)) +
    geom_line() +
    facet_wrap(~county_fips, scales = "free_y", ncol = 2) +
    labs(title = paste("NWSS Influenza A in WW: Scaled by County (Page", page, "of", n_pages, ")"),
         x = "Year-Week",
         y = "Value",
         color = "Type") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "bottom")
  
  print(p)
}

dev.off()


# Faceted plots by Urbanization -------------------------------------------



#Urbanization data
NCHS_classifications <- read_csv("2023 NCHS classifications.csv")
NCHS_classifications$`2023 Code` <-  as.factor(NCHS_classifications$`2023 Code`)

NCHS_classifications_common_fips <- NCHS_classifications |> filter(Location %in% common_FIPS)|> rename(county_fips=Location)

#Join NCHS level to standardized series
CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated_standard_urb <- inner_join(CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated_standard,NCHS_classifications_common_fips, by="county_fips")

# Prepare data for plotting: standardized series grouped by NCHS code
plot_data_nchs_nwss <- CDC_Wastewater_Data_for_Influenza_A_20260910_clean_multi_yw_aggregate_ts_interpolated_standard_urb |>
  as_tibble() |>
  select(year_week, county_fips, `2023 Code`,
         value = pcr_target_flowpop_lin_sum_interpolated_scaled)

# Get unique NCHS codes and sort them
nchs_codes <- unique(plot_data_nchs_nwss$`2023 Code`) |> sort()

# Create paginated plots grouped by NCHS code
pdf("Figures/nwss_influenza_standardized_by_nchs_code.pdf", width = 14, height = 11)

for (nchs_code in nchs_codes) {
  # Filter data for this NCHS code
  data_nchs <- plot_data_nchs_nwss |>
    filter(`2023 Code` == nchs_code)
  
  # Get counties for this NCHS code
  counties_nchs <- unique(data_nchs$county_fips)
  n_counties <- length(counties_nchs)
  counties_per_page <- 6  # 3 rows x 2 columns
  n_pages <- ceiling(n_counties / counties_per_page)
  
  # Create plots for each page within this NCHS code
  for (page in 1:n_pages) {
    start_idx <- (page - 1) * counties_per_page + 1
    end_idx <- min(page * counties_per_page, n_counties)
    counties_page <- counties_nchs[start_idx:end_idx]
    
    # Create plot
    p <- data_nchs |>
      filter(county_fips %in% counties_page) |>
      ggplot(aes(x = year_week, y = value)) +
      geom_line(color = "steelblue") +
      facet_wrap(~county_fips, scales = "free_y", ncol = 2) +
      labs(title = paste(nchs_code, "- Standardized Influenza A (Page", page, "of", n_pages, ")"),
           x = "Year-Week",
           y = "Standardized Value") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            plot.title = element_text(size = 12, face = "bold"))
    
    print(p)
  }
}

dev.off()

