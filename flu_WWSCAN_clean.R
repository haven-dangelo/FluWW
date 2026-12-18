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
               ggforce)
wwscan_flu_city_agg_with_county_info <- readr::read_csv(
  "wwscan_flu_city_agg_with_county_info.csv",
  col_types = cols(
    collection_date = col_date(format = "%m/%d/%Y"),
    FIPS = col_character()
  ),
  col_select = c(
    "collection_date",
    "Influenza_A_gc_g_dry_weight_pop_wt",
    "lat",
    "lon",
    "FIPS"
  )
)

# Import site-level data and filter for detection -------------------------
wwscan_data_descriptor_SDR_2024_Update<- readr::read_csv("wwscan_data_descriptor_SDR_2024_Update.csv")
WWSCAN_AllPlants_SDR_2025 <- readr::read_csv("wwscan_data_descriptor_SDR_2024_Update.csv")

# stack/merge site-level datasets -----------------------------------------
id_cols <- c("Site_Name", "City", "State", "State_Abbr", "Plant",
             "Population_Served", "Year", "Month", "Day")

keep_flu_a <- function(df) {
  names(df) <- names(df) %>%
    str_trim() %>%
    str_replace_all("\\s+", "_") %>%                     # "BCoV Recovery LCI" -> "BCoV_Recovery_LCI"
    str_replace_all("dry_weigh(?!t)", "dry_weight")
  df %>% select(all_of(id_cols),
                matches("^BCoV_Recovery"),               # recovery control
                matches("^PMMoV_"),                      # fecal-strength normalizer
                matches("^(Influenza_A|InfA_H\\d)_"))
}
wwscan_data_descriptor_SDR_2024_Update <- keep_flu_a(wwscan_data_descriptor_SDR_2024_Update)
WWSCAN_AllPlants_SDR_2025<- keep_flu_a(WWSCAN_AllPlants_SDR_2025)
WWSCAN_AllPlants_SDR_24_25 <- bind_rows(`2024`=wwscan_data_descriptor_SDR_2024_Update, `2025`=WWSCAN_AllPlants_SDR_2025, .id="source")
# Remove duplicates
WWSCAN_AllPlants_SDR_24_25 <- WWSCAN_AllPlants_SDR_24_25 %>%
  distinct(across(-source), .keep_all = TRUE) %>%
  distinct(Site_Name, Plant, Year, Month, Day, .keep_all = TRUE) %>%
  mutate(Date = as.Date(paste(Year, Month, Day, sep = "-"))) %>%
  arrange(Site_Name, Date)


# Import CHC data for comparison ------------------------------------------
county_flu_ac_season_norm <- readRDS(file = "~/Library/CloudStorage/GoogleDrive-nd672@georgetown.edu/My Drive/Lab Files/GNAR_FLU/Data/Flu/county_flu_ac_season_norm.RDS")|> mutate(year_week=yearweek(year_week_dt))


# common counties
common_FIPS <- intersect(
  wwscan_flu_city_agg_with_county_info$FIPS,
  county_flu_ac_season_norm$county_fips
)
NCHS_classifications <- read_csv("2023 NCHS classifications.csv")
NCHS_classifications$`2023 Code` <-  as.factor(NCHS_classifications$`2023 Code`)
NCHS_classifications_common_fips <- NCHS_classifications |> filter(Location %in% common_FIPS) |> rename(county_fips=Location)

wwscan_flu_city_agg_with_county_info_clean<-wwscan_flu_city_agg_with_county_info |> 
  mutate(across(where(is.numeric), ~ ifelse(is.nan(.), NA, .)))
#compute year_week for wastewater data to match flu data
wwscan_flu_city_agg_with_county_info_clean_yw <- wwscan_flu_city_agg_with_county_info_clean |> mutate(year_week =
                                                                                                        yearweek(collection_date, week_start = 1)) |> rename(county_fips = FIPS) |>relocate(year_week, .after =
                                                                                                                                                                              collection_date)




#keep only common counties
wwscan_flu_city_agg_with_county_info_clean_yw_common <- wwscan_flu_city_agg_with_county_info_clean_yw |> filter(county_fips %in% common_FIPS)
county_flu_ac_season_norm_common <- county_flu_ac_season_norm |> filter(county_fips %in% common_FIPS)

# Make tsibbles
#Aggregate to weekly to avoid duplicates
wwscan_flu_city_agg_with_county_info_clean_yw_common_aggregate <- wwscan_flu_city_agg_with_county_info_clean_yw_common |>
  group_by(year_week, county_fips) |>
  summarise(
    Influenza_A_gc_g_dry_weight_pop_wt_sum = sum(Influenza_A_gc_g_dry_weight_pop_wt, na.rm = F),
    lat = first(lat),
    lon = first(lon),
    collection_date = first(collection_date),
    .groups = "drop"
  ) |>
  as_tsibble(index = year_week, key = county_fips)


wwscan_flu_city_agg_with_county_info_clean_ts <- tsibble(wwscan_flu_city_agg_with_county_info_clean_yw_common_aggregate, key=county_fips, index=year_week)

# Interpolation ----------------------------------------------------------


#check implicit gaps before interpolation
wwscan_flu_city_agg_with_county_info_clean_ts_gaps_plot <- wwscan_flu_city_agg_with_county_info_clean_ts |> count_gaps() |>  arrange(county_fips)|> ggplot(aes(x=county_fips, colour=county_fips))+
  geom_linerange(aes(ymin = .from, ymax = .to)) +
  geom_point(aes(y = .from)) +
  geom_point(aes(y = .to)) +
  coord_flip() +
  theme(legend.position = "bottom")
ggplotly(wwscan_flu_city_agg_with_county_info_clean_ts_gaps_plot)
ggsave(wwscan_flu_city_agg_with_county_info_clean_ts_gaps_plot, file="Figures/wwscan_gaps_plot.pdf")
# #Remove counties with inadequate data/avoid excessive interpolation
# # Limit missing imputation to epidemic period based on growth rates
# g_thresh <- 0.1   # growth threshold, in SDs per week (on the smoothed z-score)
# k        <- 2     # consecutive weeks of growth/decline required to count as "sustained"
# min_obs  <- 15    # minimum observed (non-NA) points within the epidemic window
# 
# # TRUE only for runs of TRUE that last at least k weeks
# in_run <- function(flag, k) {
#   flag[is.na(flag)] <- FALSE
#   r <- rle(flag)
#   r$values <- r$values & r$lengths >= k
#   inverse.rle(r)
# }

# Window = first week of sustained growth through the last week of sustained decline after it
# epi_window <- function(growing, declining) {
#   idx <- seq_along(growing)
#   s <- which(growing)[1]
#   if (is.na(s)) return(rep(FALSE, length(idx)))
#   e <- which(declining & idx > s)
#   if (!length(e)) return(rep(FALSE, length(idx)))
#   idx >= s & idx <= max(e)
# }


counties_to_keep <- wwscan_flu_city_agg_with_county_info_clean_ts |> fill_gaps()|>
  as_tibble() |>
  mutate(month=month(year_week)) |>
  group_by(county_fips)|>
  summarise(
    n_total = n(),
    n_non_missing = sum(!is.na(Influenza_A_gc_g_dry_weight_pop_wt_sum)),
    n_missing=n_total-n_non_missing,
    prop_non_missing = n_non_missing / n_total,
  n_summer = sum(!is.na(Influenza_A_gc_g_dry_weight_pop_wt_sum) & month %in% 6:9),
 #n_seasons = n_distinct(season),
      .groups = "drop"
  ) |>
  filter(n_missing<=10, prop_non_missing>0.5, n_summer>0) |>
  pull(county_fips)
n_dropped_WWSCAN <- n_distinct(wwscan_flu_city_agg_with_county_info_clean_ts$county_fips)-n_distinct(counties_to_keep)






#Linear and Spline interpolation on missing data
wwscan_flu_city_agg_with_county_info_clean_ts_imputed <- wwscan_flu_city_agg_with_county_info_clean_ts |> filter(county_fips %in% counties_to_keep)|> fill_gaps(.full = FALSE)|>  group_by_key()|> mutate(Influenza_A_gc_g_dry_weight_pop_wt_linear_interpolated=pmax(0,na_interpolation(Influenza_A_gc_g_dry_weight_pop_wt_sum, option="linear")),Influenza_A_gc_g_dry_weight_pop_wt_spline_interpolated = pmax(0,na_interpolation(Influenza_A_gc_g_dry_weight_pop_wt_sum, option="spline"))) 
saveRDS(wwscan_flu_city_agg_with_county_info_clean_ts_imputed, file="~/Library/CloudStorage/GoogleDrive-nd672@georgetown.edu/My Drive/Lab Files/FluWW/Imputed_Time_Series/wwscan_flu_city_agg_with_county_info_clean_ts_imputed.RDS")
#plot missingness comparisons by county
# Prepare data for plotting: pivot longer to compare original vs imputed
plot_data_wwscan <- wwscan_flu_city_agg_with_county_info_clean_ts_imputed |>
  as_tibble() |>
  select(year_week, county_fips, 
         original = Influenza_A_gc_g_dry_weight_pop_wt_sum,
         linear_imputed = Influenza_A_gc_g_dry_weight_pop_wt_linear_interpolated,
         spline_imputed = Influenza_A_gc_g_dry_weight_pop_wt_spline_interpolated) |>
  pivot_longer(cols = c(original, linear_imputed, spline_imputed), names_to = "type", values_to = "value")


# Settings: 2 columns, N rows per page 
n_cols <- 2
n_rows <- 4  # counties per page = n_cols * n_rows = 8


n_counties <- n_distinct(plot_data_wwscan$county_fips)
n_pages <- ceiling(n_counties / (n_cols * n_rows))

# Build the paginated plot template
p <- ggplot(plot_data_wwscan, aes(x = year_week, y = value, color = type)) +
  geom_line(linewidth = 0.8) +
  facet_wrap_paginate(~county_fips, scales = "free_y",
                      ncol = n_cols, nrow = n_rows, page = 1) +
  labs(title = "Influenza A: Original vs Interpolated Data by County",
       x = "Year-Week", y = "Influenza A (gc/g dry weight, population weighted)",
       color = "Data Type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Save all pages into a single multi-page PDF
pdf("Figures/wwscan_influenza_spline_interpolations_by_county.pdf", width = 12, height = 10)
for (i in seq_len(n_pages)) {
  print(p + facet_wrap_paginate(~county_fips, scales = "free_y",
                                ncol = n_cols, nrow = n_rows, page = i))
}
dev.off()



# Standardization ---------------------------------------------------------

# wwscan_flu_city_agg_with_county_info_ts_standard <- wwscan_flu_city_agg_with_county_info_clean_ts_imputed |> group_by_key()|> mutate(Influenza_A_gc_g_dry_weight_pop_wt_imputed_scaled = 
#   scale(Influenza_A_gc_g_dry_weight_pop_wt_imputed)[, 1]) |> ungroup()
wwscan_flu_city_agg_with_county_info_ts_standard <- wwscan_flu_city_agg_with_county_info_clean_ts_imputed |> 
  mutate(month = month(year_week)) |>
  group_by(county_fips) |>
  mutate(
    summer_mean = mean(Influenza_A_gc_g_dry_weight_pop_wt_linear_interpolated[month==6], na.rm = TRUE),
    county_sd = sd(Influenza_A_gc_g_dry_weight_pop_wt_linear_interpolated, na.rm = TRUE),
    Influenza_A_gc_g_dry_weight_pop_wt_imputed_scaled = 
      (Influenza_A_gc_g_dry_weight_pop_wt_linear_interpolated - summer_mean) / county_sd
  ) |>
  ungroup()
saveRDS(wwscan_flu_city_agg_with_county_info_ts_standard, file="~/Library/CloudStorage/GoogleDrive-nd672@georgetown.edu/My Drive/Lab Files/FluWW/Standardized_Time_Series/wwscan_flu_city_agg_with_county_info_ts_standard.RDS")
# Plot standardized data --------------------------------------------------
plot_data_scaled_wwscan <- wwscan_flu_city_agg_with_county_info_ts_standard |>
  as_tibble() |>
  select(year_week, county_fips, 
         scaled = Influenza_A_gc_g_dry_weight_pop_wt_imputed_scaled) |>
  pivot_longer(cols = c(scaled), 
               names_to = "type", 
               values_to = "value")

# Get unique counties for pagination
counties <- unique(plot_data_scaled_wwscan$county_fips)
counties_per_page <- 6  # 3 rows x 2 columns
n_pages <- ceiling(length(counties) / counties_per_page)

# Create paginated plots
pdf("Figures/wwscan_influenza_spline_standardized_by_county.pdf", width = 12, height = 14)

for (page in 1:n_pages) {
  # Subset counties for this page
  start_idx <- (page - 1) * counties_per_page + 1
  end_idx <- min(page * counties_per_page, length(counties))
  counties_page <- counties[start_idx:end_idx]
  
  # Create plot for this page
  p <- plot_data_scaled_wwscan |>
    filter(county_fips %in% counties_page) |>
    ggplot(aes(x = year_week, y = value)) +
    geom_line(color = "mediumpurple4") +
    facet_wrap(~county_fips, scales = "free_y", ncol = 2) +
    labs(title = paste("Influenza A in WW: Scaled by County (Page", page, "of", n_pages, ")"),
         x = "Year-Week",
         y = "Standardized value") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "bottom")
  
  print(p)
}

dev.off()


# Faceted standardized plots by Urbanization ------------------------------

#Join NCHS level to standardized series
wwscan_flu_city_agg_with_county_info_ts_standard_urb<- left_join(wwscan_flu_city_agg_with_county_info_ts_standard, NCHS_classifications_common_fips, by="county_fips")

# Prepare data for plotting: standardized series grouped by NCHS code
plot_data_nchs_wwscan <- wwscan_flu_city_agg_with_county_info_ts_standard_urb |>
  as_tibble() |>
  select(year_week, county_fips, `2023 Code`,
         value = Influenza_A_gc_g_dry_weight_pop_wt_imputed_scaled)

# Get unique NCHS codes and sort them
nchs_codes <- unique(plot_data_nchs_wwscan$`2023 Code`) |> sort()

# Create paginated plots grouped by NCHS code
pdf("Figures/wwscan_influenza_spline_standardized_by_nchs_code.pdf", width = 14, height = 11)

for (nchs_code in nchs_codes) {
  # Filter data for this NCHS code
  data_nchs <- plot_data_nchs_wwscan |>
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
      geom_line(color = "mediumpurple4") +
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


