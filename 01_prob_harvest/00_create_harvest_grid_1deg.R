####################################################################'
##
## Create harvest grid (1 degree)
## - based on formmi processing in 03_freq-vs-int script 
##
####################################################################'

.libPaths(c("/projappl/project_2008416/project_rpackages_4.3", .libPaths()))
libpath <- .libPaths()[1]

library(tidyverse)
library(sf)
library(viridis)
library(patchwork)
library(ggcorrplot, lib = libpath)
library(plotly)
library(viridis)

setwd("/scratch/project_2008416/lpjg_harvest")

min_n_plots <- 0 # how many obs needed to keep grid cell
min_n_harvest <- 0 # how many harvest obs needed to keep grid cell
thold_mm_sizediff <- 50

# Read and set stuff ------------------------------------------------------

# Read files

data_annual <- readRDS("./data/processed/data_annual_inclNIR_07-11-24.rds")
census_stats_final <- readRDS("./data/processed/census_stats_final_inclNIR_07-11-24.rds")

# data_annual <- readRDS(paste0(data_dir,
#                                  "ForMMI_processed_files/",
#                                  "data_annual_24-05-24_RFready.rds")) 
# census_stats_final <- readRDS(paste0(data_dir,
#                               "ForMMI_processed_files/",
#                               "census_stats_final_24-05-24_RFready.rds"))

#colors
div_colors <- c("#d7191c",  "#fdae61",  "#ffffbf", "#abdda4","#2b83ba")

# Czechia
data_annual <- data_annual %>%
  mutate(country = ifelse(country == "Czech Republic", "Czechia", country))

census_stats_final <- census_stats_final %>%
  mutate(country = ifelse(country == "Czech Republic", "Czechia", country))

# order countries based on latitude
country_order <- census_stats_final %>%
  group_by(country) %>%
  summarize(mean_lat = mean(latitude),
            mean_lon = mean(longitude),
            max_lat = max(latitude),
            max_lon = max(longitude)) %>% 
  mutate(country = as.character(country)) %>%
  arrange(desc(max_lat)) %>%
  pull(country)

census_stats_final <- census_stats_final %>%
  mutate(country = factor(country, levels = country_order))

# Process data to grid ----------------------------------------------------

# exclude data sets
exclude_db <- c("FUN.Fin", "NFL.Bel")

exclude_db %in% census_stats_final$db_country

table(census_stats_final$db_country)

# Definitions

fl_date <-format(Sys.Date(), "%d-%m-%y")

# Redefine species classes
sp_class_levels <- c("PlantationSp", "Picea", "Pinus", "FagusQuercus", "OtherConifer",
                     "OtherBroadleaved")

census_stats_final <- census_stats_final %>%
  mutate(conifer_broadleaved = ifelse(conifer, "Conifer", "Broadleaved"),
         species_classes = factor(species_classes, levels = sp_class_levels))


# calc again with country added as grouping factor

harvest_grid_annual <- data_annual %>%
  mutate(lat = round(latitude),
         lon = round(longitude)) %>%
  group_by(lat, lon, country) %>%
  summarize(n_plots_annual = n(),
            n_obs = n_distinct(tmt.plot.id),
            harvest_pros_noWeight = sum(harvest_any)/n_plots_annual,
            harvest_pros = sum(harvest_any * forest_area_rep)/sum(forest_area_rep)
  ) %>%
  filter(n_obs >= min_n_plots)

harvest_grid_census <- census_stats_final %>%
  mutate(lat = round(latitude),
         lon = round(longitude),
         harvest_percent_ba_partial = ifelse(harvest_percent_ba == 1, NA, harvest_percent_ba),
         harvest_percent_stems_partial = ifelse(harvest_percent_stems == 1, NA, harvest_percent_stems),
         year0 = floor(census.date0),
         year1 = floor(census.date),
         harvest_intensity_class = cut(harvest_percent_ba, 
                                       breaks=c(0, 0.25, 0.5, 0.75, 1),
                                       labels=c("0_25", "25_50", "50_75", "75_100")),
         harvest_size_target = case_when(
           (d_mean_nha.HARVEST - d_mean_nha.NONHARVEST) < -thold_mm_sizediff ~ "below",
           (d_mean_nha.HARVEST - d_mean_nha.NONHARVEST) > thold_mm_sizediff ~ "above",
           harvest_percent_ba == 1 ~ NA_character_,
           TRUE ~ "uniform"
         ),
         forest_area_weights = rep_area_weights) %>%
  group_by(lat, lon, country) %>%
  dplyr::summarize(n_plots = n(),
                   n_harvest = sum(harvest_any),
                   n_countries = n_distinct(country),
                   
                   harvest_percent_ba_sd_noWeight = sd(harvest_percent_ba * 100, na.rm=TRUE),
                   harvest_percent_ba_SEM_noWeight = harvest_percent_ba_sd_noWeight/sqrt(n_plots),
                   harvest_percent_ba_mean_noWeight = mean(harvest_percent_ba * 100, na.rm=TRUE),
                   harvest_p_0_25_noWeight = sum(harvest_intensity_class == "0_25", na.rm=TRUE)/n_harvest,
                   harvest_p_25_50_noWeight = sum(harvest_intensity_class == "25_50", na.rm=TRUE)/n_harvest,
                   harvest_p_50_75_noWeight = sum(harvest_intensity_class == "50_75", na.rm=TRUE)/n_harvest,
                   harvest_p_75_100_noWeight = sum(harvest_intensity_class == "75_100", na.rm=TRUE)/n_harvest,
                   harvest_p_100_noWeight = sum(harvest_percent_ba == 1, na.rm=TRUE)/n_harvest,
                   ba0_mean_noWeight = mean(ba0_m2),
                   ba0_max_noWeight = max(ba0_m2),
                   ba0_q90 = quantile(ba0_m2, probs = 0.9),
                   ba_harvest_mean_noWeight = mean(ba_total.HARVEST, na.rm=TRUE),
                   d0_mean_noWeight = mean(d0_cm),
                   d_harvest_mean_noWeight = mean(d_mean_ht.HARVEST, na.rm=TRUE),
                   d_diff_mean_noWeight = mean(harvest_size_diff, na.rm=TRUE),
                   stems_perc_HARVEST_noWeight = sum(n_stems_ha.HARVEST/ census_interval, na.rm = TRUE) / sum(n_stems_ha0),
                   ba_perc_HARVEST_noWeight = sum(ba_total.HARVEST / census_interval, na.rm=TRUE) / sum(ba_total0),
                   harvest_above_p_noWeight = sum(harvest_size_target == "above", na.rm=TRUE)/sum(harvest_percent_ba < 1, na.rm=TRUE),
                   harvest_below_p_noWeight = sum(harvest_size_target == "below", na.rm=TRUE)/sum(harvest_percent_ba < 1, na.rm=TRUE),
                   
                   
                   harvest_percent_ba_var = ifelse(n_harvest > 1,
                                                   Hmisc::wtd.var(harvest_percent_ba * 100, weights = forest_area_weights, normwt=TRUE, na.rm=TRUE),
                                                   NA),
                   harvest_percent_ba_sd = sqrt(harvest_percent_ba_var),
                   harvest_percent_ba_SEM = harvest_percent_ba_var/n_harvest, # following https://stats.stackexchange.com/a/615418
                   harvest_percent_ba_mean = Hmisc::wtd.mean(harvest_percent_ba * 100, weights = forest_area_weights, na.rm=TRUE),
                   intensity_ba_partial = Hmisc::wtd.mean(harvest_percent_ba_partial * 100, weights = forest_area_weights, na.rm=TRUE),
                   intensity_stems_partial = Hmisc::wtd.mean(harvest_percent_stems_partial, weights = forest_area_weights, na.rm=TRUE),
                   
                   harvest_p_0_25 = sum((harvest_intensity_class == "0_25") *forest_area_weights, na.rm=TRUE)/sum(harvest_any * forest_area_weights),
                   harvest_p_25_50 = sum((harvest_intensity_class == "25_50") *forest_area_weights, na.rm=TRUE)/sum(harvest_any * forest_area_weights),
                   harvest_p_50_75 = sum((harvest_intensity_class == "50_75") *forest_area_weights, na.rm=TRUE)/sum(harvest_any * forest_area_weights),
                   harvest_p_75_100 = sum((harvest_intensity_class == "75_100") *forest_area_weights, na.rm=TRUE)/sum(harvest_any * forest_area_weights),
                   harvest_p_100 = sum((harvest_percent_ba == 1) *forest_area_weights, na.rm=TRUE)/sum(harvest_any * forest_area_weights),
                   ba0_mean = Hmisc::wtd.mean(ba0_m2, weights = forest_area_weights),
                   ba0_max = max(ba0_m2),
                   ba0_q90 = Hmisc::wtd.quantile(ba0_m2, probs = 0.9, weights = forest_area_weights, normwt = TRUE),
                   ba_harvest_mean = Hmisc::wtd.mean(ba_total.HARVEST, na.rm=TRUE, weights = forest_area_weights),
                   d0_mean = Hmisc::wtd.mean(d0_cm, weights = forest_area_weights),
                   d_harvest_mean = Hmisc::wtd.mean(d_mean_ht.HARVEST, na.rm=TRUE, weights = forest_area_weights),
                   d_diff_mean = Hmisc::wtd.mean(harvest_size_diff, na.rm=TRUE, weights = forest_area_weights),
                   stems_perc_HARVEST = sum((n_stems_ha.HARVEST*forest_area_weights)/ census_interval, na.rm = TRUE) / sum(n_stems_ha0*forest_area_weights),
                   ba_perc_HARVEST = sum((ba_total.HARVEST*forest_area_weights) / census_interval, na.rm=TRUE) / sum(ba_total0*forest_area_weights),
                   harvest_above_p = sum( (harvest_size_target == "above") * forest_area_weights, na.rm=TRUE) / sum((harvest_percent_ba < 1) * forest_area_weights, na.rm=TRUE),
                   harvest_below_p = sum( (harvest_size_target == "below") * forest_area_weights, na.rm=TRUE) / sum((harvest_percent_ba < 1) * forest_area_weights, na.rm=TRUE)
  ) %>%
  filter(n_plots >= min_n_plots)


harvest_grid_data <- harvest_grid_annual %>%
  left_join(harvest_grid_census)

summary(harvest_grid_data$n_plots)


## Set harvest variables to NA when less than min_n_harvest harvest observations
colnames_harvest <- c("harvest_percent_ba_mean", "intensity_ba_partial",
                      "intensity_stems_partial", "ba_harvest_mean",
                      "d_harvest_mean", "d_diff_mean")

idx_few_harvest <- harvest_grid_data$n_harvest < min_n_harvest
summary(idx_few_harvest)
colnames_harvest <- c("harvest_percent_ba_mean", "ba_harvest_mean",
                      "d_harvest_mean", "d_diff_mean")
harvest_grid_data[idx_few_harvest, colnames_harvest] <- NA

harvest_grid_data

ggplot(harvest_grid_data %>% filter(n_plots >= 20), 
       aes(harvest_percent_ba_mean, harvest_pros)) +
  geom_point()

# # maps
# # vars_4clustering <- c("harvest_percent_ba_mean",
# #                       "harvest_pros",
# #                       "ba_perc_HARVEST",
# #                       "harvest_p_0_25",
# #                       "harvest_above_p",
# #                       "harvest_below_p",
# #                       "ba0_q90"
# # )
# 
# pdf(paste0("./outputs_lpjg2harvest/maps_of_cluster_variables_", fl_date, ".pdf"))
# harvest_grid_data %>%
#   ggplot(aes(lon, lat, col = harvest_percent_ba_mean)) +
#   geom_point(size = 3) +
#   scale_color_viridis_c(direction = -1) +
#   coord_fixed() +
#   theme(legend.position = "bottom")
# 
# harvest_grid_data %>%
#   ggplot(aes(lon, lat, col = harvest_pros)) +
#   geom_point(size = 3) +
#   scale_color_viridis_c(direction = -1) +
#   coord_fixed() +
#   theme(legend.position = "bottom")
# 
# harvest_grid_data %>%
#   ggplot(aes(lon, lat, col = ba_perc_HARVEST)) +
#   geom_point(size = 3) +
#   scale_color_viridis_c(direction = -1) +
#   coord_fixed() +
#   theme(legend.position = "bottom")
# 
# harvest_grid_data %>%
#   ggplot(aes(lon, lat, col = harvest_p_0_25)) +
#   geom_point(size = 3) +
#   scale_color_viridis_c(direction = -1) +
#   coord_fixed() +
#   theme(legend.position = "bottom")
# 
# harvest_grid_data %>%
#   ggplot(aes(lon, lat, col = harvest_above_p)) +
#   geom_point(size = 3) +
#   scale_color_viridis_c(direction = -1) +
#   coord_fixed() +
#   theme(legend.position = "bottom")
# 
# harvest_grid_data %>%
#   ggplot(aes(lon, lat, col = harvest_below_p)) +
#   geom_point(size = 3) +
#   scale_color_viridis_c(direction = -1) +
#   coord_fixed() +
#   theme(legend.position = "bottom")
# 
# harvest_grid_data %>%
#   ggplot(aes(lon, lat, col = ba0_q90)) +
#   geom_point(size = 3) +
#   scale_color_viridis_c(direction = -1) +
#   coord_fixed() +
#   theme(legend.position = "bottom")
# 
# dev.off()

# write file
saveRDS(harvest_grid_data, file = paste0("./data/processed/harvest_1deg_grid_data_", fl_date,".rds") )

