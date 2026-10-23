############################################################################'
##
## Process and analyse harvest results
##
############################################################################'

library(tidyverse)
library(sf)
library(patchwork)
library(units)
library(ggrepel)
library(RColorBrewer)

source("./src/create_grid.R")

load("/scratch/project_2008416/data_and_bits/basemaps_europe.RData", verbose = TRUE)

fl_date <-format(Sys.Date(), "%d-%m-%y")

basemap <- basemap +
  coord_sf(ylim = c(37, 70),
           xlim = c(-11, 34))

proj_lambert_conic <- "+proj=lcc +lat_1=43 +lat_2=62 +lat_0=30 +lon_0=10 +x_0=0 +y_0=0 +ellps=intl +units=m no_defs"

year1 <- 2016 # time window for averaging, start
year2 <- 2020 # time window for averaging, end

filename_avID <- paste0("msFigure_noRegLine_", "av", year1, "to", year2)

outdir <- "./outputs/"

# Read and process --------------------------------------------------------

### Sim. outputs ----
### preparations

read_and_combine <- function(filename, dir_lst) {
  # read and combine similarly named files from several folders
  data_lst <- map(dir_lst, ~read.table(paste0(., filename), header = 1))
  data_lst2 <- map2(data_lst, names(data_lst), function(x, y) {
    x <- cbind(x, harvest_type = rep(y, nrow(x)))
  })
  cnames_lst <- lapply(data_lst2, colnames)
  all_colnames <- Reduce(unique, cnames_lst)
  missing_cols <- map(cnames_lst, ~setdiff(all_colnames, .))
  for(i in 1:length(data_lst2)) {
    if(length(missing_cols[[i]]) > 0) {
      data_lst2[[i]][, missing_cols[[i]] ] <- NA
    }
    data_lst2[[i]] <-  data_lst2[[i]][,all_colnames]
  }
  
  data_df <- do.call(rbind, data_lst2)
}

data_dirs <- c(
  # sim2_satdist = "./simulations/sim2_no_thinning/",
  # sim3_reineke_satdist = "./simulations/sim3_reineke_thinning/",
  sim5_probharv_cc = "../data2zenodo/simulations/sim5_probabilistic_harvest/"
)

data_dirs_all <- c(
  sim2_satdist = "../data2zenodo/simulations/sim2_no_thinning/",
  sim3_reineke_satdist = "../data2zenodo/simulations/sim3_reineke_thinning/",
  sim5_probharv_cc = "../data2zenodo/simulations/sim5_probabilistic_harvest/"
)

### read the outputs

cmass_harv_killed_sts <- read_and_combine("cmass_harv_killed_sts.out", data_dirs)
cmass_forest <- read_and_combine("cmass_forest.out", data_dirs )
# cmass_gridcell <- read_and_combine("cmass_gridcell.out", data_dirs )
# cmass_dist_clearcut_killed <- read_and_combine("cmass_dist_clearcut_killed_sts.out", data_dirs)
cmass_wood_sts <-  read_and_combine("cmass_wood_sts.out", data_dirs)
cmass_dist_barkbeetle_killed <- read_and_combine("cmass_dist_barkbeetle_killed_sts.out", data_dirs)
cmass_dist_wind_killed <- read_and_combine("cmass_dist_wind_killed_sts.out", data_dirs)
# cmass_dist_fire_killed <- read_and_combine("cmass_dist_fire_killed_sts.out", data_dirs)

##################################'

### Original sim. input files ----

gridlist <- read.table("../data2zenodo/other_inputs/gridlist_tmt_wNorIrl_nthold0_gridlistExtent.txt", col.names = c("Lon", "Lat")) 
LC_input <- read.table("../data2zenodo/other_inputs/LC_europe_nat_for_1801_2010_Pucher_noNatural_HildaPlus_gridlistExtent.txt",
                       header = 1) 


LC2010 <- LC_input %>% filter(year == 2010)

### Reported values from SoEF  ----
### (file processing in "00_process_FEdata.R")

year2020_soef2025 <- read_csv("../Harvest_statistics_2020_soef2025.csv")


### Expansion factors ----

# calc C to m3 factors from FE data as growing stock / total biomass C
year2020_soef2025$cmass_to_m3 <- year2020_soef2025$GStock_Total / (year2020_soef2025$Carbon_AGB + year2020_soef2025$Carbon_BGB)

cmass_to_m3 <- year2020_soef2025 %>% 
  select(Country, cmass_to_m3) %>%
  filter(Country %in% c("Spain", "France", "Germany", "Netherlands", "Belgium", "Czechia", "Poland",
                        "Sweden", "Switzerland", "Finland", "Ireland", "Norway"))
colnames(cmass_to_m3) <-c("Country", "Mean_volume_expansion_factor")

summary(cmass_to_m3$Mean_volume_expansion_factor)

### Grid (country + cell area) + process ----

# country and area per cell 
# process to one data frame with country as a column
gridlist_dir <- "../mats_europe_gridlists_cleaned/"
gridlist_fls <- list.files(gridlist_dir, pattern="gridlist_area_*")
country_names <- gsub(pattern = "gridlist_area_", replacement = "", x =  gridlist_fls)
country_names <- str_to_sentence(gsub(pattern = ".txt", replacement = "", x =  country_names) )
country_names <- ifelse(country_names == "Czech", "Czechia", country_names)

country_glists <- lapply(paste0(gridlist_dir, gridlist_fls), read.table, header = 1)
country_glists2 <- map2(country_glists, country_names, ~ cbind(.x, country = .y))

idx_country <- which(country_names %in% cmass_to_m3$Country)
grid_countries <- do.call(rbind, country_glists2[idx_country])
grid_countries <-  grid_countries %>%
  mutate(area_m2 = area*1e4) %>%
  rename(lat05 = Lat,
         lon05 = Lon)

# CALCULATE  -----------------------------------------------
# country level aggregation first and then calculating the variables

# harvests (from cmass_harv_killed_sts)
cmass_probharv <- cmass_harv_killed_sts %>% 
  left_join(grid_countries, by = c(Lat = "lat05", Lon = "lon05")) %>%
  filter(Year > 2010) %>%
  group_by(harvest_type, country, Year) %>%
  summarise(cmass_harv_prob = sum(Total * area_m2))

# # harvests (satdist CC)
# cmass_satdistcc <- cmass_dist_clearcut_killed %>% 
#   left_join(grid_countries, by = c(Lat = "lat05", Lon = "lon05")) %>%
#   filter(Year > 2010) %>%
#   group_by(harvest_type, country, Year) %>%
#   summarise(cmass_harv_satdistcc = sum(Total * area_m2))

# satdist wind
cmass_satdist_wind <- cmass_dist_wind_killed %>% 
  left_join(grid_countries, by = c(Lat = "lat05", Lon = "lon05")) %>%
  filter(Year > 2010) %>%
  group_by(harvest_type, country, Year) %>%
  summarise(cmass_dist_wind = sum(Total * area_m2))

# satdist barkbeetle
cmass_satdist_barkbeetle <- cmass_dist_barkbeetle_killed %>% 
  left_join(grid_countries, by = c(Lat = "lat05", Lon = "lon05")) %>%
  filter(Year > 2010) %>%
  group_by(harvest_type, country, Year) %>%
  summarise(cmass_dist_barkbeetle = sum(Total * area_m2))

# # satdist fire
# cmass_satdist_fire <- cmass_dist_fire_killed %>% 
#   left_join(grid_countries, by = c(Lat = "lat05", Lon = "lon05")) %>%
#   filter(Year > 2010) %>%
#   group_by(harvest_type, country, Year) %>%
#   summarise(cmass_dist_fire = sum(Total * area_m2))

# # vegetation cmass
# cmass_veg <- cmass_gridcell %>%
#   left_join(grid_countries, by = c(Lat = "lat05", Lon = "lon05")) %>%
#   filter(Year > 2010) %>%
#   group_by(harvest_type, country, Year) %>%
#   summarise(cmass_veg = sum(Total * area_m2))

# forest area
forest_area <- LC2010 %>%
  left_join(grid_countries, by = c(Lat = "lat05", Lon = "lon05")) %>%
  group_by(country) %>%
  summarise(forest_area_ha = sum(FOREST * area_m2)/1e4)

# cmass_wood   
cmass_wood <- cmass_wood_sts %>%
  left_join(grid_countries, by = c(Lat = "lat05", Lon = "lon05")) %>%
  left_join(LC2010) %>%
  filter(Year > 2010) %>%
  group_by(harvest_type, country, Year) %>%
  summarise(cmass_wood = sum(Total * area_m2))

# combine ad calculate
results_country_year <- cmass_probharv %>%
  # left_join(cmass_satdistcc) %>%
  left_join(cmass_satdist_wind) %>%
  left_join(cmass_satdist_barkbeetle) %>%
  # left_join(cmass_satdist_fire) %>%
  # left_join(cmass_veg) %>%
  left_join(forest_area) %>%
  left_join(cmass_wood) %>%
  left_join(cmass_to_m3 %>% select(Country, Mean_volume_expansion_factor),
            by = c(country = "Country")) %>%
  mutate(cmass_harvest_tot = cmass_harv_prob,
         cmass_dist_tot = cmass_dist_wind + cmass_dist_barkbeetle,
         harvest_tot_m3 = cmass_harvest_tot/1000 * Mean_volume_expansion_factor,
         harvest_m3_ha = harvest_tot_m3 / forest_area_ha,
         cmass_harvest_inclSalvage = cmass_harvest_tot + cmass_dist_tot,
         harvest_inclSalvage_m3 = cmass_harvest_inclSalvage/1000 * Mean_volume_expansion_factor,
         harvest_inclSalvage_m3_ha = harvest_inclSalvage_m3/forest_area_ha
  ) %>%
  group_by(harvest_type, country) %>%
  arrange(harvest_type, country, Year) %>%
  mutate(nai_cmass = cmass_wood - lag(cmass_wood) + cmass_harv_prob,
         nai_m3 = nai_cmass/1000 * Mean_volume_expansion_factor,
         perc_nai_harvested = cmass_harvest_tot/nai_cmass,
         perc_nai_harvested_inclSalvage = cmass_harvest_inclSalvage/nai_cmass,
  )

results_country_multiYearAv <- results_country_year %>%
  filter(Year %in% year1:year2) %>%
  group_by(harvest_type, country) %>%
  summarise(harvest_tot_m3 = mean(harvest_tot_m3),
            harvest_m3_ha = mean(harvest_m3_ha),
            harvest_inclSalvage_m3 = mean(harvest_inclSalvage_m3),
            harvest_inclSalvage_m3_ha = mean(harvest_inclSalvage_m3_ha),
            nai_m3 = mean(nai_m3),
            perc_nai_harvested = harvest_tot_m3/nai_m3,
            perc_nai_harvested_inclSalvage = harvest_inclSalvage_m3/nai_m3,
            forest_area_ha = mean(forest_area_ha))

colnames(results_country_multiYearAv)

## Format reported values -----
harvests_SoEF_2 <- year2020_soef2025 %>%
  mutate(country = Country,
         Fellings_Mm3_SoEF = Fellings.Total/1000,
         Fellings_Vol_m3perha_SoEF = Fellings.Total/Area,
         NAI_perHA_SoEF = Net.annual.increment/Area,
         NAI_tot_Mm3_SoEF = Net.annual.increment/1000,
         Forest_area_1000ha_SoEF = Area,
         Fellings_percent_NAI_SoEF = Fellings.Total/Net.annual.increment) %>%
  filter(country %in% results_country_multiYearAv$country) %>%
  select(country, Forest_area_1000ha_SoEF, 
         Fellings_Mm3_SoEF, Fellings_Vol_m3perha_SoEF, 
         NAI_perHA_SoEF, NAI_tot_Mm3_SoEF, Fellings_percent_NAI_SoEF)

##  Average simulation results within time window (year1:year2) ----
results_formatted <- results_country_multiYearAv %>%  
  group_by(harvest_type, country) %>%
  mutate(
    Country = country,
    Forest_area_1000ha = forest_area_ha/1000,
    Fellings_Vol_Mm3_Salvage = harvest_inclSalvage_m3/1e6,     # felled volume in units of 1e6 m3
    Fellings_Vol_Mm3_noSalvage = harvest_tot_m3/1e6,              # felled volume in units of 1e3 m3
    Fellings_Vol_m3perha_Salvage = harvest_inclSalvage_m3_ha,
    Fellings_Vol_m3perha_noSalvage = harvest_m3_ha,                        # felled volume per area
    
    NAI_tot_Mm3 = nai_m3/1e6,
    NAI_perHA = nai_m3 / forest_area_ha,
    Fellings_percent_NAI_Salvage = perc_nai_harvested_inclSalvage,
    Fellings_percent_NAI_noSalvage = perc_nai_harvested,
  ) %>%
  select(country, harvest_type, Forest_area_1000ha, 
         Fellings_Vol_Mm3_Salvage, Fellings_Vol_Mm3_noSalvage, 
         Fellings_Vol_m3perha_Salvage, Fellings_Vol_m3perha_noSalvage, 
         NAI_perHA, NAI_tot_Mm3,
         Fellings_percent_NAI_Salvage, Fellings_percent_NAI_noSalvage)

## Combine and format ----
country_abbr <- c('CZ','FI','FR','DE','IE','NL','NO','PO','ES','SE','CH')
country_names <- c("Czechia", "Finland", "France", "Germany", "Ireland", "Netherlands", "Norway", "Poland", "Spain", "Sweden", "Switzerland")

Harv_results_vs_stats <- results_formatted %>%
  left_join(harvests_SoEF_2, by="country") %>%
  filter(country != "Belgium")  %>% # only covering Walloon region in the set-up, so leaving out of country comparison
  left_join(data.frame(country = country_names, 
                       abbreviation = country_abbr))

# SoEF COMPARISON -----                
# probharvest only: dots
# probharvest + salvage loggings: crosses

gg_scatter_totHarv_probONLY <- Harv_results_vs_stats %>%
  filter(harvest_type == "sim5_probharv_cc") %>%
  ggplot(aes(Fellings_Mm3_SoEF, Fellings_Vol_Mm3_noSalvage)) +
  geom_abline(intercept = 0, slope = 1, col = "gray50", lty=1) +
  # geom_smooth(method = "lm", se = FALSE, lty = 2, col = "blue", lwd = 0.2) +
  geom_point(col = "blue") +
  geom_point(aes(Fellings_Mm3_SoEF, Fellings_Vol_Mm3_Salvage), shape = 4, col = "blue") +
  geom_text_repel(aes(label = abbreviation),
                  col = "blue", alpha = 0.5,
                  max.overlaps = 50,
                  nudge_x=0.5, nudge_y=-0.5) +
  theme_classic() +
  theme(panel.grid.major = element_line(color="gray90", linetype = 1, linewidth =0.3)) +
  xlab("reported") + ylab("simulated") +
  ggtitle(expression(paste("A. Total fellings (million ", m^3, ")"))) +
  coord_fixed(ylim = c(0, 105), xlim = c(0, 105)) +
  scale_x_continuous(breaks = c(0, 20, 40, 60, 80, 100)) +
  scale_y_continuous(breaks = c(0, 20, 40, 60, 80, 100))

gg_scatter_totHarv_probONLY

gg_scatter_perHA_probONLY <- Harv_results_vs_stats %>%
  filter(harvest_type == "sim5_probharv_cc") %>%
  ggplot(aes(Fellings_Vol_m3perha_SoEF, Fellings_Vol_m3perha_noSalvage)) +
  geom_abline(intercept = 0, slope = 1, col = "gray50", lty=1) +
  # geom_smooth(method = "lm", se = FALSE, lty = 2, col = "blue", lwd = 0.2) +
  geom_point(col = "blue") +
  geom_point(aes(Fellings_Vol_m3perha_SoEF, Fellings_Vol_m3perha_Salvage), shape = 4, col = "blue") +
  geom_text_repel(aes(label = abbreviation),
                  col = "blue", alpha = 0.5,
                  max.overlaps = 50,
                  nudge_x=0.5, nudge_y=-0.5) +
  theme_classic()  +
  theme(panel.grid.major = element_line(color="gray90", linetype = 1, linewidth =0.3)) +
  xlab("reported") + ylab("simulated") +
  ggtitle(expression(paste("B. Fellings per area (", m^3 , " ", ha^-1, ")"))) +
  coord_fixed(ylim = c(0, 10), xlim = c(0, 10)) +
  scale_x_continuous(breaks = c(0, 2, 4, 6, 8, 10)) +
  scale_y_continuous(breaks = c(0, 2, 4, 6, 8, 10))

gg_scatter_perHA_probONLY

gg_scatter_perNAI_probONLY <- Harv_results_vs_stats %>%
  filter(harvest_type == "sim5_probharv_cc") %>%
  ggplot(aes(Fellings_percent_NAI_SoEF, Fellings_percent_NAI_noSalvage)) +
  geom_abline(intercept = 0, slope = 1, col = "gray50", lty=1) +
  # geom_smooth(method = "lm", se = FALSE, lty = 2, col = "blue", lwd = 0.2) + # relationship not significant
  geom_point(col = "blue") +
  geom_point(aes(Fellings_percent_NAI_SoEF, Fellings_percent_NAI_Salvage), shape = 4, col = "blue") +
  geom_text_repel(aes(label = abbreviation),
                  col = "blue", alpha = 0.5,
                  max.overlaps = 50, nudge_x=0.01, nudge_y=-0.01) +
  coord_fixed(ylim=c(0.3, 1.6), xlim= c(0.3, 1.6)) +
  scale_x_continuous(breaks = seq(0.3, 1.7, 0.2)) +
  scale_y_continuous(breaks = seq(0.3, 1.7, 0.2)) +
  xlab("reported") +
  ylab("simulated") +
  ggtitle("C. Fellings/NAI") +
  theme_classic() +
  theme(panel.grid.major = element_line(color="gray90", linetype = 1, linewidth =0.3))

gg_scatter_perNAI_probONLY

# combine and write
gg_scatter_totHarv_probONLY +
  gg_scatter_perHA_probONLY +
  gg_scatter_perNAI_probONLY
ggsave(paste0(outdir, "scatter_prob_harvest_3plots_",filename_avID, "_", fl_date, ".pdf"),
       width=9, height = 3.5)

gg_scatter_totHarv_probONLY +
  gg_scatter_perHA_probONLY
ggsave(paste0(outdir, "scatter_prob_harvest_2plots_",filename_avID, "_", fl_date, ".pdf"),
       width=6, height = 3.5)

sink(paste0(outdir, "correlations_", filename_avID, "_", fl_date, ".txt"))
with(Harv_results_vs_stats %>% filter(harvest_type == "sim5_probharv_cc"),
     cor.test(Fellings_Mm3_SoEF, Fellings_Vol_Mm3_noSalvage))
with(Harv_results_vs_stats %>% filter(harvest_type == "sim5_probharv_cc"),
     cor.test(Fellings_Vol_m3perha_SoEF, Fellings_Vol_m3perha_noSalvage))
with(Harv_results_vs_stats %>% filter(harvest_type == "sim5_probharv_cc"),
     cor.test(Fellings_percent_NAI_SoEF, Fellings_percent_NAI_noSalvage))

with(Harv_results_vs_stats %>% filter(harvest_type == "sim5_probharv_cc"),
     cor.test(Fellings_Mm3_SoEF, Fellings_Vol_Mm3_Salvage))
with(Harv_results_vs_stats %>% filter(harvest_type == "sim5_probharv_cc"),
     cor.test(Fellings_Vol_m3perha_SoEF, Fellings_Vol_m3perha_Salvage))
with(Harv_results_vs_stats %>% filter(harvest_type == "sim5_probharv_cc"),
     cor.test(Fellings_percent_NAI_SoEF, Fellings_percent_NAI_Salvage))
sink()

#########################################'
#
# CMASS Map ----
#
#########################################'

## create grid ----
lookup_filtered <- read_rds("../../from_puhti/harvest_inputs_lpjg_preFormatting_08-11-24.rds")

grid_table <- lookup_filtered %>%
  ungroup() %>%
  select(lon05, lat05, country, cluster_kmeans) %>%
  distinct()

grid_countries <- create_grid(grid_table, coords = c("lon05", "lat05"), cellsize = 0.5)

grid_countries <- grid_countries %>%
  st_transform(crs = "EPSG:3035")

## calculate and plot maps ----

cmass_forest <- read_and_combine("cmass_forest.out", data_dirs_all)

cmass_forest2010 <- cmass_forest %>%
  filter(Year == 2010) %>%
  left_join(LC2010) %>%
  left_join(grid_countries, by = c(Lon = "lon05", Lat = "lat05")) %>%
  st_as_sf() %>%
  st_transform(crs = proj_lambert_conic) %>%
  # filter(country != "Norway") %>%
  filter(!harvest_type %in% c("sim1_pnv", "sim4_probharv_satdist"))

cmass_forest2010_sim5 <- cmass_forest2010 %>%
  filter(harvest_type == "sim5_probharv_cc") %>%
  st_drop_geometry() %>%
  select(Lat, Lon, Year, Total) %>%
  rename(Total_sim5 = Total)

cmass_forest2010 <- cmass_forest2010 %>%
  left_join(cmass_forest2010_sim5) %>%
  mutate(diff_to_sim5 = Total - Total_sim5)

map_extent <- as.data.frame(st_coordinates(cmass_forest2010 )) %>%
  summarize(min_x = min(X) - 5e4,
            max_x = max(X) + 1e4,
            min_y = min(Y) - 2e4,
            max_y = max(Y) + 2e4)

col_lims <- c(0,21.7) 

gg_cmass_probHarv <-basemap_proj + 
  geom_sf(data = cmass_forest2010 %>% filter(harvest_type == "sim5_probharv_cc") ,
          aes(fill = Total), size=0.5, lwd = 0) +
  scale_fill_viridis_c(name = "kgC/m2", limits = col_lims) +
  coord_sf(ylim = c(map_extent$min_y, map_extent$max_y),
           xlim = c(map_extent$min_x, map_extent$max_x)) +
  theme(legend.position = "right")  +
  ggtitle("A. Probabilistic thinning")


gg_cmass_noThinning <- basemap_proj + 
  geom_sf(data = cmass_forest2010 %>% filter(harvest_type == "sim2_satdist") ,
          aes(fill = Total), size=0.5, lwd = 0) +
  scale_fill_viridis_c(name = "kgC/m2", limits = col_lims) +
  coord_sf(ylim = c(map_extent$min_y, map_extent$max_y),
           xlim = c(map_extent$min_x, map_extent$max_x)) +
  theme(legend.position = "right")  +
  ggtitle("B. No thinning")

gg_cmass_autoThinning <- basemap_proj + 
  geom_sf(data = cmass_forest2010 %>% filter(harvest_type == "sim3_reineke_satdist") ,
          aes(fill = Total), size=0.5, lwd = 0) +
  scale_fill_viridis_c(name = "kgC/m2", limits = col_lims) +
  coord_sf(ylim = c(map_extent$min_y, map_extent$max_y),
           xlim = c(map_extent$min_x, map_extent$max_x)) +
  theme(legend.position = "right")  +
  ggtitle("C. Reineke thinning")

gg_cmass_probHarv + gg_cmass_noThinning + gg_cmass_autoThinning


max_diff_toShow <- 5
col_lims_diff <- c(-max_diff_toShow, max_diff_toShow)


gg_diff_map1 <- basemap_proj + 
  geom_sf(data = cmass_forest2010 %>%
            mutate(diff_to_sim5 = ifelse(diff_to_sim5 > max_diff_toShow, max_diff_toShow, diff_to_sim5)) %>%
            filter(harvest_type == "sim2_satdist") ,
          aes(fill = diff_to_sim5), size=0.5, lwd = 0) +
  # facet_wrap(harvest_type ~ ., ncol = 5) +
  scale_fill_distiller(palette = "RdBu", 
                       limits = col_lims_diff,
                       na.value = "white",
                       name = "kgC/m2") +
  coord_sf(ylim = c(map_extent$min_y, map_extent$max_y),
           xlim = c(map_extent$min_x, map_extent$max_x)) +
  ggtitle("B. No thinning") +
  theme(legend.position = "none",
        axis.text.y = element_blank(),
        axis.ticks = element_blank())

gg_diff_map2 <- basemap_proj + 
  geom_sf(data = cmass_forest2010 %>%
            mutate(diff_to_sim5 = ifelse(diff_to_sim5 > max_diff_toShow, max_diff_toShow, diff_to_sim5)) %>%
            filter(harvest_type == "sim3_reineke_satdist") ,
          aes(fill = diff_to_sim5), size=0.5, lwd = 0) +
  scale_fill_distiller(palette = "RdBu", limits = col_lims_diff, na.value = "white",
                       name = "kgC/m2",
                       breaks = c(-5, -2.5,  0, 2.5, 5),
                       labels = c("-5", "-2.5", "0", "2.5", "> 5")) +
  coord_sf(ylim = c(map_extent$min_y, map_extent$max_y),
           xlim = c(map_extent$min_x, map_extent$max_x))+
  ggtitle("C. Reineke thinning") +
  theme(legend.position = "right",
        axis.text.y = element_blank(),
        axis.ticks = element_blank())

gg_diff_map2

gg_diff_dens1 <- ggplot(cmass_forest2010 %>% filter(harvest_type == "sim2_satdist"),
                        aes(diff_to_sim5) ) + 
  geom_vline(xintercept = 0, col = "gray50", lty = 2) +
  geom_density() +
  xlim(-10.5,10.5) +
  xlab("difference (kg C/m2)") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank())

gg_diff_dens2 <- ggplot(cmass_forest2010 %>% filter(harvest_type == "sim3_reineke_satdist"),
                        aes(diff_to_sim5) ) + 
  geom_vline(xintercept = 0, col = "gray50", lty = 2) +
  geom_density() +
  xlim(-10.5, 10.5) +
  xlab("difference (kg C/m2)") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank())


(gg_cmass_probHarv + theme(legend.position = "none")) +
  (gg_cmass_noThinning  + theme(legend.position = "none") ) +
  gg_cmass_autoThinning +
  plot_spacer() +
  (gg_diff_map1 + ggtitle("D. Difference B-A") ) +
  (gg_diff_map2 + ggtitle("E. Difference C-A")) +
  plot_spacer() +
  gg_diff_dens1 +
  gg_diff_dens2 +
  plot_layout(ncol = 3, heights = c(6, 6, 0.5))
ggsave(filename = paste0(outdir, "maps_cmassAll_diff_wDensityPlots_", fl_date, "_col2.png"),
       width = 8, height = 7.5)

cmass_forest2010 %>%
  st_drop_geometry() %>%
  filter(harvest_type %in% c("sim2_satdist", "sim3_reineke_satdist")) %>%
  group_by(harvest_type) %>%
  summarise(diff_mean = round(mean(diff_to_sim5, na.rm=TRUE),2),
            diff_min = round(min(diff_to_sim5, na.rm=TRUE),2),
            diff_max = round(max(diff_to_sim5, na.rm=TRUE),2),
            diff_sd = round(sd(diff_to_sim5, na.rm=TRUE),2)) %>%
  write_csv(paste0(outdir, "cmass_map_difference_stats", fl_date, ".csv"))