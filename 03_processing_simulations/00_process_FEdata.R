############################################################################'
##
## Process country-level statistics to be compared to simulations
##
############################################################################'

library(tidyverse)

### Forest Europe files ----
harvests_SoEF <- read.table("./data/ForestEurope/RoundwoodRemovals_1990_2015.txt",
                            skip = 1, header = 2,
                            na.strings = "-")

harvests_SoEF$Country <- gsub(pattern = "_", replacement = " ", x = harvests_SoEF$Country)
harvests_SoEF$Country <- ifelse(harvests_SoEF$Country == "Czech Republic", "Czechia", harvests_SoEF$Country)

colnames(harvests_SoEF) <- gsub(pattern = "m3perha", replacement = "m3perhaFAWS", x = colnames(harvests_SoEF))
colnames(harvests_SoEF) <- gsub(pattern = "Vol", replacement = "HarvVol", x = colnames(harvests_SoEF))

harvests_SoEF <- harvests_SoEF %>%
  select(Country, Forest_area_1000ha, contains("2015")) %>%
  mutate(HarvVol_2015_m3perha = HarvVol_2015_1000m3 / Forest_area_1000ha)

ggplot(harvests_SoEF,
       aes(HarvVol_2015_m3perha, HarvVol_2015_m3perhaFAWS)) + 
  geom_point() +
  geom_abline(intercept = 0, slope = 1, lty = 2) +
  geom_text(aes(HarvVol_2015_m3perha, HarvVol_2015_m3perhaFAWS, label = Country), 
            nudge_x=0.3, nudge_y = 0.1)


### NAI stats ----
### from Avitabile et al. 2024
nai_stats <- read.csv2("./data/EuropeForestMaps_Avitabile2024/NAI_stats_forest_area.csv")
nai_stats <- nai_stats %>%
  mutate(ForestArea_2015_ha = as.numeric(gsub(pattern = " ", replacement = "", ForestArea_2015_ha)),
         NAI_m3_yr = as.numeric(gsub(pattern = " ", replacement = "", NAI_m3_yr)),
         NAI_m3_ha_yr  = as.numeric(gsub(pattern = " ", replacement = "", NAI_m3_ha_yr))
  ) 

nai_stats_country <- nai_stats %>%
  filter(ISO == NUTS) %>%
  mutate(COUNTRY = ifelse(COUNTRY == "Czech Republic", "Czechia", COUNTRY))


# Combine SoEF and Avitabile ----------------------------------------------

stats_combined <- harvests_SoEF  %>%
  left_join(nai_stats_country %>%
              select(COUNTRY, ForestArea_2015_ha, NAI_m3_yr, NAI_m3_ha_yr),
            by = c(Country = "COUNTRY")) %>%
  mutate(Harv_percent_NAI = HarvVol_2015_1000m3/(NAI_m3_yr/1000) )



# Write out ------------------------------------------------------------------

stats_combined %>%
  select(!ForestArea_2015_ha) %>%
  write_csv(file = "./data/processed/Harvest_statistics/Harvest_statistics_SoEF2020_Avitabile.csv")

ggplot(stats_combined, aes(Harv_percent_NAI, Country)) + 
  geom_bar(stat = "identity") +
  geom_vline(xintercept = 1)
