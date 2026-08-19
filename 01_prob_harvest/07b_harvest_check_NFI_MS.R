###############################################################################'
## 
## Test the harvest rules on NFI data
##  - census data only = applied directly to census level BA
##
## (script copied to here from the LPJG_harvest_simulations repository 11/11/24)
##
###############################################################################'

library(tidyverse)
library(patchwork)
source("/projappl/project_2008416/LPJG_harvest_simulations/src/harvest_matrix_functions.R")

setwd("/scratch/project_2008416/lpjg_harvest")

#  Define stuff -----------------------------------------------------------

min_partial_intensity1 <- 0
max_partial_intensity1 <- 1

set_sd0 <- FALSE

outfile_id <- "update2025_"

# Read data ----
# data_annual <-  read_rds("./data/ForMMI/data_annual_06-08-24_RFready.rds")
data_annual <- readRDS("./data/processed/data_annual_inclNIR_07-11-24.rds")

data_annual$country <- ifelse(data_annual$country == "Czech Republic",
                              "Czechia",
                              data_annual$country)

## harvest clusters
# hclusters <- read_rds("./data/from_local/harvest_clusters_29-05-24.rds")

hclusters <- readRDS("./data/processed/harvest_clusters_07-11-24.rds")
hclusters <- hclusters %>% select(lon, lat, country, cluster_kmeans)

## harvest inputs
harvest_input5 <- read_rds("./outputs_lpjg2harvest/harvest_lookup_clusters_wNIR_08-11-24.rds")

harvest_input5 <- harvest_input5 %>% 
  select(country, cluster_kmeans, species, dbh_classes, ba_classes,
         dbh_lower, dbh_upper, ba_lower, ba_upper,
         probability, p_clearcut, intensity_mean, intensity_sd, 
         size_target, size_target_num) %>%
  ungroup()


head(harvest_input5)

if(set_sd0) {
  harvest_input5$intensity_sd <- 0
}

# Function for harvest assignment -----------------------------------------

simulate_harvests_annData <- function(data_ann,
                                      hclusters, 
                                      harvest_input,
                                      class_width,
                                      min_partial_intensity = min_partial_intensity1,
                                      max_partial_intensity = max_partial_intensity1,
                                      use_intensity_sd = TRUE) {
  # define class breaks
  d_range <- range10(data_ann$Dq_mean0/10, na.rm=TRUE)
  dbh_breaks <- seq(0, d_range[2], class_width)
  
  ba_range <- range10(data_ann$ba_total0, na.rm=TRUE)
  ba_breaks <- seq(0, ba_range[2], class_width)
  
  # calculate ba & dbh classes and join cluster info and harvest definition inputs
  stats_harvest <- data_ann %>% 
    select(database.code, tmt.plot.id, tmt.census.id, census.n0, census.n,
           country, census_interval, latitude, longitude, forest_area_rep,
           harvest01, harvest_percent_ba, 
           ba0_m2, Dq_mean0, conifer) %>%
    mutate(lon = round(longitude),
           lat = round(latitude),
           species = ifelse(conifer, "Conifer", "Broadleaf"),
           dbh_classes = cut(Dq_mean0/10, breaks = dbh_breaks, right = FALSE),
           ba_classes = cut(ba0_m2, breaks = ba_breaks, right = FALSE)) %>%
    left_join(hclusters) %>%
    left_join(harvest_input)
  
  # Decide harvests and harvest details
  if(!use_intensity_sd) { # always use the mean intensity, by setting sd to 0
    message("Intensity st.dev. not used!")
    stats_harvest$intensity_sd <- 0
  }
  
  stats_harvest <- stats_harvest %>%
    mutate(sim_harvest = rbinom(n = n(), size = 1, prob = probability) > 0,
           sim_clearcut = ifelse(sim_harvest == 1,
                                 rbinom(n = n(), size = 1, prob = p_clearcut) > 0,
                                 NA),
           sim_intensity = ifelse(sim_harvest & !sim_clearcut,
                                  rnorm(n = n(), mean = intensity_mean, sd = intensity_sd),
                                  NA),
           sim_intensity_clean = case_when(
             sim_intensity < min_partial_intensity ~ min_partial_intensity,
             (sim_intensity >= min_partial_intensity) & (sim_intensity < max_partial_intensity) ~ sim_intensity,
             sim_intensity > max_partial_intensity ~ max_partial_intensity
           ),
           sim_harvested_BA = case_when(
             !sim_harvest ~ 0,
             sim_harvest & sim_clearcut ~ ba0_m2,
             sim_harvest & !sim_clearcut ~ sim_intensity_clean * ba0_m2
           )
    )
  
  return(stats_harvest)
}


# Harvest from data  ------------------------------------

harvest_country_data <- data_annual %>%
  filter(!is.na(harvest_percent_ba)) %>%
  mutate(cc = ifelse(harvest_percent_ba > 0.8, "CC_harvest", "Partial_harvest")) %>%
  group_by(country, cc) %>%
  summarise(harvest = sum(harvest_percent_ba * ba0_m2 * forest_area_rep, na.rm=TRUE)/1e6)%>%
  pivot_wider(names_from = cc, values_from = harvest) %>%
  mutate(Tot_harvest = CC_harvest + Partial_harvest)

rep_area_country <- data_annual %>%
  # filter(ann.id == 1) %>%
  group_by(country) %>%
  summarise(rep_area = sum(forest_area_rep))

harvest_country_data <- harvest_country_data %>%
  left_join(rep_area_country) %>%
  mutate(Tot_harvest_perHa = (Tot_harvest*1e6)/rep_area)

# Harvest from rules --------------------------------------------

set.seed(978)
harvest5_lst <- list()
for(i in 1:50) {
  print(i)
  harvest5_lst[[i]] <- simulate_harvests_annData(data_annual, # census_stats_final,
                                                 hclusters,
                                                 harvest_input = harvest_input5,
                                                 class_width = 5)
  harvest5_lst[[i]]$iteration <- i
}


#  check and summarise by country
country_harvest5_lst <- lapply(harvest5_lst, 
                               function(x) {
                                 x_out <- x %>% 
                                   group_by(country, iteration) %>%
                                   summarise(Mean_BA = mean(ba0_m2),
                                             Tot_BA = sum(ba0_m2),
                                             Tot_fArea = sum(forest_area_rep),
                                             Tot_harvest = sum(sim_harvested_BA * forest_area_rep, na.rm=TRUE),
                                             CC_harvest = sum(sim_harvested_BA[sim_clearcut] * forest_area_rep[sim_clearcut], na.rm=TRUE),
                                             Partial_harvest = sum(sim_harvested_BA[!sim_clearcut] * forest_area_rep[!sim_clearcut], na.rm=TRUE) )
                               }   )

country_harvest5 <- do.call(rbind, country_harvest5_lst)


country_harvest5 %>%
  pivot_longer(cols = Tot_harvest:Partial_harvest) %>%
  mutate(value = value/1e6) %>%
  arrange(country, name)

ggplot(country_harvest5, aes(country, Tot_harvest/1e6)) + 
  geom_boxplot(col = "gray50") +
  geom_point(data = harvest_country_data, 
             aes(country, Tot_harvest),
             pch=4, size = 5) 

ggplot(country_harvest5, aes(country, CC_harvest/1e6)) + 
  geom_boxplot(col = "gray50") +
  geom_point(data = harvest_country_data, 
             aes(country, CC_harvest),
             pch=4, size = 5)

ggplot(country_harvest5, aes(country, Partial_harvest/1e6)) + 
  geom_boxplot(col = "gray50") +
  geom_point(data = harvest_country_data, 
             aes(country, Partial_harvest),
             pch=4, size = 5)




# colnames(harvest5_lst[[1]])
# 
# prop.table(table(harvest5_lst[[1]]$harvest01))
# lapply(harvest5_lst,
#        function(x) prop.table(table(x$sim_harvest)) )


# Figures -----------------------------------------------------------------


country_harvest_sim <- country_harvest5 %>%
  left_join(rep_area_country) %>%
  mutate(Tot_harvest_perHa = Tot_harvest/Tot_fArea)

gg_tot_perHa <- ggplot(country_harvest_sim, aes(country, Tot_harvest_perHa),
                       col = "gray90") +
  # geom_point(col = "gray50") +
  geom_boxplot() +
  # geom_violin() +
  geom_point(data = harvest_country_data, 
             aes(country, Tot_harvest_perHa ),
             pch=20, size = 3, col = 2, inherit.aes = FALSE) +
  theme_bw() +
  guides(fill=guide_legend(title="prob. harvest")) +
  guides(col=guide_legend(title="data")) +
  ggtitle("Total harvest")

gg_tot_perHa

gg_tot <- ggplot(country_harvest_sim, aes(country, Tot_harvest/1e6),
                 col = "gray90") +
  # geom_point(col = "gray50") +
  geom_boxplot() +
  # geom_violin() +
  geom_point(data = harvest_country_data, 
             aes(country, Tot_harvest),
             pch=20, size = 3, col = 2, inherit.aes = FALSE) +
  theme_bw() +
  guides(fill=guide_legend(title="prob. harvest")) +
  guides(col=guide_legend(title="data")) +
  ggtitle("Total harvest")

gg_tot

gg_cc <- ggplot(country_harvest_sim, aes(country, CC_harvest /1e6),
                col = "gray90") +
  geom_boxplot() +
  # geom_point(col = "gray50") +
  geom_point(data = harvest_country_data, 
             aes(country, CC_harvest),
             pch=20, size = 3, col = 2, inherit.aes = FALSE) +
  theme_bw() +
  guides(fill=guide_legend(title="prob. harvest")) +
  guides(col=guide_legend(title="data")) +
  ggtitle("Clear cuts")

gg_cc

gg_part <- ggplot(country_harvest_sim, aes(country, Partial_harvest /1e6),
                  col = "gray90") +
  geom_boxplot() +
  # geom_point(col = "gray50") +
  geom_point(data = harvest_country_data, 
             aes(country, Partial_harvest),
             pch=20, size = 3, col = 2, inherit.aes = FALSE) +
  theme_bw() +
  guides(fill=guide_legend(title="prob. harvest")) +
  guides(col=guide_legend(title="data")) +
  ggtitle("Partial cuts")


gg_tot + gg_cc + gg_part +
  plot_layout(ncol = 3, guides = "collect")&
  theme(axis.text = element_text(angle=45, hjust = 1))

# ggsave(paste0("./outputs/harvest_NFItest_3plots_", outfile_id, fl_date,".png"),
#        height = 3.5, width = 10) 

# scatter plot
country_harvest_sim2 <- country_harvest_sim %>%
  mutate(Tot_harvest_sim = Tot_harvest/1e6) %>%
  rename(Tot_harvest_perHa_sim = Tot_harvest_perHa) %>%
  left_join(harvest_country_data %>% select(country, Tot_harvest, Tot_harvest_perHa) %>% 
              rename(Tot_harvest_data = Tot_harvest,
                     Tot_harvest_perHa_data = Tot_harvest_perHa) )

ggplot(country_harvest_sim2, aes(Tot_harvest_data, Tot_harvest_sim)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  coord_fixed() +
  xlab("Total harvested BA, data (Mm2)") +
  ylab("Total harvested BA, harvest rules (Mm2)") +
  theme_classic()
ggsave(filename = paste0("./outputs_lpjg2harvest/figures/NFItest_harvestrules_", outfile_id, fl_date, ".png"),
       width = 8, height = 8, units = "cm")

ggplot(country_harvest_sim2, aes(Tot_harvest_perHa_data , Tot_harvest_perHa_sim )) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  coord_fixed() +
  ylim(0,1.05) + xlim(0,1.05) +
  xlab("Harvested BA per hectare,\nData (m2 ha-1)") +
  ylab("Harvested BA per hectare,\nHarvest rules (m2 ha-1)") +
  theme_classic()
ggsave(filename = paste0("./outputs_lpjg2harvest/figures/NFItest_harvestrules_perHa_", outfile_id, fl_date, ".png"),
       width = 8, height = 8, units = "cm")

# write file
write_csv(country_harvest_sim2, file = paste0("./outputs/nfi_test_numbers_", outfile_id, fl_date, ".csv"))

# calculate stats

lm(Tot_harvest_sim ~ Tot_harvest_data, data = country_harvest_sim2)

country_harvest_sim2 %>%
  ungroup() %>%
  summarise(rmse_totHarv = caret::RMSE(Tot_harvest_sim, Tot_harvest_data ),
            r2_totHarv = caret::R2(Tot_harvest_sim, Tot_harvest_data ),
            intercept_totHarv = coefficients(lm(Tot_harvest_sim ~ Tot_harvest_data ))['(Intercept)'],
            slope_totHarv = coefficients(lm(Tot_harvest_sim ~ Tot_harvest_data ))['Tot_harvest_data'],
            
            rmse_perHA = caret::RMSE(Tot_harvest_perHa_sim, Tot_harvest_perHa_data ),
            r2_perHA = caret::R2(Tot_harvest_perHa_sim, Tot_harvest_perHa_data ),
            intercept_perHA = coefficients(lm(Tot_harvest_perHa_sim ~ Tot_harvest_perHa_data ))['(Intercept)'],
            slope_perHA = coefficients(lm(Tot_harvest_perHa_sim ~ Tot_harvest_perHa_data ))['Tot_harvest_perHa_data']) %>%
  write_csv(file = paste0("./outputs/nfi_test_Stats_", outfile_id, fl_date, ".csv"))

caret::R2(country_harvest_sim2$Tot_harvest_sim, country_harvest_sim2$Tot_harvest_data)
caret::R2(country_harvest_sim2$Tot_harvest_perHa_sim, country_harvest_sim2$Tot_harvest_perHa_data)

