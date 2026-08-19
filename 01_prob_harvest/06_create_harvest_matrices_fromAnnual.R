###############################################################################'
##
## Create 'harvest matrices' and LPJ-G input files
## for each cluster per country per species group
##
###############################################################################'

.libPaths(c("/projappl/project_2008416/project_rpackages_4.3", .libPaths()))
libpath <- .libPaths()[1]

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(readr)
library(stringr)
library(purrr)

source("/projappl/project_2008416/harvest2LPJG/src/harvest_matrix_functions.R")

setwd("/scratch/project_2008416/lpjg_harvest")

lastBinRoundUp <- TRUE # does not change anything else than the documentation file

useMedian <- FALSE # use median instead of mean and set st-dev to 0 ?

# # 5 cm classes (comment this block out if using 10 cm classes)
id_text <- "wNIR"
out_dir <- paste0("./outputs_lpjg2harvest//lpjg_inputfiles_wNIR_", 
                  format(Sys.Date(), "%d%m%y"), "/")   #170624/" # end with "/" !!!
breaks_small <- TRUE # TRUE for 5 unit breaks, otherwise 10

# # 10 cm classes (comment this block out if using 5 cm classes)
# id_text <- "fromAnnualSmall_weights"
# out_dir <- "./outputs/lpjg_inputfiles_fromAnnual_largeClasses_weights/" # end with "/" !!!
# breaks_small <- FALSE # TRUE for 5 unit breaks, otherwise 10



# outputs -----------------------------------------------------------------

if (!dir.exists(out_dir)) {
  message("creating new output directory:\t", out_dir)
  dir.create(out_dir)
}


# inputs ------------------------------------------------------------------

clusters <- read_rds("./data/processed/harvest_clusters_07-11-24.rds") #read_rds("./data/processed/harvest_clusters_29-05-24.rds")

data_annual <- readRDS("./data/processed/data_annual_inclNIR_07-11-24.rds")

data_annual <- data_annual %>%
  mutate(country = ifelse(country == "Czech Republic", "Czechia", country),
         lat = round(latitude),
         lon = round(longitude)) %>%
  left_join(clusters %>% 
              select(lat, lon, country, cluster_kmeans)
  )

census_stats_final <- readRDS("./data/processed/census_stats_final_inclNIR_07-11-24.rds")

census_stats_final <- census_stats_final %>%
  mutate(country = ifelse(country == "Czech Republic", "Czechia", country))

census_stats_final <- census_stats_final %>%
  mutate(lat = round(latitude),
         lon = round(longitude)) %>%
  left_join(clusters %>%
              select(lat, lon, country, cluster_kmeans)
            )

# Define breaks -----------------------------------------------------------

cc_limit <- 0.80

thold_cell <- 20 # number of obs needed in harvest matrix cell to keep it
thold_harvestSize <- 20 # number of obs (non-CC harvests) needed to define size target below/above
thold_mm_sizediff <- 50

if(breaks_small) {
  d_range <- range10(data_annual$Dq_mean0/10, na.rm=TRUE)
  dbh_breaks <- seq(0, d_range[2], 5) #10)
  
  ba_range <- range10(data_annual$ba_total0, na.rm=TRUE)
  ba_breaks <- seq(0, ba_range[2], 5)#10)
} else {
  d_range <- range10(data_annual$Dq_mean0/10, na.rm=TRUE)
  dbh_breaks <- seq(0, d_range[2], 10)
  
  ba_range <- range10(data_annual$ba_total0, na.rm=TRUE)
  ba_breaks <- seq(0, ba_range[2], 10)
}

na_col <- "gray90"

# Harvest look-up function ------------------------------------------------

calc_harvest_lookup <- function(x, useMedian = FALSE) {
  df_lookup <- x %>%
    summarise(n_plots_annual = n(),
              n_obs = sum(ann.id == 1),
              n_obs_old = n_distinct(tmt.plot.id),
              n_harvest = sum(harvest_any),
              n_harvest_nonCC = sum(harvest_percent_ba < cc_limit, na.rm=TRUE),
              
              probability_noWeight = sum(harvest_any)/n_plots_annual,
              probability = sum(harvest_any * forest_area_rep)/sum(forest_area_rep),
              
              p_clearcut_noWeight = sum(harvest_percent_ba >= cc_limit, na.rm=TRUE) / sum(harvest_any),
              area_clearcut = sum( (harvest_percent_ba >= cc_limit) *  forest_area_rep, na.rm=TRUE),
              area_cut = sum((!is.na(harvest_percent_ba)) * forest_area_rep),
              p_clearcut = area_clearcut/area_cut,
              # p_clearcut = sum( (harvest_percent_ba >= cc_limit) *  forest_area_rep, na.rm=TRUE) / 
              #   sum(!is.na(harvest_percent_ba)*forest_area_rep),

              intensity_mean_noWeight = ifelse(!useMedian,
                                               mean(harvest_percent_ba_nonCC, na.rm=TRUE),
                                               median(harvest_percent_ba_nonCC, na.rm=TRUE)),
              intensity_mean = ifelse(!useMedian, 
                                      Hmisc::wtd.mean(harvest_percent_ba_nonCC, 
                                                      weights = weights_nonCC, na.rm=TRUE),
                                      Hmisc::wtd.quantile(harvest_percent_ba_nonCC, 
                                                          probs = 0.5, 
                                                          weights = weights_nonCC, 
                                                          normwt = TRUE) ),
              
              intensity_sd_noWeight = sd(harvest_percent_ba_nonCC, na.rm=TRUE),
              intensity_sd = sqrt(ifelse(n_harvest_nonCC > 1,
                                         Hmisc::wtd.var(harvest_percent_ba, 
                                                        weights = weights_nonCC, 
                                                        normwt=TRUE, na.rm=TRUE),
                                         NA) ),
              intensity_sd = ifelse(useMedian, 0, intensity_sd),
              
              n_below = sum(harvest_size_target == "below", na.rm=TRUE),
              n_above = sum(harvest_size_target == "above", na.rm=TRUE),
              n_uniform = sum(harvest_size_target == "uniform", na.rm=TRUE),
              
              
              size_target_noWeight = find_frequent(harvest_size_target),
              size_target_noWeight = ifelse(n_harvest_nonCC < thold_harvestSize, "uniform", size_target_noWeight),
              size_target_num_noWeight = case_when(
                size_target_noWeight == "uniform" ~ 0,
                size_target_noWeight == "below" ~ 1,
                size_target_noWeight == "above" ~ 2
              ),
              size_target = find_frequent(harvest_size_target, weights = weights_nonCC),
              size_target = ifelse(n_harvest_nonCC < thold_harvestSize, "uniform", size_target),
              size_target_num = case_when(
                size_target == "uniform" ~ 0,
                size_target == "below" ~ 1,
                size_target == "above" ~ 2
              ),
              combine_classes = n_obs < thold_cell)
  
  return(df_lookup)
}

# Look-up table -------------------------------------------------

harvest_lookup <- data_annual %>%
  mutate(species = ifelse(conifer0, "Conifer", "Broadleaf"),
         dbh_classes = cut(Dq_mean0/10, breaks = dbh_breaks, right = FALSE),
         ba_classes = cut(ba0_m2, breaks = ba_breaks, right = FALSE),
         harvest_percent_ba_nonCC = ifelse(harvest_percent_ba >= cc_limit, NA, harvest_percent_ba),
         harvest_size_target = case_when(
           (d_mean_nha.HARVEST - d_mean_nha.NONHARVEST) < -thold_mm_sizediff ~ "below",
           (d_mean_nha.HARVEST - d_mean_nha.NONHARVEST) > thold_mm_sizediff ~ "above",
           harvest_percent_ba == 1 ~ NA_character_,
           !harvest_any == 1 ~ NA_character_,
           TRUE ~ "uniform"
         ) ) %>%
  group_by(country, cluster_kmeans, dbh_classes, ba_classes,  species) %>%
  mutate(sum_nonCC_rep = sum(ifelse(!is.na(harvest_percent_ba) & harvest_percent_ba < cc_limit,
                                    forest_area_rep, 0)),
         count_nonCC = sum(harvest_percent_ba < cc_limit, na.rm = TRUE),
         weights_nonCC = ifelse(harvest_percent_ba < cc_limit,
                                forest_area_rep/sum_nonCC_rep * count_nonCC,
                                NA) 
  ) %>%
  calc_harvest_lookup(useMedian = useMedian) %>%
  ungroup() %>%
  arrange(cluster_kmeans, country, species, dbh_classes, ba_classes)


# Check size-target NAs

table(harvest_lookup$size_target_noWeight, useNA = "always")
table(harvest_lookup$size_target, useNA = "always")

harvest_lookup %>% 
  filter(is.na(size_target))


# Combine classes with few observations -----------------------------------

harvestLT_allCells <- harvest_lookup %>%
  expand(country, cluster_kmeans, species, dbh_classes, ba_classes) %>% # expand to contain all combinations
  # expand(country, species, dbh_classes, ba_classes) %>% # expand to contain all combinations
  left_join(harvest_lookup) %>% 
  select(country, cluster_kmeans, species, dbh_classes, ba_classes,
         n_plots_annual, n_obs, n_harvest) %>%
  mutate(dbh_lower = as.numeric(word(gsub(pattern = "[", fixed = TRUE, replacement = "", x = as.character(dbh_classes)), 1, sep=",")), 
         dbh_upper = as.numeric(word(gsub(pattern = ")", fixed = TRUE, replacement = "", x = as.character(dbh_classes)), 2, sep=",")),
         ba_lower =  as.numeric(word(gsub(pattern = "[", fixed = TRUE, replacement = "", x = as.character(ba_classes)), 1, sep=",")),
         ba_upper = as.numeric(word(gsub(pattern = ")", fixed = TRUE, replacement = "", x = as.character(ba_classes)), 2, sep=",")),
         n_obs = ifelse(is.na(n_obs), 0, n_obs),
         combine_classes = n_obs < thold_cell) # %>% filter(ba_lower <= 150)
  
h_groups <- harvestLT_allCells %>%
  # filter(country == "Belgium" & cluster_kmeans == 1 & species == "Broadleaf") %>%
  group_by(country, cluster_kmeans, species) %>%
  mutate(n_obs_tot = sum(n_obs)) %>%
  filter(n_obs_tot > 0) %>%
  nest() %>%
  mutate(hmatrix_groups = map(data, ~cleanHarvestMatrix(.)) )

# # run in a loop to troubleshoot (after commenting out the mutate() above)
# options(warn = 2) # remember to set back to 0 when finished! (turns warnings to errors)
# hmatrix_groups_lst <- list()
# for(i in 1:length(h_groups$data)) {
#   print(i)
#   hmatrix_groups_lst[[i]] <- cleanHarvestMatrix(h_groups$data[[i]])
# }


h_groups_df <- h_groups %>%
  select(country, cluster_kmeans, species, hmatrix_groups) %>%
  unnest(cols = hmatrix_groups)


# lookup tables calculated for the groups
harvest_lookup_groups <- data_annual %>%
  mutate(species = ifelse(conifer0, "Conifer", "Broadleaf"),
         dbh_classes = cut(Dq_mean0/10, breaks = dbh_breaks, right = FALSE),
         ba_classes = cut(ba0_m2, breaks = ba_breaks, right = FALSE),
         harvest_percent_ba_nonCC = ifelse(harvest_percent_ba >= cc_limit, NA, harvest_percent_ba),
         harvest_size_target = case_when(
           (d_mean_nha.HARVEST - d_mean_nha.NONHARVEST) < -thold_harvestSize ~ "below",
           (d_mean_nha.HARVEST - d_mean_nha.NONHARVEST) > thold_harvestSize ~ "above",
           harvest_percent_ba == 1 ~ NA_character_,
           !harvest_any == 1 ~ NA_character_,
           TRUE ~ "uniform"
         )) %>%
  left_join(h_groups_df %>% select(country, cluster_kmeans, species, dbh_classes, ba_classes, group)) %>%
  group_by(country, cluster_kmeans, species, group) %>%
  mutate(sum_nonCC_rep = sum(ifelse(!is.na(harvest_percent_ba) & harvest_percent_ba < cc_limit,
                                    forest_area_rep, 0)),
         count_nonCC = sum(harvest_percent_ba < cc_limit, na.rm = TRUE),
         weights_nonCC = ifelse(harvest_percent_ba < cc_limit,
                                forest_area_rep/sum_nonCC_rep * count_nonCC,
                                NA) ) %>%
  calc_harvest_lookup(useMedian = useMedian) %>%
  ungroup() %>%
  arrange(cluster_kmeans, country, species, group)


harvest_lookup_groupPerCell <- h_groups_df %>%
  select(country, cluster_kmeans, species, dbh_classes, ba_classes, group) %>%
  left_join(harvest_lookup_groups) %>%
  mutate(dbh_lower = as.numeric(word(gsub(pattern = "[", fixed = TRUE, replacement = "", x = as.character(dbh_classes)), 1, sep=",")), 
         dbh_upper = as.numeric(word(gsub(pattern = ")", fixed = TRUE, replacement = "", x = as.character(dbh_classes)), 2, sep=",")),
         ba_lower =  as.numeric(word(gsub(pattern = "[", fixed = TRUE, replacement = "", x = as.character(ba_classes)), 1, sep=",")),
         ba_upper = as.numeric(word(gsub(pattern = ")", fixed = TRUE, replacement = "", x = as.character(ba_classes)), 2, sep=","))) %>%
  left_join(harvestLT_allCells %>% 
              select(country, cluster_kmeans, species, dbh_classes, ba_classes, n_obs, n_harvest) %>%
              rename(n_obs_cell = n_obs,
                     n_harvest_cell = n_harvest))

# check
ggplot(harvest_lookup_groupPerCell %>%
         filter(country == "Norway" &
                  cluster_kmeans == 1 &
                  species == "Conifer" & 
                  ba_upper < 100 & dbh_upper < 100), aes(dbh_classes, ba_classes, fill = factor(group))) +
  geom_tile(linewidth = 10) +
  geom_text(aes(dbh_classes, ba_classes,
                label = n_obs_cell), #round(n_obs, 2)),
            col="black") +
  ggtitle("Groups") +
  theme_minimal() +
  # scale_fill_viridis(discrete = TRUE) +
  # scale_fill_brewer(palette = "Paired", direction = 1) +
  theme(legend.position = "none",
        axis.text = element_text(angle=45, hjust=1),
        strip.text = element_text(size=16),
        axis.title = element_text(size=14)) +
  xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)") +
  coord_fixed()

# turn NAs to 0s
# (these are cases where the values can't be calculated, e.g. no harvests, no (non)clearcut harvests,
#  not enough observatins to calculate st.dev.)
harvest_lookup_groupPerCell <- harvest_lookup_groupPerCell %>%
  mutate(p_clearcut = ifelse(is.na(p_clearcut), 0, p_clearcut),
         intensity_mean = ifelse(is.na(intensity_mean), 0, intensity_mean),
         intensity_sd = ifelse(is.na(intensity_sd), 0, intensity_sd),
         n_harvest_cell = ifelse(is.na(n_harvest_cell), 0, n_harvest_cell))


# make sure D0/D5 class is always 0 for all harvest variables
# (there are no Dqmean0 < 10 cm cases in the data, but these appear in the classes
#  because of the grouping done above, i.e. grouping the 0-5 and 5-10 classes to 10-15
#  --> ok to just set back to 0, won't have an effect on the 10-15 class as there are
#      no observations in the diameter < 10 cm classes)

census_stats_final %>% filter(Dq_mean0 < 100) %>% nrow() == 0 # should be TRUE
any(harvest_lookup_groupPerCell$dbh_lower < 10 & harvest_lookup_groupPerCell$probability > 0) # should be TRUE

harvest_lookup_groupPerCell <- harvest_lookup_groupPerCell %>%
  mutate(probability = ifelse(dbh_lower < 10, 0, probability),
         p_clearcut = ifelse(dbh_lower < 10, 0, p_clearcut),
         intensity_mean = ifelse(dbh_lower < 10, 0, intensity_mean),
         intensity_sd = ifelse(dbh_lower < 10, 0, intensity_sd),
         size_target_num = ifelse(dbh_lower < 10, 0, size_target_num),
         size_target = ifelse(dbh_lower < 10, "uniform", size_target))


# Visualise ---------------------------------------------------------------

# check the upper thresholds needed in the lpjs input files
lastClass <- harvest_lookup_groupPerCell %>%
  group_by(country, cluster_kmeans, species, group) %>%
  summarise(min_ba = min(ba_lower),
            min_dbh = min(dbh_lower)) %>%
  ungroup() %>%
  summarise(ba = max(min_ba),
            d = max(min_dbh))

gg_prob_lst <- harvest_lookup_groupPerCell %>%
  filter(ba_lower < lastClass$ba & dbh_lower < lastClass$d) %>%
  group_by(cluster_kmeans, country, species) %>%
  nest() %>%
  mutate(name = paste(cluster_kmeans, country, species, sep=", "),
         gg_harvest_prob = map2(data, name,
                                  ~ ggplot(.x, aes(dbh_classes, ba_classes, fill = probability)) +
                                    geom_tile(size = 10) +
                                    geom_text(aes(dbh_classes, ba_classes,
                                                  label = round(probability, 2)),
                                              col="white") +
                                    ggtitle("Probability of harvest",
                                            subtitle=.y) +
                                    theme_minimal() +
                                    scale_fill_distiller(palette = "YlOrRd", direction = 1) +
                                    theme(legend.position = "bottom",
                                          axis.text = element_text(angle=45, hjust=1),
                                          strip.text = element_text(size=16),
                                          axis.title = element_text(size=14)) +
                                    xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)")
                                  ),
         gg_harvest_CCprob = map2(data, name,
                                ~ ggplot(.x, aes(dbh_classes, ba_classes, fill = p_clearcut)) +
                                  geom_tile(size = 10) +
                                  geom_text(aes(dbh_classes, ba_classes,
                                                label = round(p_clearcut, 2)),
                                            col="white") +
                                  ggtitle("Probability of clear cut",
                                          subtitle=.y) +
                                  theme_minimal() +
                                  scale_fill_distiller(palette = "YlOrRd", direction = 1) +
                                  theme(legend.position = "bottom",
                                        axis.text = element_text(angle=45, hjust=1),
                                        strip.text = element_text(size=16),
                                        axis.title = element_text(size=14)) +
                                  xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)")
         ),
         gg_harvest_intensity = map2(data, name,
                                  ~ ggplot(.x, aes(dbh_classes, ba_classes, fill = intensity_mean)) +
                                    geom_tile(size = 10) +
                                    geom_text(aes(dbh_classes, ba_classes,
                                                  label = round(intensity_mean, 2)),
                                              col="white") +
                                    ggtitle("Intensity mean (non-CC)",
                                            subtitle=.y) +
                                    theme_minimal() +
                                    scale_fill_distiller(palette = "YlOrRd", direction = 1) +
                                    theme(legend.position = "bottom",
                                          axis.text = element_text(angle=45, hjust=1),
                                          strip.text = element_text(size=16),
                                          axis.title = element_text(size=14)) +
                                    xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)")
         ),
         gg_harvest_intensitySD = map2(data, name,
                                     ~ ggplot(.x, aes(dbh_classes, ba_classes, fill = intensity_sd)) +
                                       geom_tile(size = 10) +
                                       geom_text(aes(dbh_classes, ba_classes,
                                                     label = round(intensity_sd, 2)),
                                                 col="white") +
                                       ggtitle("Intensity st.deviation (non-CC)",
                                               subtitle=.y) +
                                       theme_minimal() +
                                       scale_fill_distiller(palette = "YlOrRd", direction = 1) +
                                       theme(legend.position = "bottom",
                                             axis.text = element_text(angle=45, hjust=1),
                                             strip.text = element_text(size=16),
                                             axis.title = element_text(size=14)) +
                                       xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)")
         ),
         gg_harvest_size = map2(data, name,
                                     ~ ggplot(.x, aes(dbh_classes, ba_classes, fill = size_target)) +
                                       geom_tile(size = 10) +
                                       geom_text(aes(dbh_classes, ba_classes,
                                                     label = round(size_target_num, 2)),
                                                 col="white") +
                                       ggtitle("Size-target in harvest",
                                               subtitle=.y) +
                                       theme_minimal() +
                                       scale_fill_brewer(palette = "Set2", direction = 1) +
                                       theme(legend.position = "bottom",
                                             axis.text = element_text(angle=45, hjust=1),
                                             strip.text = element_text(size=16),
                                             axis.title = element_text(size=14)) +
                                       xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)")
         ),
         gg_n_plot = map2(data, name,
                          ~ ggplot(.x, aes(dbh_classes, ba_classes, fill = n_obs_cell)) +
                            geom_tile(size = 10) +
                            geom_text(aes(dbh_classes, ba_classes,
                                          label = round(n_obs_cell, 2)),
                                      col="black") +
                            ggtitle("Number of plots",
                                    subtitle=.y) +
                            theme_minimal() +
                            scale_fill_distiller(palette = "BuGn", direction = 1) +
                            theme(legend.position = "bottom",
                                  axis.text = element_text(angle=45, hjust=1),
                                  strip.text = element_text(size=16),
                                  axis.title = element_text(size=14)) +
                            xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)")
         ),
         gg_n_harvest = map2(data, name,
                          ~ ggplot(.x, aes(dbh_classes, ba_classes, fill = n_harvest_cell)) +
                            geom_tile(size = 10) +
                            geom_text(aes(dbh_classes, ba_classes,
                                          label = round(n_harvest_cell, 2)),
                                      col="black") +
                            ggtitle("Number of harvest events",
                                    subtitle=.y) +
                            theme_minimal() +
                            scale_fill_distiller(palette = "BuGn", direction = 1) +
                            theme(legend.position = "bottom",
                                  axis.text = element_text(angle=45, hjust=1),
                                  strip.text = element_text(size=16),
                                  axis.title = element_text(size=14)) +
                            xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)")
                          
         ),
         gg_groups = map2(data, name,
                             ~ ggplot(.x, aes(dbh_classes, ba_classes, fill = factor(group))) +
                               geom_tile(size = 10) +
                               geom_text(aes(dbh_classes, ba_classes,
                                             label = group),
                                         col="black") +
                               ggtitle("Grouping of cells",
                                       subtitle=.y) +
                               theme_minimal() +
                               # scale_fill_brewer(palette = "BuGn", direction = 1) +
                               theme(legend.position = "none",
                                     axis.text = element_text(angle=45, hjust=1),
                                     strip.text = element_text(size=16),
                                     axis.title = element_text(size=14)) +
                               xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)")) 
         ) 
         


# gg_prob_lst %>%
#   filter(country == "France" & cluster_kmeans == 7 & species == "Conifer") %>%
#   with(print(gg_groups))

# i <- 8
# gg_prob_lst$gg_harvest_prob[[i]] +
#   gg_prob_lst$gg_harvest_CCprob[[i]] +
#   gg_prob_lst$gg_harvest_intensity[[i]] +
#   gg_prob_lst$gg_harvest_intensitySD[[i]] +
#   gg_prob_lst$gg_harvest_size[[i]] +
#   gg_prob_lst$gg_n_plot[[i]] +
#   gg_prob_lst$gg_n_harvest[[i]] +
#   gg_prob_lst$gg_groups[[i]] +
#   plot_layout(ncol = 4)

# pdf(file = "./outputs/figures/harvest_matrix_nplots.pdf")
# print(gg_prob_lst$gg_n_plot)
# dev.off()

pdf(file = paste0("./outputs_lpjg2harvest//figures/harvest_matrices_",id_text, "_", fl_date, ".pdf"), width = 16, height = 12)
for(i in 1:nrow(gg_prob_lst)) {
  print(i)
  print(gg_prob_lst$gg_harvest_prob[[i]] +
    gg_prob_lst$gg_harvest_CCprob[[i]] +
    gg_prob_lst$gg_harvest_intensity[[i]] +
    gg_prob_lst$gg_harvest_intensitySD[[i]] +
    gg_prob_lst$gg_harvest_size[[i]] +
    gg_prob_lst$gg_n_plot[[i]] +
    gg_prob_lst$gg_n_harvest[[i]] +
    gg_prob_lst$gg_groups[[i]] +
    plot_layout(ncol = 4))
}
dev.off()


# figure for grouping cells with few obs
(gg_prob_lst$gg_n_plot[[6]] + 
    guides(fill=guide_colourbar(title="n")) ) +
  gg_prob_lst$gg_groups[[6]]
ggsave("./outputs_lpjg2harvest//figures/example_cellGrouping_n_obs.png",
       width = 10, height = 6.5)

# Write RDS file --------------------------------------------------------

flname_rds <- paste0("./outputs_lpjg2harvest//harvest_lookup_clusters_", id_text, "_", fl_date, ".rds")

write_rds(harvest_lookup_groupPerCell, file = flname_rds)

# Write LPJG input files --------------------------------------------------
lastCol <- paste0( "D", lastClass$d, "_BA", lastClass$ba)

coords_halfdegree <- census_stats_final %>% 
  select(country, latitude, longitude, forest_area_rep) %>%
  mutate(lat05 = plyr::round_any(latitude, .5, floor) + .25,
         lon05 = plyr::round_any(longitude, .5, floor) + .25,
         lat = round(latitude),
         lat = ifelse(latitude%%1 == 0.5, ceiling(latitude), lat),
         lon = round(longitude),
         lon = ifelse(longitude%%1 == 0.5, ceiling(longitude), lon)) %>% 
  select(!any_of(c("latitude", "longitude"))) %>%
  group_by(country, lat05, lon05, lat, lon) %>%
  summarise(forest_area_rep_sum = sum(forest_area_rep),
            n_plots = n()) %>%
  # distinct()  #%>%
  left_join(clusters %>% select(lat, lon, country, cluster_kmeans),
            by = c("lat", "lon", "country")) 

probability_lookup_wide <- harvest_lookup_groupPerCell %>%
  select(country, cluster_kmeans, species, dbh_classes, ba_classes,
         probability, p_clearcut, intensity_mean, intensity_sd, size_target_num) %>%
  rename(p_harvest = probability, 
         size_target = size_target_num) %>%
  pivot_longer(cols = p_harvest:size_target) %>%
  mutate(dbh_limit  = word(gsub(pattern = "[", fixed = TRUE, replacement = "", x = as.character(dbh_classes)), 1, sep=","),
         ba_limit = word(gsub(pattern = "[", fixed = TRUE, replacement = "", x = as.character(ba_classes)), 1, sep=","),
         dbh_classes = paste0("D", dbh_limit),
         ba_classes = paste0("BA", ba_limit)) %>%
  filter(as.numeric(ba_limit) <= lastClass$ba) %>% # this defined by the largest lower-ba thold of all groups
  filter(as.numeric(dbh_limit) <= lastClass$d) %>% # this defined by the largest lower-d thold of all groups
  select(!any_of(c("dbh_limit", "ba_limit"))) %>%
  group_by(country, cluster_kmeans, species, name) %>%
  nest() %>%
  mutate(data_wide = map(data, ~pivot_wider(., names_from = dbh_classes:ba_classes,
                                            values_from = value))) %>%
  select(!data) %>%
  unnest(cols = data_wide) %>%
  group_by(country, cluster_kmeans) %>%
  nest() %>%
  left_join(coords_halfdegree) %>%
  unnest(data) %>%
  select(country, cluster_kmeans, species, name, lon05, lat05, forest_area_rep_sum, n_plots, D0_BA0:I(lastCol))

# check if cell duplicates (should be empty tibble)
probability_lookup_wide %>%
  arrange(country, lon05, lat05, species, name) %>%
  group_by(country, lon05, lat05, species, name) %>%
  mutate(n_cell = n()) %>%
  select(country, lat05, lon05, species, name, n_cell) %>%
  filter(n_cell > 1)
  # with(summary(n_cell))

# if multiple countries in one cell, take the one with plots representing more forest area 
lookup_filtered <- probability_lookup_wide %>%
  group_by(name, species, lat05, lon05) %>%
  # mutate(n_countries = n()) %>% filter(n_countries > 1) %>%
  arrange(name, species, lat05, lon05, desc(forest_area_rep_sum)) %>%
  slice_head(n=1) %>%
  select(!any_of(c("forest_area_rep_sum", "n_plots"))) %>%
  ungroup()

# any NAs in any columns? - should be all FALSE
summary(apply(lookup_filtered, 2, function(x) any(is.na(x)))) 

# write RDS file
# fl_name_inputRDS <- "./outputs_lpjg2harvest/harvest_inputs_lpjg_preFormatting_08-11-24.rds"
fl_name_inputRDS <- paste0("./outputs_lpjg2harvest/harvest_inputs_lpjg_preFormatting_",fl_date, ".rds")

write_rds(lookup_filtered, file = fl_name_inputRDS)

# write LPJG inputs
df_writeOut <- lookup_filtered %>%
  select(!any_of(c("country", "cluster_kmeans"))) %>%
  arrange(lon05, lat05) %>%
  rename(lon = lon05,
         lat = lat05) %>%
  mutate(across(D0_BA0:I(lastCol), ~format(.x,  scientific = FALSE, digits=7) )) %>%
  group_by(species, name) %>% 
  nest() %>%
  mutate(out_filename = paste0(out_dir, name, "_", species, ".txt") )

walk2(df_writeOut$data, df_writeOut$out_filename,
      ~ write.table(.x, file = .y,
                    row.names = FALSE, quote = FALSE, sep="\t"))

# print details to file
# from Mats: What I would like alongside the input files themselves is: 
# - D and BA first bin start value
# - bin size
# - number of bins and alternatively:
# - if there are round-up bins after the last regularly sized bins.

d_bins <- unique(sapply(strsplit(colnames(lookup_filtered %>%
                                            ungroup() %>% 
                                            select(starts_with("D"))),
                                 split="_"), "[[", 1))

ba_bins <- unique(sapply(strsplit(colnames(lookup_filtered %>%
                                            ungroup() %>% 
                                            select(starts_with("D"))),
                                 split="_"), "[[", 2))

fileConn <- file(paste0(out_dir, "00_README_details.txt"), open = "w")
writeLines(
  c("# Details of the harvest input files"),
  fileConn)
writeLines("",  fileConn)
writeLines(
  "D first bin start value: 0",
  fileConn)
writeLines(
  "BA first bin start value: 0",
  fileConn)
writeLines(
  paste("D bin size:", ifelse(breaks_small, 5, 10), "cm"),
  fileConn)
writeLines(
  paste("BA bin size:", ifelse(breaks_small, 5, 10), "m2/ha"),
  fileConn)
writeLines(
  paste("Number of D bins:", length(d_bins)),
  fileConn)
writeLines(
  paste("Number of BA bins:", length(ba_bins)),
  fileConn)

writeLines(
  paste("Largest bins (for both BA and D) contain all values larger than this:", lastBinRoundUp),
  fileConn)

close(fileConn)



# # Compare old and new -----------------------------------------------------
# 
# cols1 <- c("country" ,"cluster_kmeans", "species", "dbh_classes", "ba_classes",
#            "probability", "p_clearcut", "intensity_mean", "intensity_sd", "size_target_num",
#            "n_obs_cell", "n_obs", "group")
# 
# head(harvest_lookup_groupPerCell)
# harvest_lookup_groupPerCell %>% 
#   select()
# 
# harvest_lookup_old <- read_rds("./outputs/harvest_lookup_clusters_fromAnnualSmall_weights_17-06-24.rds")
# 
# lookups_join <- harvest_lookup_groupPerCell %>%
#   select(any_of(cols1)) %>%
#   left_join(harvest_lookup_old %>%select(any_of(cols1)),
#             by = c("country" ,"cluster_kmeans", "species", "dbh_classes", "ba_classes"))
# 
# ggplot(lookups_join, aes(probability.x, probability.y)) + 
#   geom_point() + geom_abline(intercept = 0, slope = 1)
# 
# ggplot(lookups_join, aes(p_clearcut.x, p_clearcut.y)) + 
#   geom_point() + geom_abline(intercept = 0, slope = 1)
# 
# ggplot(lookups_join, aes(intensity_mean.x, intensity_mean.y)) + 
#   geom_point() + geom_abline(intercept = 0, slope = 1)
# 
# ggplot(lookups_join, aes(intensity_sd.x, intensity_sd.y)) + 
#   geom_point() + geom_abline(intercept = 0, slope = 1)
# 
# lookups_join %>% filter(probability.x != probability.y) %>% dim()
# lookups_join %>% filter(p_clearcut.x != p_clearcut.y) %>% dim()
# lookups_join %>% filter(intensity_mean.x != intensity_mean.y) %>% dim()
# lookups_join %>% filter(intensity_sd.x != intensity_sd.y) %>% dim()
# 
# lookups_join %>% filter(p_clearcut.x != p_clearcut.y) %>% dim()
# 
# 
# 
# # number of plots per cell check
# # --> the problem comes from counting pre-harvest and harvest plots VS post-harvest
# #     plots separately in n_obs if they jump to another ba/d class after update!
# #     this is fixed by counting n_obs as sum of ann.id == 1 (i.e., plot is only counted in pre-harv case)
# test_new <- data_annual %>% 
#   mutate(species = ifelse(conifer0, "Conifer", "Broadleaf"),
#          dbh_classes = cut(Dq_mean0/10, breaks = dbh_breaks, right = FALSE),
#          ba_classes = cut(ba0_m2, breaks = ba_breaks, right = FALSE)) %>%
#   filter(country == "Finland" & cluster_kmeans == 4 & species == "Broadleaf" & 
#            dbh_classes == "[10,15)" & ba_classes == "[0,5)") #%>% with(length(unique(tmt.plot.id)))
# 
# test_old <- data_annual_old %>%
#   mutate(country = ifelse(country == "Czech Republic", "Czechia", country),
#          lat = round(latitude),
#          lon = round(longitude)) %>%
#   left_join(clusters %>% 
#               select(lat, lon, country, cluster_kmeans)
#   ) %>% 
#   mutate(species = ifelse(conifer0, "Conifer", "Broadleaf"),
#          dbh_classes = cut(Dq_mean0/10, breaks = dbh_breaks, right = FALSE),
#          ba_classes = cut(ba0_m2, breaks = ba_breaks, right = FALSE)) %>%
#   filter(country == "Finland" & cluster_kmeans == 4 & species == "Broadleaf" & 
#            dbh_classes == "[10,15)" & ba_classes == "[0,5)") # %>% with(length(unique(tmt.plot.id)))
# 
# 
# 
# plotIDs <- setdiff(test_new$tmt.plot.id, test_old$tmt.plot.id)
# 
# test_new %>% filter(tmt.plot.id %in% plotIDs)  %>%
#   select(tmt.plot.id, ann.id, harvest_any, dbh_classes, ba_classes, Dq_mean0, ba0_m2)
# 
# data_annual %>%
#   filter(tmt.plot.id %in% plotIDs) %>%
#   select(tmt.plot.id, ann.id, harvest_any, Dq_mean0, ba0_m2)
# 
# # data_annual_old %>%
# #   filter(tmt.plot.id %in% plotIDs) %>%
# #   select(tmt.plot.id, ann.id, harvest_any, Dq_mean0, ba0_m2)
# 
# test_old %>%
#   filter(ann.id == 1) %>%
#   nrow()
# 
# length(unique(test_old$tmt.plot.id))
# 
# test_old %>%
#   group_by(tmt.plot.id) %>%
#   summarise(any1 = any(ann.id == 1)) %>%
#   filter(!any1)
# 
# test_old %>%
#   filter(tmt.plot.id == "FIN.4610036_6") %>%
#   select(tmt.plot.id, ann.id, harvest_any, Dq_mean0, ba0_m2)
# 
# data_annual %>%
#   filter(tmt.plot.id == "FIN.4610036_6") %>%
#   select(tmt.plot.id, ann.id, harvest_any, Dq_mean0, ba0_m2)
# 
# # # write out file specifying which country covers each cell
# lookup_countries <- lookup_filtered %>%
#   ungroup() %>%
#   select(lon05, lat05, country, cluster_kmeans) %>%
#   distinct()
# 
# 
# write.csv(lookup_countries, file = "./data/processed/gridcell_country_cluster.csv" )

