# Visualise harvest matrices and clusters
# (and write out cleaned up files of the harvest set-up to be shared with collabs/with the paper)

library(tidyverse)
library(sf)
library(dplyr)
library(viridis)
library(ggplot2)
library(patchwork)
library(grid)

setwd("/scratch/project_2008416/lpjg_harvest")

load("../data_and_bits/basemaps_europe_2025.RData", verbose = TRUE)

# id_text <- "cutTails_"

# function for creating the grid cells 
# (from https://github.com/sussesu/LPJG_harvest_simulations/blob/main/src/create_grid.R)

create_grid <- function(data, coords, cellsize = 0.5, crs = "EPSG:4326") {
  
  map_data_wgs <- sf::st_as_sf(data, 
                               coords=coords,
                               crs=crs,
                               remove=FALSE) 
  
  grid_geometries <- sf::st_make_grid(
    sf::st_bbox(map_data_wgs) + 
      c(-cellsize/2, -cellsize/2,
        cellsize/2, cellsize/2),
    what="polygons", cellsize=cellsize)
  
  grid_out <- data.frame(id = 1:length(grid_geometries)) %>%
    mutate(geometry = grid_geometries) %>%
    sf::st_as_sf(crs=crs) %>%
    sf::st_join(map_data_wgs)
  
  return(grid_out)
}

# projection def
proj_lambert_conic <- "+proj=lcc +lat_1=43 +lat_2=62 +lat_0=30 +lon_0=10 +x_0=0 +y_0=0 +ellps=intl +units=m no_defs"

# Cluster map ----
harvest_grid <- readRDS("./data/processed/harvest_clusters_07-11-24.rds")

# Extrapolated cluster map (from 08b_extrapolate...), to get the country-divided grid cell polygons
harvest_grids_panE <- readRDS("./outputs_lpjg2harvest/panEurope_extrapolation_fmapOnly6_04-12-24.rds")

harvest_grid_wBorders <- harvest_grids_panE$grid_nn_details %>%
  select(id, X, Y, country, cluster_kmeans, cluster_type, geom) %>%
  mutate(cell_area = as.numeric(st_area(geom))*1e-6)

countryshapes <- st_read("./data/countries_EUROSTAT/CNTR_RG_20M_2020_3035.shp/CNTR_RG_20M_2020_3035.shp")

countryshapes <- countryshapes %>%
  # filter(NAME_ENGL %in% harvest_grid_wBorders$country) %>%
  st_cast(to = "POLYGON") %>%
  mutate(area = as.numeric(st_area(geometry))*1e-6) %>%
  filter(area > 100)

# clusters (and harvest inputs) in the final grid cell resolution (0.5)
harvest_inputs <- readRDS("./outputs_lpjg2harvest/harvest_inputs_lpjg_preFormatting_08-11-24.rds")

# # write only clusters to file
# harvest_grid %>%
#   select(lat, lon, country, cluster_kmeans) %>%
#   write_csv("./data/processed/harvest_clusters_07-11-24_clean.csv")

# # write harvest_grid as a csv file
# harvest_grid %>%
#   write_csv("./data/processed/harvest_clusters_07-11-24_wStats_clean.csv")

### WGS-84 ---
map_extent <- harvest_grid %>%
  ungroup() %>%
  filter(!is.na(harvest_pros)) %>%
  summarize(X_min = min(lon) - 1,
            X_max = max(lon) + 1,
            Y_min = min(lat) - 1,
            Y_max = max(lat) + 1)


harvest_grid_pol <- create_grid(harvest_grid,
                            coords = c("lon", "lat"), 
                            crs = "EPSG:4326",
                            cellsize = 1)

basemap + geom_sf(data = harvest_grid_pol 
                  %>% filter(!is.na(harvest_pros)), 
                  aes(fill = factor(cluster_kmeans))) +
  coord_sf(ylim = c(map_extent$Y_min, map_extent$Y_max),
           xlim = c(map_extent$X_min, map_extent$X_max))


### Projected ----
harvest_grid_proj <- harvest_grid_pol %>%
  st_transform(crs = proj_lambert_conic)


map_extent_proj <- harvest_grid_proj %>%
  ungroup() %>%
  filter(!is.na(harvest_pros)) %>%
  st_coordinates(harvest_grid_proj) %>%
  as.data.frame() %>%
  summarize(X_min = min(X) - 1,
            X_max = max(X) + 1,
            Y_min = min(Y) - 1,
            Y_max = max(Y) + 1)

harvest_grid_proj <- harvest_grid_proj %>%
  # filter(n_plots > 20) %>%
  filter(!is.na(cluster_kmeans)) %>%
  group_by(lat, lon) %>%
  mutate(n_countries = n_distinct(country),
         max_plots = max(n_plots),
         keep = case_when(
           n_countries == 1 ~ TRUE,
           n_countries > 1 & n_plots == max_plots ~ TRUE,
           TRUE ~ FALSE
         ))  %>%
  filter(keep)

gg_clustmap <- basemap_proj + geom_sf(data = harvest_grid_proj, 
                      aes(fill = factor(cluster_kmeans)), alpha = 0.7) +
  geom_sf_text(data = harvest_grid_proj, 
               aes(label = cluster_kmeans), 
               inherit.aes = FALSE,
               size = 2.5, alpha = 0.7) +
  coord_sf(ylim = c(map_extent_proj$Y_min, map_extent_proj$Y_max),
           xlim = c(map_extent_proj$X_min, map_extent_proj$X_max)) +
  # scale_fill_viridis_d(option = "viridis") +
  # scale_fill_brewer(palette = "Dark2") +
  theme(axis.title = element_blank(),
        legend.position = "bottom") 

gg_clustmap
# ggsave(file = paste0("./outputs_lpjg2harvest//figures/harvest_cluster_map_proj_", fl_date, ".png"),
#        width = 5.5, height = 7.5, unit = "in")

# st_write(harvest_grid_proj, paste0("./outputs/harvest_grid_project_", fl_date, ".gpkg"))
# st_write(harvest_grid_pol, paste0("./outputs/harvest_grid_", fl_date, ".gpkg"))
st_write(harvest_grid_pol %>%
           select(lat, lon, country, cluster_kmeans, geometry)
         , paste0("./outputs/harvest_grid_clean_", fl_date, ".gpkg"))


# with the country borders

full_grid_area <- harvest_grid_proj %>%
  ungroup() %>%
  select(lat, lon, geometry) %>%
  distinct() %>%
  mutate(area_full = as.numeric(st_area(geometry))*1e-6) %>%
  left_join(harvest_grid_wBorders %>% 
              st_drop_geometry() %>%
              select(X, Y, cluster_kmeans , cell_area), 
            by = c(lon = "X", lat = "Y")) %>%
  mutate(area_from_full = cell_area /area_full)


gg_clustmap_wBorders <- basemap_proj + 
  geom_sf(data = harvest_grid_wBorders %>% filter(!is.na(cluster_kmeans)), 
          aes(fill = factor(cluster_kmeans)), alpha = 0.7)  +
  geom_sf(data = countryshapes, fill = NA, col = "gray30", lwd = 0.1) +
  geom_sf_text(data = full_grid_area %>% 
                 filter(!is.na(cluster_kmeans)) %>%
                 filter(area_from_full > 0.5)
               , 
               aes(label = cluster_kmeans), 
               inherit.aes = FALSE,
               size = 2.5, alpha = 0.7) +
  coord_sf(ylim = c(map_extent_proj$Y_min, map_extent_proj$Y_max),
           xlim = c(map_extent_proj$X_min, map_extent_proj$X_max)) +
  theme(axis.title = element_blank(),
        legend.position = "bottom") 

gg_clustmap_wBorders

# Cluster stats -----------------------------------------------------------

vars_4clustering <- c("harvest_percent_ba_mean",
                      "harvest_pros",
                      "ba_perc_HARVEST",
                      "harvest_p_0_25",
                      "harvest_above_p",
                      "harvest_below_p",
                      "ba0_q90"
)

vars_4clustering %in% colnames(harvest_grid)

neat_names <- as.data.frame(rbind(c("harvest_percent_ba_mean", "Intensity"),
                                  c("harvest_pros", "Frequency"),
                                  c("ba_perc_HARVEST", "HarvestRate"),
                                  c("harvest_p_0_25", "%Low-intensity"),
                                  c("harvest_above_p", "%Above"),
                                  c("harvest_below_p", "%Below"),
                                  c("ba0_q90", "BasalArea")))
colnames(neat_names) <- c("name", "neat_name")
neat_names$neat_name <- factor(neat_names$neat_name, levels = c("HarvestRate",
                                                                "Frequency",
                                                                "Intensity",
                                                                "%Low-intensity",
                                                                "%Above",
                                                                "%Below",
                                                                "BasalArea"))


harvest_stats_long <- harvest_grid %>%
  # mutate_at(vars(harvest_percent_ba_av :harvest_p_75_100), ~replace_na(., 0)) %>%
  pivot_longer(cols = vars_4clustering) %>%
  left_join(neat_names) %>%
  group_by(neat_name) %>%
  mutate(value_scaled = scale(value))

gg_clust_boxplot <- harvest_stats_long %>% 
  ggplot(aes(cluster_kmeans, value_scaled, fill = factor(cluster_kmeans))) +
  geom_hline(yintercept = 0, lty=2) +
  geom_boxplot(outlier.size = 0.5)  +
  scale_x_continuous(breaks=1:7) +
  # scale_fill_brewer(palette = "Dark2") +
  # scale_fill_viridis_d(option = "magma") +
  facet_wrap(neat_name ~ ., ncol = 2) +
  # coord_cartesian(ylim = c(0, 2)) +
  ylab("Value (scaled)") + xlab("Cluster")  + 
  guides(fill=guide_legend(title="Cluster")) +
  theme_bw() +
  theme(legend.position = "none") 


# combine with map
(gg_clustmap + 
    guides(fill = guide_legend(nrow = 7, title="Cluster:")) )  + 
  (gg_clust_boxplot  + guides(fill="none")) +
  plot_layout(widths = c(0.6, 0.4), guides = "collect")  & 
  theme(legend.position = 'right')

# ggsave(paste0("./outputs_lpjg2harvest//figures/clusters_maps_and_stats_", fl_date,".png"), 
#        width = 8, height = 6)

# combine with map
(gg_clustmap_wBorders + 
    guides(fill = guide_legend(nrow = 7, title="Cluster\n(harvest\nregion):")) )  + 
  (gg_clust_boxplot  + guides(fill="none")) +
  plot_layout(widths = c(0.6, 0.4), guides = "collect")  & 
  theme(legend.position = 'right')

ggsave(paste0("./outputs_lpjg2harvest//figures/clusters_maps_and_stats_wBorders_", fl_date,".png"),
       width = 8, height = 6)

# # Stat maps with Ireland ----
# 
# map_theme <- theme(legend.position = "bottom",
#                    strip.text = element_text(vjust=0.5),
#                    panel.border = element_rect(fill=NA, colour="gray50"),
#                    axis.title = element_blank())
# 
# map_guide <- guide_colourbar(
#   direction = "horizontal",
#   title.position = "top",
#   label.hjust = 0,
#   label.position = "bottom",
#   label.theme = element_text(angle = 0, size=8),
#   barwidth = 10, barheight = 0.5)
# map_guide_FREQ <- map_guide
# map_guide_FREQ$title <- "% of plots harvested per year"
# 
# ggmap_FREQ <- basemap_proj +
#   geom_sf(data = harvest_grid_proj, aes(fill = harvest_pros *100))  +
#   scale_fill_viridis(direction=-1, na.value = "white", guide = map_guide_FREQ,
#                      option="mako")  +
#   coord_sf(ylim = c(map_extent_proj$Y_min, map_extent_proj$Y_max),
#            xlim = c(map_extent_proj$X_min, map_extent_proj$X_max))  +
#   ggtitle("A. Frequency of harvest events") +
#   map_theme
# 
# 
# ## intensity
# map_guide_INT <- map_guide
# map_guide_INT$title <- "Average %BA removed in plot"
# ggmap_INT <- basemap_proj +
#   geom_sf(data = harvest_grid_proj %>% filter(!is.na(harvest_pros)),
#                                               aes(fill = harvest_percent_ba_mean))  +
#   scale_fill_viridis(direction=-1, na.value = "white", guide = map_guide_INT,
#                      option="mako")  +
#   coord_sf(ylim = c(map_extent_proj$Y_min, map_extent_proj$Y_max),
#            xlim = c(map_extent_proj$X_min, map_extent_proj$X_max)) +
#   ggtitle("B. Intensity of harvest events") +
#   map_theme
# 
# ggmap_FREQ + ggmap_INT
# 
# ggplot(harvest_grid_proj %>% filter(n_plots >= 20), aes(harvest_percent_ba_mean, harvest_pros * 100)) +
#   geom_point(col = "gray80", size = 2) +
#   geom_point(data = harvest_grid_proj %>% filter(country == "Ireland"),
#              aes(harvest_percent_ba_mean, harvest_pros * 100, 
#                  col = ba_perc_HARVEST*100), inherit.aes = FALSE,
#              size = 2) +
#   scale_color_gradientn(colors = viridis_pal(direction=-1, option = "mako")(9), limits=c(0, 6.13)) +
#   theme_bw() +
#   ylab("Frequency") + xlab("Intensity") +
#   theme(legend.position = "none",
#         plot.margin = margin(t = 5, r = 10, b = 10, l = 5, unit = "pt"),
#         strip.background=element_rect(fill="white"),
#         strip.text = element_text(colour="black"),
#         panel.grid.minor = element_blank())
  

# Harvest grids -----------------------------------------------------------

# harvest_lookup_groupPerCell <- readRDS("./outputs_lpjg2harvest//harvest_lookup_clusters_fromAnnualSmall_weights_17-06-24.rds")
harvest_lookup_groupPerCell <- readRDS("./outputs_lpjg2harvest//harvest_lookup_clusters_wNIR_08-11-24.rds")


harvest_lookup_groupPerCell <- harvest_lookup_groupPerCell %>%
  filter(dbh_lower <= 60) %>%
  filter(ba_lower <= 60) %>%
  filter(dbh_lower >= 10)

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
                                  # geom_text(aes(dbh_classes, ba_classes,
                                  #               label = round(probability, 2)),
                                  #           col="white") +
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
                                    # geom_text(aes(dbh_classes, ba_classes,
                                    #               label = round(p_clearcut, 2)),
                                    #           col="white") +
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
                                       # geom_text(aes(dbh_classes, ba_classes,
                                       #               label = round(intensity_mean, 2)),
                                       #           col="white") +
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
                                         # geom_text(aes(dbh_classes, ba_classes,
                                         #               label = round(intensity_sd, 2)),
                                         #           col="white") +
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
                                  # geom_text(aes(dbh_classes, ba_classes,
                                  #               label = round(size_target_num, 2)),
                                  #           col="white") +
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
                            # geom_text(aes(dbh_classes, ba_classes,
                            #               label = round(n_obs_cell, 2)),
                            #           col="black") +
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
                               # geom_text(aes(dbh_classes, ba_classes,
                               #               label = round(n_harvest_cell, 2)),
                               #           col="black") +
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
                            # geom_text(aes(dbh_classes, ba_classes,
                            #               label = group),
                            #           col="black") +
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


# gg_prob_lst$gg_harvest_prob[[34]]
# gg_prob_lst$gg_harvest_prob[[34]]
# gg_prob_lst$gg_n_plot[[34]]

gg_POL_prob <- (gg_prob_lst %>% filter(country == "Poland" & cluster_kmeans == 3 & species == "Conifer") %>%
  pull(gg_harvest_prob))[[1]]

gg_POL_CCprob <- (gg_prob_lst %>% filter(country == "Poland" & cluster_kmeans == 3 & species == "Conifer") %>%
  pull(gg_harvest_CCprob))[[1]]

gg_POL_int <- (gg_prob_lst %>% filter(country == "Poland" & cluster_kmeans == 3 & species == "Conifer") %>%
  pull(gg_harvest_intensity))[[1]]

gg_POL_intSD <- (gg_prob_lst %>% filter(country == "Poland" & cluster_kmeans == 3 & species == "Conifer") %>%
  pull(gg_harvest_intensitySD))[[1]]

gg_POL_size <- (gg_prob_lst %>% filter(country == "Poland" & cluster_kmeans == 3 & species == "Conifer") %>%
  pull(gg_harvest_size))[[1]]

gg_POL_prob

(gg_POL_prob + theme(axis.title.x = element_blank())) + 
  (gg_POL_CCprob  + theme(axis.title.x = element_blank(),
                          axis.title.y = element_blank(),
                          axis.text.y = element_blank())) +
  (gg_POL_int + theme(axis.title.y = element_blank(),
                      axis.text.y = element_blank())) + 
  (gg_POL_intSD  + theme(axis.title.x = element_blank(), 
                         axis.title.y = element_blank(),
                         axis.text.y = element_blank())) + 
  (gg_POL_size  + theme(axis.title.x = element_blank(), 
                        axis.title.y = element_blank(),
                        axis.text.y = element_blank())) +
  plot_layout(ncol = 5) &
  theme(legend.title = element_blank(),
        axis.title = element_text(size = 10),
        title = element_text(size = 8)) 
# ggsave("./outputs/figures/lookup_examples_poland.png",
#        width = 10, height = 4)


### For example sites ----
clusterCell <- harvest_inputs %>% 
  select(country, lon05, lat05, cluster_kmeans) %>% 
  distinct()

fl_locations <- "./data/site_simulations/locations_sitesimulations.txt"
locations <- read_table(fl_locations)

locations$country <- c("Finland", "Sweden", "Poland", "Germany", "France", "Switzerland", "Spain", "Spain")
locations$species <- c("Conifer", "Conifer", "Conifer", "Broadleaf", "Conifer", "Conifer", "Broadleaf", "Broadleaf")

locations <- locations %>%
  filter(location %in% c("N-Sweden", "S-Finland", "Poland", "Germany", "S-Switzerland", "NW-Spain")) %>%
  rename(cluster_kmeans = cluster) %>%
  arrange(desc(lat)) %>%
  mutate(letter = paste0(LETTERS[1:6], "."))  %>%
  #update cluster numbers (after new clustering)
  select(!cluster_kmeans) %>%
  left_join(clusterCell, by = c(lon = "lon05", lat = "lat05", country = "country")) %>%
  select(lon, lat, cluster_kmeans, location, country, species, letter)


#### remake plots with edited details ----
limits_prob <- max(harvest_lookup_groupPerCell$probability)
limits_cc <- max(harvest_lookup_groupPerCell$p_clearcut)
limits_int <- max(harvest_lookup_groupPerCell$intensity_mean)
limits_intSd <- max(harvest_lookup_groupPerCell$intensity_sd)

formulate_classes <- function(classes) {
  classes_out <- gsub("[", "", classes, fixed = TRUE)
  classes_out <- gsub(")", "", classes_out, fixed = TRUE)
  classes_out <- gsub(",", "-", classes_out, fixed = TRUE)
  classes_levels <- unique(classes_out)
  classes_levels_order <- as.numeric(sapply(strsplit(classes_levels, "-"), "[", 1))
  classes_levels_df <- data.frame(class = classes_levels,
                                  num_value = classes_levels_order) %>%
    arrange(num_value)
  classes_out <- factor(classes_out, levels = classes_levels_df$class)
  return(classes_out)
}

# table(formulate_classes(harvest_lookup_groupPerCell$dbh_classes)) #test the function

cols_size <- brewer.pal(3, name = "Set2")
names(cols_size) <- c("above", "uniform", "below")

gg_prob_sites <- harvest_lookup_groupPerCell %>%
  filter(ba_lower < lastClass$ba & dbh_lower < lastClass$d) %>%
  mutate(size_target = factor(size_target, levels = c("above", "uniform", "below")),
         dbh_classes = formulate_classes(dbh_classes),
         ba_classes = formulate_classes(ba_classes)) %>%
  group_by(cluster_kmeans, country, species) %>%
  nest() %>%
  mutate(name = paste(country, cluster_kmeans, species, sep=", "),
         gg_harvest_prob = map2(data, name,
                                ~ ggplot(.x, aes(dbh_classes, ba_classes, fill = probability)) +
                                  geom_tile(size = 10) +
                                  ggtitle("P(Harvest)") +
                                  theme_minimal() +
                                  scale_fill_distiller(palette = "YlOrRd", direction = 1,
                                                       limits = c(0, limits_prob)) +
                                  theme(legend.position = "none",
                                        axis.title.x = element_blank(),
                                        axis.title.y = element_blank(),
                                        axis.text.y = element_blank(),
                                        axis.text.x = element_blank(),
                                        title = element_blank()
                                        ) +
                                  xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)")  +
                                  guides(fill=guide_colourbar(title.position = "top", title = "P(harvest)"))
         ),
         gg_harvest_CCprob = map2(data, name,
                                  ~ ggplot(.x, aes(dbh_classes, ba_classes, fill = p_clearcut)) +
                                    geom_tile(size = 10) +
                                    ggtitle("P(Clear cut)") +
                                    theme_minimal() +
                                    scale_fill_distiller(palette = "YlOrRd", direction = 1,
                                                         limits = c(0, limits_cc)) +
                                    theme(legend.position = "none",
                                          axis.title.x = element_blank(),
                                          axis.title.y = element_blank(),
                                          axis.text.y = element_blank(),
                                          axis.text.x = element_blank(),
                                          title = element_blank()
                                      ) +
                                    xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)")  +
                                    guides(fill=guide_colourbar(title.position = "top", title = "P(clear cut)"))
         ),
         gg_harvest_intensity = map2(data, name,
                                     ~ ggplot(.x, aes(dbh_classes, ba_classes, fill = intensity_mean)) +
                                       geom_tile(size = 10) +
                                       ggtitle("Intensity\n(mean)") +
                                       theme_minimal() +
                                       scale_fill_distiller(palette = "YlOrRd", direction = 1,
                                                            limits = c(0, limits_int)) +
                                       theme(legend.position = "none",
                                             axis.title.x = element_blank(),
                                             axis.title.y = element_blank(),
                                             axis.text.y = element_blank(),
                                             axis.text.x = element_blank(),
                                             title = element_blank()
                                             ) +
                                       xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)") +
                                       guides(fill=guide_colourbar(title.position = "top", title = "Int. mean"))
         ),
         gg_harvest_intensitySD = map2(data, name,
                                       ~ ggplot(.x, aes(dbh_classes, ba_classes, fill = intensity_sd)) +
                                         geom_tile(size = 10) +
                                         ggtitle("Intensity\n(st.dev.)") +
                                         theme_minimal() +
                                         scale_fill_distiller(palette = "YlOrRd", direction = 1,
                                                              limits = c(0, limits_intSd)) +
                                         theme(legend.position = "none",
                                               axis.title.x = element_blank(),
                                               axis.title.y = element_blank(),
                                               axis.text.y = element_blank(),
                                               axis.text.x = element_blank(),
                                               title = element_blank()
                                               ) +
                                         xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)") +
                                         guides(fill=guide_colourbar(title.position = "top", title = "Int. st.dev."))
         ),
         gg_harvest_size = map2(data, name,
                                ~ ggplot(.x, aes(dbh_classes, ba_classes, fill = size_target)) +
                                  geom_tile(size = 10, show.legend = TRUE) +
                                  ggtitle("Size-target") +
                                  theme_minimal() +
                                  # scale_fill_brewer(palette = "Set2", direction = 1,
                                  #                   drop = FALSE) +
                                  scale_fill_manual(values = cols_size, drop = FALSE) +
                                  theme(legend.position = "none",
                                        axis.title.x = element_blank(),
                                        axis.title.y = element_blank(),
                                        axis.text.y = element_blank(),
                                        axis.text.x = element_blank(),
                                        title = element_blank()
                                        ) +
                                  xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)") +
                                  guides(fill=guide_legend(direction = "vertical", title = "Size-target"))
         )
  )



### put together ----

gg_sites <- locations %>%
  left_join(gg_prob_sites) 

# gg_rownames <- map2(gg_sites$name, gg_sites$letter,
#                       function(x, y) {
#                         wrap_elements(panel = textGrob(paste(y, x), rot=90)) } )

# gg_rownames <- map(gg_sites$letter,
#                     function(x) {
#                       wrap_elements(panel = textGrob(x)) } )

gg_rownames <- map2(gg_sites$letter, 
                    ifelse(gg_sites$country == "Switzerland",  "Switzer-\nland", gg_sites$country),
                   function(x, y) {
                     wrap_elements(panel = textGrob(paste0(x, "\n",y),
                                                    gp=gpar(fontsize=10))) } )

gg_sites$gg_rownames <- gg_rownames

gg_sites_long <- gg_sites %>%
  select(!data) %>%
  # filter(country %in% c("Finland", "Poland"))  %>%
  pivot_longer(cols = gg_harvest_prob:gg_rownames,
               names_to = "ggname") %>%
  filter(ggname %in% c("gg_rownames",
                       "gg_harvest_prob",
                       "gg_harvest_CCprob",
                       "gg_harvest_intensity",
                       "gg_harvest_intensitySD",
                       "gg_harvest_size")) %>%
  mutate(ggname = factor(ggname, levels = c("gg_rownames",
                                            "gg_harvest_prob",
                                            "gg_harvest_CCprob",
                                            "gg_harvest_intensity",
                                            "gg_harvest_intensitySD",
                                            "gg_harvest_size"))) %>%
  arrange(letter, ggname)
  # arrange(ggname)



# edit axis texts and labels
for(i in 1:nrow(gg_sites_long)) { 
  print(i)
  # add y labels if first column
  if(gg_sites_long$ggname[i] == "gg_harvest_prob") {
    gg_sites_long$value[[i]] <- gg_sites_long$value[[i]] +
      theme(axis.text.y = element_text())
  }
  # add texts to the first row
  if(gg_sites_long$letter[i] == "A.") {
    gg_sites_long$value[[i]] <- gg_sites_long$value[[i]] +
      theme(title = element_text(size = 10))
  }
  # add x texts and legends to the last row
  if(gg_sites_long$letter[i] == "F.") {
    gg_sites_long$value[[i]] <- gg_sites_long$value[[i]] +
      theme(axis.text.x = element_text(angle = 90),
            legend.position = "bottom",
            legend.key.width=unit(10,"points"),
            legend.key.height = unit(5, "points"))
            # legend.text = element_text(angle = 45, hjust = 1) )
    if(gg_sites_long$ggname[i] != "gg_harvest_size") {
      gg_sites_long$value[[i]] <- gg_sites_long$value[[i]] +
        theme(legend.text = element_text(angle = 45, vjust = 1))
    }
  }
  # y-axis label to the middle of first column
  if(gg_sites_long$ggname[i] == "gg_harvest_prob" & gg_sites_long$letter[i] == "D.") {
    gg_sites_long$value[[i]] <- gg_sites_long$value[[i]] +
      theme(axis.title.y = element_text(angle = 90, vjust = 3, hjust = -15))
  }
  # x-axis label to the middle of laste row
  if(gg_sites_long$ggname[i] == "gg_harvest_intensity" & gg_sites_long$letter[i] == "F.") {
    gg_sites_long$value[[i]] <- gg_sites_long$value[[i]] +
      theme(axis.title.x = element_text(vjust = -3))
  }
}


# plot
wrap_plots(gg_sites_long$value, ncol = 6, widths = c(0.5, 1, 1, 1, 1, 1)) &
  theme(legend.title = element_text())
ggsave(paste0("./outputs_lpjg2harvest/figures/harvest_matrices_sites_", fl_date,".png"),
       height = 10.5, width = 8)

  # coord_fixed() 
  # theme(legend.position = "none",
  #       axis.title.x = element_blank(),
  #       axis.title.y = element_blank(),
  #       axis.text.y = element_blank(),
  #       axis.text.x = element_blank(),
  #       title = element_blank())
        


# Matrices for FIN & SWE (to MJ) ------------------------------------------

harvest_lookup_groupPerCell %>%
  filter(country %in% c("Finland", "Sweden")) %>%
  select(!(contains("noWeight"))) %>%
  select(country:ba_classes, dbh_lower:ba_upper, group:n_obs, n_harvest, n_harvest_nonCC, n_harvest_cell, 
         probability, p_clearcut:intensity_sd, size_target, size_target_num) %>%
  write_csv(paste0("./outputs_lpjg2harvest/harvest_matrices_FIN_SWE_", fl_date,".csv"))
