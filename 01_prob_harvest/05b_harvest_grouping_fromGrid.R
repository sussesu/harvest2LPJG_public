#################################################################'
##
## Testing clustering based on the 1-degree grid values
##
#################################################################'

.libPaths(c("/projappl/project_2008416/project_rpackages_4.3", .libPaths()))
libpath <- .libPaths()[1]

library(dplyr)
library(tidyr)
library(sf)
library(ggplot2)
library(patchwork)
library(ggcorrplot, lib = libpath)
library(factoextra)
library(cluster)
library(readr)

setwd("/scratch/project_2008416/lpjg_harvest")

# set stuff

thold_n_plot <- 20 #20
thold_n_country <- 500 #300

# read data
grid_wgs <- st_read("./data/grid_1degree_wgs84.gpkg")
# harvest_grid <- read.csv(paste0(data_dir, "ForMMI_processed_files/Grid_results/harvest_grid_05-10-23.csv" ),
#                          row.names = 1)

harvest_grid <- readRDS("./data/processed/harvest_1deg_grid_data_07-11-24.rds") # created in 00_create_harvest... script
# harvest_grid <- read.csv("./data/processed/puhti_weights_2024/harvest_grid_29-05-24.csv",
#                          row.names = 1) # created in formmi_management(puhti-branch)/03f_freq_vs_intensity_MSonly_weights.R


head(harvest_grid)

# order countries by latitude
country_order <- harvest_grid %>%
  group_by(country) %>%
  summarize(mean_lat = mean(lat),
            mean_lon = mean(lon),
            max_lat = max(lat),
            max_lon = max(lon)) %>% 
  mutate(country = as.character(country)) %>%
  arrange(desc(max_lat)) %>%
  pull(country)

harvest_grid <- harvest_grid %>%
  mutate(country = factor(country, levels = country_order))

# Exploration -------------------------------------------------------------
summary(harvest_grid)

vars_4clustering <- c("harvest_percent_ba_mean",
                          "harvest_pros",
                          "ba_perc_HARVEST",
                          "harvest_p_0_25",
                          "harvest_above_p",
                          "harvest_below_p",
                          "ba0_q90"
                          )

vars_4clustering %in% colnames(harvest_grid)

harvest_grid_toPCA <- harvest_grid %>%
  mutate(id = paste0(substr(country, 1, 3), row_number())) %>%
  select(id, lon, lat, country, any_of(vars_4clustering)) %>%
  ungroup()

harvest_grid_toPCA <- replace(harvest_grid_toPCA, is.na(harvest_grid_toPCA), 0)
harvest_grid_toPCA[,vars_4clustering] <- scale(harvest_grid_toPCA[,vars_4clustering])

summary(harvest_grid_toPCA)

countries <- harvest_grid_toPCA %>% 
  pull(country)
summary(harvest_grid_toPCA)

cormat <- cor(harvest_grid_toPCA %>% select(any_of(vars_4clustering)))
ggcorrplot(cormat, type="lower", lab = TRUE)


# PCA ---------------------------------------------------------------------

harv_pca1 <- prcomp(harvest_grid_toPCA %>% select(any_of(vars_4clustering)),
                    center = TRUE,
                    scale = TRUE)

print(harv_pca1)

fviz_eig(harv_pca1)

# png("./outputs/pca_ind_test.png",
#     width=7, height = 7, unit="in", res = 300)
fviz_pca_ind(harv_pca1,
             col.ind = countries #"cos2", # Color by the quality of representation
             # gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07")
)

# dev.off()

gg_pca12 <- fviz_pca_var(harv_pca1,
             col.var = "contrib", # Color by contributions to the PC
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE     # Avoid text overlapping
)

gg_pca34 <- fviz_pca_var(harv_pca1,
             axes=c(3,4),
             col.var = "contrib", # Color by contributions to the PC
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE     # Avoid text overlapping
)



# K-means -----------------------------------------------------------------

## optimal number of clusters
set.seed(123)

# function to compute total within-cluster sum of square
wss <- function(k, df) {
  kmeans(df, k, nstart = 10 )$tot.withinss
}

# Compute and plot wss for k = 1 to k = 15
k.values <- 1:15

# extract wss for 2-15 clusters
wss_values <- sapply(k.values, wss, harvest_grid_toPCA %>% select(any_of(vars_4clustering))) #map_dbl(k.values, wss)

plot(k.values, wss_values,
     type="b", pch = 19, frame = FALSE, 
     xlab="Number of clusters K",
     ylab="Total within-clusters sum of squares")

gap_stat <- clusGap(harvest_grid_toPCA %>% select(any_of(vars_4clustering)),
                    FUN = kmeans, nstart = 25, 
                    K.max = 10, B = 500) 

fviz_gap_stat(gap_stat)


# check clusters

set.seed(123)#539)
kmeans_harv1 <- kmeans(harvest_grid_toPCA %>% select(any_of(vars_4clustering)), centers = 7)

harvest_grid2 <- harvest_grid %>%
  mutate(id = paste0(substr(country, 1, 3), row_number())) %>%
  select(id,
         lat,
         lon,
         country,
         n_plots,
         n_harvest,
         any_of(vars_4clustering)) #%>%
  # filter(harvest_pros > 0) 

harvest_grid2$cluster_kmeans <- kmeans_harv1$cluster

# png(paste0("./outputs/kmeans_test_map_",fl_date,".png"), width=6, height = 4, unit="in", res = 300)
ggplot(harvest_grid2, aes(lon, lat, col = factor(cluster_kmeans), label=cluster_kmeans)) + 
  # geom_point() +
  geom_text(size = 3) +
  # facet_wrap(cluster_kmeans ~ .) +
  theme_classic() +
  coord_fixed()
# dev.off()


gg_cluster_pca12 <- fviz_cluster(kmeans_harv1, data = harvest_grid_toPCA %>% select(any_of(vars_4clustering))) +
  theme_classic()

gg_cluster_pca34 <- fviz_cluster(kmeans_harv1, 
             axes = c(3,4),
             data = harvest_grid_toPCA %>% select(any_of(vars_4clustering))) +
  theme_classic()

# png(paste0("./outputs/kmeans_pca_clusters_", fl_date,".png"), width=12, height = 10, unit="in", res = 300)
gg_pca12 + gg_pca34 +
  gg_cluster_pca12 + gg_cluster_pca34 +
  plot_layout(ncol = 2)
# dev.off()

ggplot(harvest_grid2, aes(cluster_kmeans, fill = factor(cluster_kmeans))) +
  geom_bar() + facet_wrap(country ~ ., ncol = 4) +
  theme_bw() +
  theme(legend.position = "bottom")
# ggsave(paste0("./outputs/clusters_per_country_", fl_date,".png"), width = 7, height = 5)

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

harvest_stats_long <- harvest_grid2 %>%
  # mutate_at(vars(harvest_percent_ba_av :harvest_p_75_100), ~replace_na(., 0)) %>%
  pivot_longer(cols = vars_4clustering) %>%
  left_join(neat_names) %>%
  group_by(neat_name) %>%
  mutate(value_scaled = scale(value))

harvest_stats_long %>% 
  ggplot(aes(factor(cluster_kmeans), value_scaled, fill = factor(cluster_kmeans))) +
  geom_hline(yintercept = 0, lty=2) +
  geom_boxplot() +
  facet_wrap(neat_name ~ ., ncol = 7) +
  # coord_cartesian(ylim = c(0, 2)) +
  theme_bw() +
  theme(legend.position = "none")
# ggsave(paste0("./outputs/clusters_stats_by_variable_", fl_date,".png"), width = 7, height = 5)
# ggsave(paste0("./outputs/clusters_stats_by_variable_", fl_date,".png"), width = 7, height = 2.5)



harvest_stats_long %>% 
  ggplot(aes(name, value_scaled, fill = name)) +
  geom_hline(yintercept = 0) +
  geom_boxplot() +
  facet_wrap(cluster_kmeans ~ ., ncol = 7) +
  # coord_cartesian(ylim = c(0, 2)) +
  theme_bw() +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle=90, hjust = 1, vjust = 0.5))
# ggsave(paste0("./outputs/clusters_stats_by_cluster_", fl_date, ".png"), width = 9, height =4)
  


# Cluster clean-up --------------------------------------------------------
# i.e. reducing noise from 

## Plot-level n_plot thold ----

find_nbours8 <- function(lat, lon) {
  nbours <- rbind(c(lon = lon-1, lat = lat+1),
                       c(lon = lon-1, lat = lat),
                       c(lon = lon-1, lat = lat-1),
                       c(lon = lon, lat = lat+1),
                       # c(lon = lon, lat = lat),
                       c(lon = lon, lat = lat-1),
                       c(lon = lon+1, lat = lat+1),
                       c(lon = lon+1, lat = lat),
                       c(lon = lon+1, lat = lat-1))
  nbours <- data.frame(nbours)
  return(nbours)
}

nbors_test <- find_nbours8(lat = 41, lon = 9)
nbors_test <- as.data.frame(nbors_test)

gg_fewPlots <- ggplot(harvest_grid2, aes(lon, lat, col = n_plots < thold_n_plot, label = cluster_kmeans )) +
  geom_text() +
  coord_fixed() +
  theme_classic() +
  ggtitle("A. Original clustering results") + 
  geom_point(data = nbors_test, aes(lon, lat), inherit.aes=FALSE, pch = 1, size = 2)

gg_fewPlots

idx_fewPlots <- which(harvest_grid2$n_plots < thold_n_plot)
harvest_grid_majorityFilter <- harvest_grid2
for(i in 1:length(idx_fewPlots)) {
  idx_i <- idx_fewPlots[i]
  cell_i <- harvest_grid_majorityFilter[idx_i,]
  nbours_i <- find_nbours8(lat = cell_i$lat,
                         lon = cell_i$lon)
  nbours_i$country <- cell_i$country
  nbours_i <- nbours_i %>%
    left_join(harvest_grid_majorityFilter %>%
                select(lon, lat, country, n_plots, cluster_kmeans))
  if(any(nbours_i$cluster_kmeans == cell_i$cluster_kmeans, na.rm=TRUE)) {
    # if other cells with same cluster in the nbourhood, keep the cluster and move on
    next
  } 
  # otherwise take the nbourhood majority cluster value
  clust_majority <- nbours_i %>%
    filter(!is.na(cluster_kmeans)) %>%
    group_by(cluster_kmeans) %>%
    summarise(n_cells = n(),
              n_plots = sum(n_plots))
  
  idx_maj <- clust_majority$n_cells == max(clust_majority$n_cells)
  
  #if clear majority value
  if(sum(idx_maj) == 1) {
    new_clust <- clust_majority$cluster_kmeans[idx_maj]
  } else {
    new_clust <- clust_majority[idx_maj, ] %>% filter(n_plots == max(n_plots)) %>% pull(cluster_kmeans)
  } 
  
  # assign new cluster value
  harvest_grid_majorityFilter[idx_i, "cluster_kmeans"] <- new_clust
}


gg_majFilter <- ggplot(harvest_grid_majorityFilter, aes(lon, lat, 
                                                        col = n_plots < thold_n_plot, 
                                                        label = cluster_kmeans )) +
  geom_text() +
  coord_fixed() +
  ggtitle("B. After majority filtering") +
  theme_classic()

gg_fewPlots + gg_majFilter +
  plot_layout(guide = "collect")

## Country-level n_plot thold ----

harvest_grid_majorityFilter2 <- harvest_grid_majorityFilter %>%
  group_by(country, cluster_kmeans) %>%
  mutate(n_plots_country = sum(n_plots))

idx_fewPlots2 <- which(harvest_grid_majorityFilter2$n_plots_country < thold_n_country)
for(i in 1:length(idx_fewPlots2)) {
  idx_i <- idx_fewPlots2[i]
  cell_i <- harvest_grid_majorityFilter2[idx_i,]
  nbours_i <- find_nbours8(lat = cell_i$lat,
                           lon = cell_i$lon)
  nbours_i$country <- cell_i$country
  nbours_i <- nbours_i %>%
    left_join(harvest_grid_majorityFilter2 %>%
                select(lon, lat, country, n_plots, n_plots_country, cluster_kmeans)) %>%
  filter(n_plots_country >= thold_n_country) # remove the cells with not enough observations in the country

  #  take the nbourhood majority cluster value
  clust_majority <- nbours_i %>%
    filter(!is.na(cluster_kmeans)) %>%
    group_by(cluster_kmeans) %>%
    summarise(n_cells = n(),
              n_plots = sum(n_plots))
  
  idx_maj <- clust_majority$n_cells == max(clust_majority$n_cells)
  
  #if clear majority value
  if(sum(idx_maj) == 1) {
    new_clust <- clust_majority$cluster_kmeans[idx_maj]
  } else {
    new_clust <- clust_majority[idx_maj, ] %>% filter(n_plots == max(n_plots)) %>% pull(cluster_kmeans)
  } 
  
  # assign new cluster value
  harvest_grid_majorityFilter2[idx_i, "cluster_kmeans"] <- new_clust
}

# check resulting CLEAN clusters

harvest_grid_majorityFilter2 %>%
  group_by(cluster_kmeans, country) %>%
  summarise(n_cells = n(),
            n_plots = sum(n_plots)) %>%
  # arrange(cluster_kmeans, country) %>%
  arrange(n_cells)

# check that this is an empty tibble (thresold for cluster per country exceeded everywhere for the final version)
harvest_grid_majorityFilter2 %>%
 group_by(cluster_kmeans, country) %>%
  mutate(n_plots_country_final = sum(n_plots)) %>%
  filter(n_plots_country_final < thold_n_country)

harvest_grid_majorityFilter2 %>%
  group_by(cluster_kmeans, country) %>%
  mutate(n_plots_country_final = sum(n_plots)) %>% 
  with(summary(n_plots_country_final))

## Visualise final CLEAN clusters ----

gg_majFilter2 <- ggplot(harvest_grid_majorityFilter2, aes(lon, lat, col = n_plots_country < thold_n_country, label = cluster_kmeans )) +
  geom_text() +
  coord_fixed() +
  ggtitle("C. After country-level  filtering") +
  theme_classic()

gg_fewPlots + theme(legend.position = "bottom") +
  gg_majFilter + theme(legend.position = "bottom") +
  gg_majFilter2+ theme(legend.position = "bottom") 


png(paste0("./outputs_lpjg2harvest//kmeans_test_map_CLEAN_", fl_date,".png"), width=6, height = 4, unit="in", res = 300)
ggplot(harvest_grid_majorityFilter2, aes(lon, lat, col = factor(cluster_kmeans), label=cluster_kmeans)) + 
  # geom_point() +
  geom_text(size = 3) +
  # facet_wrap(cluster_kmeans ~ .) +
  theme_classic() +
  coord_fixed() +
  ylab("latitude") + xlab("longitude") +
  theme(legend.title = element_blank())
dev.off()


ggplot(harvest_grid_majorityFilter2, aes(cluster_kmeans, fill = factor(cluster_kmeans))) +
  geom_bar() + facet_wrap(country ~ ., ncol = 4) +
  theme_bw() +
  theme(legend.position = "bottom")

clust_stats <- harvest_grid_majorityFilter2 %>%
  select(!any_of(c("n_plots_country" ))) %>%
  group_by(country, cluster_kmeans) %>%
  summarise(n_cells_clustCountry = n(),
         n_plots_clustCountry = sum(n_plots),
         n_harvest_clustCountry = sum(n_harvest))

ggplot(clust_stats, aes(cluster_kmeans, n_cells_clustCountry, 
                        fill = factor(cluster_kmeans))) +
  geom_bar(stat = "identity") +
  facet_wrap(country ~ ., ncol=6) +
  theme_bw() + 
  theme(legend.position = "none") +
  ylab("Number of cells") + 
  xlab("Cluster")
ggsave(paste0("./outputs_lpjg2harvest//clusters_per_country_CLEAN_", fl_date,".png"), width = 7, height = 3)


ggplot(clust_stats, aes(cluster_kmeans, n_plots_clustCountry, 
                        fill = factor(cluster_kmeans))) +
  geom_bar(stat = "identity") +
  facet_wrap(country ~ .) +
  theme_bw() + 
  theme(legend.position = "bottom")

ggplot(clust_stats, aes(cluster_kmeans, n_harvest_clustCountry, 
                        fill = factor(cluster_kmeans))) +
  geom_bar(stat = "identity") +
  facet_wrap(country ~ .) +
  theme_bw() + 
  theme(legend.position = "bottom")

# cluster stats CLEAN
harvest_stats_long <- harvest_grid_majorityFilter2 %>%
  # mutate_at(vars(harvest_percent_ba_av :harvest_p_75_100), ~replace_na(., 0)) %>%
  pivot_longer(cols = vars_4clustering) %>%
  left_join(neat_names) %>%
  group_by(neat_name) %>%
  mutate(value_scaled = scale(value))

harvest_stats_long %>% 
  ggplot(aes(cluster_kmeans, value_scaled, fill = factor(cluster_kmeans))) +
  geom_hline(yintercept = 0, lty=2) +
  geom_boxplot()  +
  scale_x_continuous(breaks=1:7) +
  # scale_fill_brewer(palette = "Dark2") +
  # scale_fill_viridis_d(option = "magma") +
  facet_wrap(neat_name ~ ., ncol = 3) +
  # coord_cartesian(ylim = c(0, 2)) +
  ylab("Value (scaled)") + xlab("Cluster")  + 
  guides(fill=guide_legend(title="Cluster")) +
  theme_bw() +
  theme(legend.position = "none") 
ggsave(paste0("./outputs_lpjg2harvest//clusters_stats_by_variable_CLEAN_", fl_date,".png"), width = 5, height = 5.5)


harvest_stats_long %>% 
  ggplot(aes(neat_name, value_scaled, fill = neat_name)) +
  geom_hline(yintercept = 0) +
  # geom_violin(draw_quantiles = TRUE) +
  geom_boxplot(size=0.5, outlier.size = 0.5) +
  facet_wrap(cluster_kmeans ~ ., ncol = 3) +
  # coord_cartesian(ylim = c(0, 2)) +
  theme_bw() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle=90, hjust = 1, vjust = 1),
        axis.title.x = element_blank(),
        legend.title = element_blank())
ggsave(paste0("./outputs_lpjg2harvest//clusters_stats_by_cluster_CLEAN_", fl_date, ".png"), width = 5, height =6.5)


# Write -------------------------------------------------------------------

harvest_grid_out <- harvest_grid_majorityFilter2 %>%
  select(!n_plots_country)

write_rds(harvest_grid_out, 
          file = paste0("./data/processed/harvest_clusters_", fl_date, ".rds"))


