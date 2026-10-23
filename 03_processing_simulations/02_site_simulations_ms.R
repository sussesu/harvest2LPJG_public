############################################################################'
##
## Visualise site simulation results
##
############################################################################'

library(tidyverse)
library(patchwork)
library(sf)
fl_date <-format(Sys.Date(), "%d-%m-%y")
outdir <- "./outputs/"

read_and_combine <- function(filename, dir_lst) {
  # read and combine similarly named files from several folders
  data_lst <- map(dir_lst, ~read.table(paste0(., "/",  filename), header = 1))
  data_lst2 <- map2(data_lst, names(data_lst), function(x, y) {
    x <- cbind(x, sim_id = rep(y, nrow(x)))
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


# Update 9/2026
datadir <- '../data2zenodo/simulations/site_simulations/'
dir_list_sims <- list.dirs(datadir, recursive = FALSE)
dir_list_sims <- dir_list_sims[!grepl("template", dir_list_sims) & !grepl("_p25", dir_list_sims)]
names(dir_list_sims) <-  1:length(dir_list_sims) #paste0("v", 1:length(dir_list_sims))

print(dir_list_sims)

# Single patches ------------------------------------------------------------

## read files ----

cmass_sts_in <- read_and_combine("cmass_sts.out", dir_list_sims)
cmass_harv_killed_in <- read_and_combine("cmass_harv_killed_sts.out", dir_list_sims)
cmass_wood_harv_in <- read_and_combine("cmass_wood_harv_sts.out", dir_list_sims)
cmass_wood_clearcut_in <- read_and_combine("cmass_wood_clearcut_sts.out", dir_list_sims)

# check 
ggplot(cmass_sts_in, aes(Year, Pin_syl, col = sim_id)) + geom_line() + facet_wrap(. ~ Lon + Lat, ncol = 4) +
  # ggtitle("Old simulations")
  ggtitle("New simulations")


cmass_lst <- map(dir_list_sims, ~read.table(paste0(., "/",  "cmass_sts.out"), header = 1))

gg_lst <- list()
for(i in 1:5) {
  gg_lst[[i]] <- cmass_lst[[i]] %>%
    filter(Lon == -0.75 & Lat == 44.25) %>%
    ggplot(aes(Year, Pin_syl)) + 
    geom_line() 
}

patchwork::wrap_plots(gg_lst)

# Locations
locations <- read.table(paste0(datadir, '/locations_sitesimulations.txt'),
                        header = 1)

locations$stand <- c("Pic_abi", "Pin_syl", "Pin_syl", "Fag_syl", "Pin_syl", "Pin_syl", "Que_rob", "Pop_tre")
locations$sp_type <- c("CON", "CON", "CON", "BL", "CON", "CON", "BL", "BL")
locations$country <- c("Finland", "Sweden", "Poland", "Germany", "France", "Switzerland", "Spain", "Spain")

### prepare data ----
limit_locations <- c("S-Finland", "N-Sweden", "Poland", "Germany", "NW-Spain")

# choose which locations and simIDs to include in the figure
locations_incl <- locations %>%
  filter(location %in% limit_locations) %>%
  arrange(desc(lat))

locations_incl$site_id <- LETTERS[1:nrow(locations_incl)]

cc_sites <- cmass_wood_clearcut_in %>% 
  pivot_longer(cols=Natural:Natural_sum,
               values_to = "clearcut") %>%
  left_join(locations, by = c(Lat = "lat", Lon = "lon")) %>%
  filter(name == stand) %>%
  mutate(site_name = paste(country, name, sep=", ") )

harv_sites_data <- cmass_wood_harv_in %>% 
  pivot_longer(cols=Natural:Natural_sum,
               values_to = "harvest") %>%
  left_join(locations_incl, by = c(Lat = "lat", Lon = "lon")) %>%
  left_join(cc_sites) %>%
  filter(name == stand) %>%
  mutate(site_name = paste(country, name, sep=", "),
         harvest_type = case_when(
           harvest > 0 & clearcut == 0 ~ "partial cut",
           clearcut > 0 ~ "clear cut",
           TRUE ~ NA
         ),
         siteid_label = paste0("Site ", site_id, " (", sp_type, ")\n", country) )

cmass_sites_data <- cmass_sts_in %>% 
  pivot_longer(cols=Natural:Natural_sum) %>%
  left_join(locations_incl, by = c(Lat = "lat", Lon = "lon")) %>%
  left_join(harv_sites_data) %>%
  filter(name == stand) %>%
  mutate(site_name = paste(country, name, sep=", ") )

###  all  ----

cmass_sites_data %>%
  ggplot(aes(Year, value)) +
  geom_vline(data = harv_sites_data  %>%
               filter(!is.na(harvest_type)),
             aes(xintercept = Year, col = harvest_type)) +
  geom_line() +
  # facet_grid(site_name ~ sim_id) +
  facet_grid(sim_id ~ siteid_label) +
  ylab("Veg C (kg m-2)") +
  theme_bw() +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text.y = element_text(angle = 0),
        panel.grid.minor = element_blank())

###  ms figure ----

limit_simid <- data.frame(site_id = rep(LETTERS[1:5], each = 3),
                          sim_id = c(1,2,3, 2,4,5, 3,4,5, 2,3,4, 1,3,5),
                          new_simid = rep(1:3, 5),
                          incl = TRUE)

cmass_sites_data_LIM <- cmass_sites_data %>%
  mutate(sim_id = as.numeric(sim_id)) %>%
  left_join(limit_simid, by = c("site_id", "sim_id")) %>%
  filter(!is.na(incl))

harv_sites_data_LIM <- harv_sites_data  %>%
  filter(!is.na(harvest_type)) %>%
  mutate(sim_id = as.numeric(sim_id)) %>%
  left_join(limit_simid, by = c("site_id", "sim_id")) %>%
  filter(!is.na(incl))

gg_cmass_sites <- cmass_sites_data_LIM %>%
  ggplot(aes(Year, value)) +
  geom_vline(data = harv_sites_data_LIM,
             aes(xintercept = Year, col = harvest_type), lwd=0.7) +
  geom_line() +
  facet_grid(new_simid ~ siteid_label) +
  scale_color_manual(values = c("clear cut" = "#4C78A8",
                                "partial cut" = "#8DAA5B")) +
  ylab("Veg C (kg m-2)") +
  theme_bw() +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text.y = element_text(angle = 0),
        panel.grid.minor = element_blank())

gg_cmass_sites


# 25 patches --------------------------------------------------------------

cmass25_sts_in <- read.table(paste0(datadir, '/seed_12345678_p25/cmass_sts.out'),
                             header = 1)
cmass25_harv_killed_in <- read.table(paste0(datadir, '/seed_12345678_p25/cmass_harv_killed_sts.out'), 
                                     header = 1) # Total cmass killed by harvest
cmass25_wood_harv_in <- read.table(paste0(datadir, '/seed_12345678_p25/cmass_wood_harv_sts.out'),
                                   header = 1) # Total cmass removed from ecosystem during harvest
cmass25_wood_clearcut_in <- read.table(paste0(datadir, '/seed_12345678_p25/cmass_wood_clearcut_sts.out'),
                                       header = 1) # Total cmass removed from ecosystem during clearcut harvest

# check (finland)
cmass25_sts_in %>% 
  filter(Lon == 24.25 & Lat == 61.25) %>%
  ggplot(aes(Year, Pic_abi)) +
  geom_line()

# plot figure
cmass25_locations <- cmass25_sts_in %>% 
  pivot_longer(cols=Natural:Natural_sum) %>%
  left_join(locations_incl, by = c(Lat = "lat", Lon = "lon")) %>%
  filter(name == stand) %>%
  mutate(site_name = paste(country, name, sep=", "),
         siteid_label = paste0("Site ", site_id, " (", sp_type, ")") ) 

clearcut25_locations <- cmass25_wood_clearcut_in %>% 
  pivot_longer(cols=Natural:Natural_sum) %>%
  left_join(locations_incl, by = c(Lat = "lat", Lon = "lon")) %>%
  filter(name == stand) %>%
  mutate(site_name = paste(country, name, sep=", ") ) %>%
  group_by(Lon, Lat, name) %>%
  arrange(Year) %>%
  mutate(clearcut_cumsum = cumsum(value) ) 

harv25_locations <- cmass25_wood_harv_in %>% 
  pivot_longer(cols=Natural:Natural_sum) %>%
  left_join(locations_incl, by = c(Lat = "lat", Lon = "lon")) %>%
  filter(name == stand) %>%
  mutate(site_name = paste(country, name, sep=", ") ) %>%
  group_by(Lon, Lat, name) %>%
  arrange(Year) %>%
  mutate(harvest_cumsum = cumsum(value)) %>%
  left_join(clearcut25_locations %>% select(Lon, Lat, Year, name, value, clearcut_cumsum) %>%
              rename(value_cc = value)) %>%
  mutate(partial_cumsum = harvest_cumsum - clearcut_cumsum,
         siteid_label = paste0("Site ", site_id, " (", sp_type, ")"))

harv25_long <- harv25_locations %>%
  ungroup() %>%
  select(Lon, Lat, Year, stand, country, site_id, site_name, siteid_label, harvest_cumsum, clearcut_cumsum, partial_cumsum) %>%
  pivot_longer(cols = harvest_cumsum:partial_cumsum, names_to = "harvest_type",values_to = "harvest_cumsum") %>%
  mutate(harvest_type_label = case_when(
    harvest_type == "harvest_cumsum" ~ "total",
    harvest_type == "clearcut_cumsum" ~ "clear cut",
    harvest_type == "partial_cumsum" ~ "partial cut"
  ))


# plot figure
gg_cmass25 <- cmass25_locations %>%
  # filter(Lon == 24.25 & Lat == 61.25) %>%
  ggplot(aes(Year, value)) +
  # geom_bar(data = harv25_locations, aes(x = Year, y = harvest_cumsum),
  #          stat = "identity") +
  geom_bar(data = harv25_long %>% filter(harvest_type != "harvest_cumsum"),
           aes(Year, harvest_cumsum, col = harvest_type_label, fill = harvest_type_label), stat = "identity")+
  geom_line() +
  scale_color_manual(values = c("clear cut" = "#4C78A8",
                                "partial cut" = "#8DAA5B")) +
  scale_fill_manual(values = c("clear cut" = "#4C78A8",
                               "partial cut" = "#8DAA5B")) +
  facet_grid(. ~ siteid_label)  +
  ylab("Veg C (kg m-2)") +
  theme_bw() +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text.y = element_text(angle = 0),
        panel.grid.minor = element_blank())

gg_cmass25
ggsave(paste0(outdir, "/site_25patches_vegC_and_harvest_", fl_date, ".png"),
       width = 8.5, height = 2)

# Combine all ----

(gg_cmass_sites + ggtitle("A. Individual patches") +
   theme(legend.position = "none")) +
  (gg_cmass25 + ggtitle("B. Total of 25 patches")) +
  plot_layout(ncol = 1, heights = c(3,1))
ggsave(file = paste0(outdir, "/site_sim_combined_", fl_date, ".png"),
       width = 8, height = 6)