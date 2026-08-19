################################################################'
##
## Processing the Irish TMt-data for the management analysis
## and combining with the earlier data files (with the other countries)
##
## The script is modified from formmi_managemnet/02_Tmt_data_processing.R
## 
##
################################################################'

.libPaths(c("/projappl/project_2008416/project_rpackages_4.3", .libPaths()))
libpath <- .libPaths()[1]
# install.packages("mase", lib = libpath)
# install.packages("ggcorrplot", lib = libpath)

# rm(list=ls())

library(tidyverse)
library(DescTools)
library(sf)
library(viridis)
library(patchwork)
library(ggcorrplot, lib = libpath)
source("/projappl/project_2008416/formmi_management/src/read_tmt_data.R")
source("/projappl/project_2008416/formmi_management/src/basic_stats_nplot.R")
source("/projappl/project_2008416/formmi_management/src/sp_outside_range.R")

setwd("/scratch/project_2008416/lpjg_harvest")

load("../data_and_bits/basemaps_europe.RData", verbose = TRUE)

###################################################################'
## Set things ----
###################################################################'

## Run for a subset of tree data only?
run_subset <- FALSE

## run native species part?
run_nativesp <- TRUE

## exclude data sets, give db_country (database.code + . + 3-letters of country)
exclude_db <- c("")

## take harvest.status from mode.death for datasets (instead of defining it separately from original data)
db_harvest_from_mode.death <- c("NIR")

# output directory
out_dir <- "./outputs_lpjg2harvest/NIR/"

# Functions ---------------------------------------------------------------

# Function for census summaries
summarize_census <- function(df) {
  # calculate census level summary statistics (used in all subsets of census_stats)
  df_out <- df %>%
    # NOTE! THE IMPLEMENTATION OF WEIGHTS HAS CHANGED IN THE DescTools::Gini FUNCTION SINCE USING IT FOR THE OTHER DATA SETS!!! 
    # (see https://github.com/AndriSignorell/DescTools/issues/91)
    # --> leaving gini as NA for now, as it might not be consistent with the gini's calculated earlier.
    summarize(gini_d_nplot = NA, #DescTools::Gini(d, n = round(n.ha)), 
              n_stems_obs = n(),
              n_uniq_d = n_distinct(d),
              ba_total = sum(ba * n.ha),
              ba_species_max = max(ba_species),
              ba_percent_dom = ba_species_max/ba_total,
              species_dom = species.cor[ba_species == ba_species_max][1],
              genus_dom = genus.cor[ba_species == ba_species_max][1],
              family_dom = family.cor[ba_species == ba_species_max][1],
              d_mean_ht = mase::horvitzThompson(d, pi = w)$pop_mean,
              d_mean_nha = mean_nplot(d, n.ha),
              n_stems_ha = sum(n.ha), 
              Dq_mean = qmean_nplot(d, n.ha),
              SDI = SDI(n_stems_ha, Dq_mean))
  return(df_out)
}


###################################################################'
## 1. Preps and data in ----
###################################################################'

# give database.codes for data coming from the TMt database
db_tmt_ready <- c("NIR")

db_no_processed <- c("NIR") # if no tree_biomass file availables

tmt_dir <- "/scratch/project_2008416/TreeMort-database/ClimbForest_new/NIR/"

##### Small definitions ----

# data string for file names
fl_date <-format(Sys.Date(), "%d-%m-%y")

# projection def
proj_lambert_conic <- "+proj=lcc +lat_1=43 +lat_2=62 +lat_0=30 +lon_0=10 +x_0=0 +y_0=0 +ellps=intl +units=m no_defs"

##### Read TMt data ----

# tree
tree <- read.csv(paste0(tmt_dir, "01_treedata-biomass_TMt_NIR.csv"), row.names = 1) 

# census_info
census_info <- read.csv(paste0(tmt_dir, "03_census-info_TMt_NIR.csv"), row.names = 1) 

# plot_info
plot_info <- read.csv(paste0(tmt_dir, "04_plot-info_TMt_NIR.csv"), row.names = 1) 

# stand_dynamics
stand_dynamics <- read.csv(paste0(tmt_dir, "02_stand-level-dynamics_TMt_NIR.csv"), row.names = 1) 

tree <- tree %>% select(!any_of("X"))
census_info <- census_info %>% select(!any_of("X"))
plot_info <- plot_info %>% select(!any_of("X"))
stand_dynamics <- stand_dynamics %>% select(!any_of("X"))


# check species and remove variations and hybrids
table(tree$species.cor)

tree <- tree %>%
 mutate(species.cor_old = species.cor,
        species.cor = case_when(
          species.cor == "Pinus silvestris" ~ "Pinus sylvestris",
          species.cor == "Pinus contorta v. inland" ~ "Pinus contorta",
          species.cor == "Pinus contorta v. lulu" ~ "Pinus contorta",
          species.cor == "Pinus contorta v. NC" ~ "Pinus contorta",
          species.cor == "Pinus contorta v. SC" ~ "Pinus contorta",
          species.cor == "Pinus nigra v. Arnold" ~ "Pinus nigra",
          species.cor == "Pinus nigra v. maritima" ~ "Pinus nigra",
          species.cor == "salix alba" ~ "Salix alba",
          species.cor == "Salix sp." ~ "Salix indet",
          TRUE ~ species.cor_old
        ))


# Harvest status ----------------------------------------------------------

tree <- tree %>%
  # for some db's derive harvest.status from mode.death
  mutate(harvest.status = case_when(
    substr(mode.death, 1, 1) == "2" ~ 1,
    substr(mode.death, 1, 1) == "1" ~ 0,
    mode.death == "3" ~ 1,
    mode.death == "4" ~ as.numeric(NA)),
    harvest.status = ifelse(tree.status == 1, harvest.status, 0)) # set harvest status of living trees to 0

with(tree%>% filter(tree.status == 1), table(database.code, harvest.status, useNA = "always") )
with(tree %>% filter(tree.status == 0), table(database.code, harvest.status, useNA = "always") )

tree %>% filter(tree.status == 1 & is.na(harvest.status)) %>% with(table(mode.death, census.n))


##### Check: trees without census info?

tree_no_census <- tree %>%
  filter(!(tmt.census.id %in% census_info$tmt.census.id) )
with(tree_no_census, table(database.code))  #many NSI and a few NSW

# Check that all trees d > 100mm on first measurement ----
# - Removing trees with d < 100mm in the first (used) measurement
#   This can happen typically, if tree was >100mm in the inventory before,
#   but has now shrunk for some reason for the 1st measurement used here.
tree %>% 
  group_by(database.code) %>% 
  mutate(census1 = max(census.n),
         census0 = census1-1) %>% 
  select(tmt.tree.id, database.code, census.n, census1, census0, d, tree.status) %>% 
  filter(census.n == census0 & tree.status == 0 & d < 100) #%>%  dim()

idx_remove <- tree %>%
  group_by(database.code) %>% 
  mutate(census1 = max(census.n),
         census0 = census1-1,
         tooSmall1 = census.n == census0 & d < 100 & tree.status == 0) %>%
  filter(tooSmall1) %>%
  pull(tmt.tree.id)

# check how many trees this is (now 10 for NIR)
length(idx_remove)

tree <- tree %>%
  filter(!(tmt.tree.id %in% idx_remove))

#### Subsample? ----

if(run_subset) {
  print("subsetting tree data...")
  set.seed(48)
  plotid_subsample <- plot_info %>% sample_n(1e4)
  tree_subset <- tree %>% 
    filter(tmt.plot.id%in%plotid_subsample$tmt.plot.id) 
  tree <- tree_subset
}

#### Years of included data ----
yrs <- census_info %>% 
  left_join(plot_info %>% select(tmt.plot.id, country)) %>%
  mutate(db_country = paste(database.code, substr(country, 1, 3), sep=".")) %>%
  group_by(database.code, country, census.n) %>%
  summarize(min.date = floor(min(census.date, na.rm=TRUE)),
            max.date = floor(max(census.date, na.rm=TRUE))) # %>%

yrs_n <- census_info %>% 
  left_join(plot_info %>% select(tmt.plot.id, country)) %>%
  mutate(db_country = paste(database.code, country, sep=".")) %>%
  rowwise() %>%
  mutate(year = floor(min(census.date, na.rm=TRUE))) %>% ungroup() %>%
  group_by(db_country, census.n, year) %>%
  summarize(n = n())

yrs %>% 
  arrange(country, database.code, desc(census.n)) %>%
  group_by(country, database.code) %>%
  slice_head(n=2) %>% 
  mutate(census_status = ifelse(census.n == max(census.n), 
                                "harvest",
                                "preharvest"),
         years = paste(min.date, max.date, sep="-")) %>%
  select(country, database.code, census_status, years) %>%
  pivot_wider(names_from = census_status, 
              values_from = years) %>%
  select(country, database.code, preharvest, harvest) %>%
  write.csv(paste0(out_dir, "years_table.csv"))

###################################################################'
##
## 2. Tree data per census ----
## - harvesting / no harvesting check
## - size structure (gini)
## - species composition (ba% of dominant species)
##
###################################################################'

### Tree stats, census1 ----

tree1 <- tree %>%
  group_by(database.code) %>%
  mutate(max.census = max(census.n),
         ba = ba/1e6) %>%
  group_by(tmt.plot.id) %>%
  mutate(total.n.census = n_distinct(census.n)) %>%
  filter(census.n == max.census & total.n.census > 1) %>%
  mutate(w = ifelse(tree.status == 0, 1/n.ha, NA)) %>%
  ungroup()

with(tree, table(database.code, census.n))
with(tree1, table(database.code, census.n))

census1_stats <- tree1 %>%
  # filter(tree.status == 0) %>%
  mutate(tree.status = ifelse(tree.status == 0, "", "DEAD")) %>%
  group_by(tmt.census.id, species.cor) %>%
  mutate(ba_species = sum(ba * n.ha)) %>%
  group_by(database.code, tmt.plot.id, tmt.census.id, census.n, tree.status) %>%
  summarize_census() 

census1_stats <- census1_stats %>% # convert to wide form
  pivot_wider(names_from = tree.status,
              names_sep="",
              values_from = gini_d_nplot:last_col()) %>%
  rename(n_stems_dead_obs = n_stems_obsDEAD) %>%
  select(!ends_with("DEAD")) %>%
  filter(!tmt.census.id%in%c("NSI.143880.4", "NSI.45341.4"))  #weird duplicates of tmt.plot.id + census.n, ask A.

# Test: are all ba-NAs cases with no living trees? (Should be empty tibble)
census1_stats %>% 
  filter(is.na(ba_total)) %>%
  filter(!is.na(n_stems_obs)) %>%
  select(tmt.census.id, ba_total, n_stems_obs) 


if(any(duplicated(tree1$tmt.tree.id))) {
  stop("Duplicated tree IDs in tree1 !!!!")
}

### Tree stats, census0 ----

tree0 <- tree %>%
  group_by(database.code) %>%
  mutate(max.census = max(census.n),
         ba = ba/1e6) %>%
  group_by(tmt.plot.id) %>%
  mutate(total.n.census = n_distinct(census.n)) %>%
  ungroup() %>%
  filter(census.n == (max.census -1) & total.n.census > 1) %>%
  filter(tree.status == 0) %>% # only living trees from the first census!
  mutate(w = ifelse(tree.status == 0, 1/n.ha, NA)) %>%
  ungroup()

with(tree, table(database.code, census.n))
with(tree0, table(database.code, census.n))

census0_stats <- tree0 %>%
  group_by(tmt.census.id, species.cor) %>%
  mutate(ba_species = sum(ba * n.ha)) %>%
  group_by(database.code, tmt.plot.id, tmt.census.id, census.n) %>%
  summarize_census()  %>%
  rename_at(vars(!c("database.code", "tmt.census.id", "tmt.plot.id", "census.n")), ~ str_c(., "0")) %>%
  ungroup()

head(census0_stats)
summary(is.na(census0_stats$ba_total0))

### Harvested and dead trees stats ----
### stats from census0, status from census1

tree_status1 <- tree1 %>%
  select(database.code, tmt.plot.id, tmt.tree.id, census.n,
         tree.status, harvest.status) %>%
  rename(tree.status1 = tree.status, 
         harvest.status1 = harvest.status) %>%
  mutate(census.n.old = census.n,
         census.n = census.n - 1) # this to join with the prev. census tree data

if(any(is.na(tree_status1$tree.status1))) {
  stop("NAs in tree.status1 !!!")
}

tree0_status1 <- tree0 %>%
  left_join(tree_status1) 

dim(tree0)
dim(tree0_status1)

### CHECKS ----
n_status_NA <- sum(is.na(tree0_status1$tree.status1))
warning(paste("Total of", n_status_NA, "trees missing in the last census. Plots not measured? These are removed."))

# census_stats for harvested vs non-harvested trees
census_stats_harvested <- tree0_status1 %>%
  filter(!is.na(tree.status1)) %>% # remove trees that were not measured in the latest census
  mutate(harvest.status1 = ifelse(harvest.status1 == 0 | is.na(harvest.status1), 
                                  "NONHARVEST", "HARVEST")) %>%
  group_by(tmt.census.id, harvest.status1, species.cor) %>%
  mutate(ba_species = sum(ba * n.ha)) %>%
  group_by(database.code, tmt.plot.id, tmt.census.id, census.n, harvest.status1) %>%
  summarize_census() %>%
  pivot_wider(names_from = harvest.status1,
              values_from = gini_d_nplot:last_col(),
              names_sep= ".") %>%
  ungroup()

# stats for dead trees (DEAD) and trees that are still alive in the last census (SURVIVOR)
census_stats_dead <- tree0_status1 %>%
  filter(!is.na(tree.status1)) %>% # remove trees that were not measured in the latest census
  mutate(tree.status1 = ifelse(tree.status1 == 1, "DEAD", "SURVIVOR")) %>%
  group_by(tmt.census.id, tree.status1, species.cor) %>%
  mutate(ba_species = sum(ba * n.ha)) %>%
  group_by(database.code, tmt.plot.id, tmt.census.id, census.n, tree.status1) %>%
  summarize_census() %>%
  pivot_wider(names_from = tree.status1,
              values_from = gini_d_nplot:last_col(),
              names_sep= ".") %>%
  ungroup()

### Combine ----

census0_stats <- census0_stats %>% # rename here to get census-dependent IDs from census1
  rename_at(vars(c("tmt.census.id", "census.n")), ~ str_c(., "0")) 

census_stats_final <- census0_stats %>% # stats calculated from trees in the previous census (census0)
  left_join(census1_stats %>% ungroup()) %>% # stats calculated from trees in the latest census (census1)
  left_join(census_stats_harvested %>% select(!any_of(c("tmt.census.id", "tmt.obs.id", "census.n")))) %>% # stats calculated from census0 for trees that were harvested/non-harvested in census1
  left_join(census_stats_dead %>% select(!any_of(c("tmt.census.id", "tmt.obs.id", "census.n")))) %>% # stats calculated from census0 for trees that were dead in census1
  left_join(plot_info %>% select(!plot.area)) %>%
  left_join(census_info %>% select(!plot.id)) %>%
  mutate(db_country = factor(paste(database.code, substr(country, 1, 3), sep=".")) )

dim(census0_stats)
dim(census_stats_final)
dim(census1_stats)
dim(census_stats_harvested)

census1_stats %>%
  ungroup() %>%
  filter(!(tmt.census.id %in% census0_stats$tmt.census.id0))

# check the plots not found in census0_stats, but there in census1_stats 
# --> these are trees with no alive trees in census 3 
# --> not part of the considered sample here so ok to leave out
census1_stats %>%
  ungroup() %>%
  filter(!(tmt.census.id %in% census_stats_final$tmt.census.id))

tree %>% filter(tmt.plot.id == "NIR.10440") %>% select(tmt.plot.id, tmt.tree.id, census.n, tree.status, species.cor, d) %>% arrange(tmt.tree.id, census.n)

idx_check <- census1_stats %>%
  ungroup() %>%
  filter(!(tmt.census.id %in% census_stats_final$tmt.census.id)) %>%
  pull(tmt.plot.id)


tree %>% 
  filter(tmt.plot.id %in% idx_check) %>% 
  filter(tree.status == 0) %>%
  group_by(tmt.plot.id, census.n) %>%
  tally() %>%
  ggplot(aes(census.n, n)) + geom_bar(stat="identity")


### New harvest variables ----      

census_stats_final <- census_stats_final %>%
  mutate(n_stems_obs.HARVEST = ifelse(!is.na(n_stems_obs.HARVEST), n_stems_obs.HARVEST, 0), #assuming harvest.status NAs are not harvest
         harvest_any = n_stems_obs.HARVEST > 0,
         harvest_percent_stems = n_stems_obs.HARVEST/n_stems_obs0,
         harvest_percent_ba = ba_total.HARVEST/ba_total0,
         harvest_d_cm = d_mean_nha.HARVEST/10,
         harvest_size_diff = d_mean_nha.HARVEST/10 - d_mean_nha.NONHARVEST/10,
         harvest_size_rel = harvest_size_diff/ (d_mean_nha.NONHARVEST/10),
         harvest_3class = factor(case_when(
           !harvest_any ~ "NO_HARVEST",
           harvest_any & harvest_percent_stems < 1 ~ "PARTIAL_CUT",
           harvest_any & harvest_percent_stems == 1 ~ "ALL_CUT"),
           levels = c("NO_HARVEST", "PARTIAL_CUT", "ALL_CUT")) )



### Checks ----

# tmt.census.id is NA? 
census_stats_final %>%
  filter(is.na(tmt.census.id)) %>%
  select(tmt.plot.id, tmt.census.id, tmt.census.id0)

# NAs in census1 stats 
# These are cases where all trees have died -- stats only calculated from living trees!
# But: if regrowth after census0, these are not necessarily NA, even if the trees in census0 are dead.
table(census_stats_final$database.code, is.na(census_stats_final$n_stems_obs))
table(census_stats_final$n_stems_obs.DEAD == census_stats_final$n_stems_obs0,
      is.na(census_stats_final$n_stems_obs))

census_stats_final %>%
  filter(n_stems_obs.DEAD == n_stems_obs0 & !is.na(n_stems_obs)) %>%
  select(tmt.plot.id,  n_stems_obs.DEAD, n_stems_obs0, n_stems_obs) 

tree %>% filter(tmt.plot.id == "FIN.1534054_3") %>%
  select(tmt.plot.id, census.n, tmt.tree.id, tree.status) %>%
  arrange(tmt.tree.id, census.n)



#proportion of harvested plots in all plots (latest census only)
sum(census_stats_final$harvest_any, na.rm=TRUE) / nrow(census_stats_final)*100

#proportion of harvested plots in plots with no NAs in harvest_any (latest census only)
sum(census_stats_final$harvest_any, na.rm=TRUE) / sum(!is.na(census_stats_final$harvest_any))*100

#proportion of NA harvest plots  (latest census only)
round(sum(is.na(census_stats_final$harvest_any)) / nrow(census_stats_final)*100, 1)

###################################################################'
##
## 3. Species ----
##
###################################################################'

### Native species ----

if(run_nativesp) {
  
  ## European sp outside of their natural range
  plot_species <- census_stats_final %>% 
    select(tmt.plot.id, tmt.census.id, database.code,
           latitude, longitude, species_dom0)
  
  plot_species <- st_as_sf(plot_species, coords=c("longitude", "latitude"), crs="EPSG:4326", remove=FALSE) %>%
    st_transform(proj_lambert_conic)
  
  
  plot_species$outside_range <- sp_outside_range(plot_species, species_col = "species_dom0", 
                                                 range_dir = "./data/processed/species_ranges/projected/")
  
  ## Don't count as non-native if < 10  (change from 50 for Ireland as just one country) plots outside of range + check the ones with > 50
  sp_exclude <- plot_species %>%
    filter(!is.na(species_dom0) & !is.na(outside_range)) %>%
    group_by(species_dom0) %>%
    summarize(nplots_nonnative = sum(outside_range)) %>%
    filter(nplots_nonnative < 10) %>%
    arrange(nplots_nonnative) %>%
    pull(species_dom0)
  
  sp_exclude <- c(sp_exclude, 
                  "Pinus halepensis", # out-of-range cases close to the range border (see plotting below)
                  "Pinus pinea") # out-of-range cases all in Spain, has been cultivated for pine nuts last 6000 years
  
  ## Non-european species (Brus et al.)
  non_native_brus <- read.csv("./data/non_native_species/non_native_species_europe.csv")
  
  ## Combine
  plot_species <- plot_species %>%
    mutate(in_sp_exclude = species_dom0%in%sp_exclude,
           non_native = case_when(
             outside_range & !in_sp_exclude ~ "outside-range",
             !outside_range | in_sp_exclude ~ "native",
             species_dom0%in%non_native_brus$species_name ~ "exotic"
           ))
  
  
  ## --- Check missing species and classify to native/non-native based on web search ---
  ## * native if native in Europe, non-native type == "exotic"
  ## * species in Canary islands and Azores considered separately, non-native outside the islands, type == "outside-range"
  
  caudullo_spnames <- gsub("_", " ", map(strsplit(list.files("./data/processed/species_ranges/projected/"), split=".", fixed=TRUE), 1))
  
  table(plot_species$species_dom0[is.na(plot_species$non_native)])
  missing <- sort(unique( c( plot_species$species_dom0[is.na(plot_species$non_native)]) ) )
  
  native_lst <- c("Abies indet", "Acer indet", "Acer monspessulanum", "Acer opalus",
                  "Alnus indet", "Fagus silvatica","Fraxinus indet",
                  "Betula indet", "Ceratonia siliqua", "Crataegus indet",
                  "Laburnum anagyroides", "Malus silvestris", "Populus canescens",
                  "Pyrus indet", "Salix fragilis",  "Tamarix indet",
                  "Crataegus monogyna", "Erica arborea", "Ficus carica",
                  "Indet indet", "Larix indet", "Malus sylvestris",
                  "Phillyrea latifolia", "Picea indet",
                  "Pinus indet", "Pinus uncinata", "Pistacia terebinthus",
                  "Platanus hispanica", "Populus indet", "Prunus cerasus",
                  "Prunus indet", "Pyrus communis", "Quercus indet",
                  "Salix atrocinerea", "Salix indet", "Salix pentandra", 
                  "Salix elaeagnos", "Sorbus indet", "Sorbus intermedia",
                  "Tilia indet", "Tilia platyphylla", "Ulmus indet",
                  "Salix spec", "Ulmus scabra", "Prunus domestica",
                  "Laurus nobilis", "Taxus baccata ")
  
  
  canariensis_lst <- c("Myrica faya", "Persea indica",  "Pinus canariensis", "Quercus canariensis",
                       "Apollonias barbujana", "Arbutus canariensis", "Ilex canariensis",
                       "Juniperus cedrus", "Laurus azorica", "Phoenix indet", "Picconia excelsa",
                       "Salix canariensis")
  
  nonnative_lst <- c("Acacia indet", "Eucalyptus nitens", "Salix oreophila", "Amelanchier lamarckii",
                     "Eucalyptus gomphocephalus", "Populus x canadensis", "Robinia pseudacacia",
                     "Tsuga indet", "Cedar libani",  "Chamaecyparis lawsonia", "Notofagus procera")
  
  still_missing <- setdiff(missing, c(native_lst, canariensis_lst, nonnative_lst, caudullo_spnames))
  
  native_lst <- c(native_lst, still_missing)
  warning(paste("Species added to the native list: ", paste(still_missing, collapse=", ")))
  
  # dominant species
  idx_native <- plot_species$species_dom0 %in% native_lst |
    (plot_species$species_dom0 %in% canariensis_lst & plot_species$latitude < 30)
  
  idx_exotic <-  plot_species$species_dom0 %in% nonnative_lst
  
  idx_outside_range <- plot_species$species_dom0 %in% canariensis_lst & plot_species$latitude > 30
  
  plot_species$non_native[idx_native] <- "native"
  plot_species$non_native[idx_exotic] <- "exotic"
  plot_species$non_native[idx_outside_range] <- "outside-range"
  
  
  table(plot_species$non_native)
  table(plot_species$database.code, plot_species$non_native, useNA = "always")
  summary(is.na(plot_species$non_native) & !is.na(plot_species$species_dom0))
  unique(plot_species$species_dom0[is.na(plot_species$non_native) & !is.na(plot_species$species_dom0)])
  
  ## Combine with other census level data
  census_stats_final_sp <- census_stats_final %>%
    left_join(plot_species %>% select(tmt.census.id, non_native))
  
  # check that the number of rows is not altered by the join above!!
  if(nrow(census_stats_final) == nrow(census_stats_final_sp) ) {
    census_stats_final <- census_stats_final_sp
    rm(census_stats_final_sp)
  } else {
    stop("Joining species info with census_stats_final led to altered nrows!!!!")
  }
  
  #Define Larix in Fin/Swe as outside-range
  census_stats_final <- census_stats_final %>%
    mutate(non_native = ifelse(genus_dom0 == "Larix" & country%in%c("Finland", "Sweden"),
                               "outside-range", as.character(non_native)))
  
  #Any more missing species?
  missing <- sort(unique( c( plot_species$species_dom0[is.na(plot_species$non_native)]) ) )
  if(length(missing > 0)) {
    warning("Species missing from non-native-check: ", paste(missing, sep=", ", collapse=", "))
  }
  
} else {
  census_stats_final$non_native <- NA
}

### Conifers & species fixes ----

gymno_fam <- read.table("./data/processed/gymnosperm_families.txt", 
                        skip=1, header=1)

# check if any NAs in family information (OK for NIR, no needs to fix)
summary(is.na(census_stats_final$family_dom0))

# # Fix family information
# sp_table <- census_stats_final %>%
#   select(species_dom0) %>%
#   distinct()
# 
# sp_check <- Taxonstand::TPL(sp_table$species_dom0)
# 
# fam_table <- sp_check %>% select(Taxon, Family) %>%
#   mutate(genus_dom0 = word(Taxon, 1)) %>%
#   select(genus_dom0, Family) %>%
#   filter(Family != "") %>%
#   distinct() %>%
#   arrange(genus_dom0) 
# 
# if(any(duplicated(fam_table$genus_dom0))) {
#   stop("Duplicates of genus in fam_table!!")
# }
# 
# # saveRDS(fam_table, file="./data/processed/family_table.rds")
# 
# census_stats_final <- census_stats_final %>%
#   left_join(fam_table) %>%
#   mutate(family_dom0 = ifelse(is.na(family_dom0), Family, family_dom0))
# 
# census_stats_final %>% filter(is.na(family_dom0)) %>% select(tmt.census.id, species_dom0, genus_dom0, Family, family_dom0)

census_stats_final <- census_stats_final %>%
  mutate(conifer = family_dom0 %in% gymno_fam$family)

################################################################'
##
##  4. Socio-economic variables ----
## - average share of forestry on GDP over 1990-2011 (FAO)
## - share of protected forests (for 2015, other years also available!) 
## - forest ownership
## - workforce in forestry
##
################################################################'

dir_foresteurope <- "./data/FORESTEUROPE2020/"
# list.files(dir_foresteurope)

#### GDP Forestry share ----

gdp_share <- read.csv("./data/economy/GDP_share_forestry/gdp_share_FAO.csv")

gdp_share <- gdp_share %>%
  pivot_longer(cols = X1990:X2011,
               names_to = "year",
               names_prefix = "X",
               values_to = "GDP_share") %>%
  mutate(year = as.numeric(year))

gdp_share_av <- gdp_share %>%
  group_by(Country) %>%
  summarise(gdp_share = mean(GDP_share)) %>%
  rename(country = Country) 

#### Protected areas share ----

# forest area as 1000 ha
forestarea2015 <- read.csv(paste0(dir_foresteurope, "panEuropean-forestArea_forests_2015.csv"),
                           skip = 1)
forestarea2015 <- forestarea2015 %>% rename(country = X, forest_area = Area) %>%
  slice(1:(n()-2)) 

protectedarea2015 <- read.csv(paste0(dir_foresteurope, "panEuropean-protectedForests_2015.csv" ),
                              skip=1)
protectedarea2015 <- protectedarea2015 %>%
  slice(1:(n()-2)) %>% 
  rename(country = X) %>%
  slice(1:(n()-2)) %>%
  left_join(forestarea2015) %>%
  rowwise() %>%
  mutate(total_class1 = ifelse(is.na(MCPFE.Class.1.1) &
                                 is.na(MCPFE.Class.1.2) &
                                 is.na(MCPFE.Class.1.3),
                               NA, 
                               sum(MCPFE.Class.1.1, MCPFE.Class.1.2, MCPFE.Class.1.3, na.rm=TRUE)),
         protected_share_class1 = total_class1 / forest_area)


protectedarea2015 <- protectedarea2015 %>% select(country, total_class1, forest_area, protected_share_class1)

# total forest area covered
forestarea2015 %>%
  filter(country %in% c("Sweden", "Finland", "Spain", "France", "Germany",
                        "Poland", "Czechia","Netherlands", "Switzerland",
                        "Norway", "Belgium", "Ireland")) %>%
  with(sum(forest_area) - 155503.0/1000) # taking out Flanders from Belgium

#### Ownership -----

private2015 <- read.csv(paste0(dir_foresteurope, "panEuropean-forestHoldings_private_2015.csv"), skip=1) %>%
  slice(1:(n()-2)) %>% 
  rename(country = X,
         area = Total.forest.area..1000.ha.) %>%
  mutate(ownership = "private") %>%
  select(country, ownership, area)

public2015 <- read.csv(paste0(dir_foresteurope, "panEuropean-forestHoldings_public_2015.csv"), skip=1) %>%
  slice(1:(n()-2)) %>% 
  rename(country = X,
         area = Total.forest.area..1000.ha.) %>%
  mutate(ownership = "public") %>%
  select(country, ownership, area)

other2015 <- read.csv(paste0(dir_foresteurope, "panEuropean-forestHoldings_other_2015.csv"), skip=1) %>%
  slice(1:(n()-2)) %>% 
  rename(country = X,
         area = Total.forest.area..1000.ha.) %>%
  mutate(ownership = "other") %>%
  select(country, ownership, area)

ownership2015 <- rbind(private2015, public2015, other2015) %>%
  left_join(forestarea2015) %>%
  filter(!is.na(area))

ownership_shares2015 <- ownership2015 %>%
  mutate(owner_share = area / forest_area) %>%
  pivot_wider(names_from=ownership, values_from = c(owner_share, area)) %>%
  select(!forest_area)

#### Employment in forestry ----
## - share of total laborforce
## - share of forest area?

employment_forestry <- read.csv(paste0(dir_foresteurope, 
                                       "panEuropean-employmentByGenderAndAge_forestry.csv"),
                                skip = 1) %>%
  slice(1:(n()-2)) %>% 
  rename(country = X,
         employment_forestry = Total)

laborforce_total <- read.csv("./data/Labor_force_WorldBank/API_SL.TLF.TOTL.IN_DS2_en_csv_v2_2713561.csv",
                             skip=4) %>%
  mutate(laborforce2015 = X2015/1000,
         country_fix= case_when(
           Country.Name == "Czech Republic" ~ "Czechia",
           Country.Name == "United Kingdom" ~ "United Kingdom of Great Britain and Northern Ireland",
           Country.Name == "Moldova" ~ "Republic of Moldova",
           Country.Name == "Slovak Republic" ~ "Slovakia"),
         country = ifelse(!is.na(country_fix), country_fix, Country.Name)) %>%
  select(country, laborforce2015)

employment_forestry <- employment_forestry %>%
  filter(!is.na(employment_forestry)) %>%
  left_join(laborforce_total) %>%
  left_join(forestarea2015) %>%
  mutate(employment_share_laborforce = employment_forestry/laborforce2015,
         employment_share_area = employment_forestry / forest_area) %>%
  select(country, employment_forestry, laborforce2015, employment_share_laborforce, employment_share_area)
# select(forest_area, laborforce2015, area_private, area_public, area_other)


#### Combine ----
# Check country names!!!
soceco2015 <- ownership_shares2015 %>%
  left_join(protectedarea2015) %>%
  left_join(employment_forestry) %>%
  mutate(country = ifelse(country == "Czechia", "Czech Republic", country)) %>%
  # right_join(gdp_share_av) # data not in the file for Ireland, so leaving this as NA
  mutate(GDP_share = NA)


census_stats_final %>% dim()
soceco2015 %>% dim()
census_stats_final %>%
  left_join(soceco2015) %>%
  dim()

census_stats_final <- census_stats_final %>%
  left_join(soceco2015)

dim(census_stats_final)

################################################################'
## 6. Stand dynamics ----
## - Add stand dynamics table
## - Check if harvest calculations match with stand dynamics table
##
## Missing for Finland!
##
################################################################'

# Calculate stuff within the stand_dynamics table
dim(stand_dynamics)
dim(census_stats_final)
census_stats_final %>% left_join(stand_dynamics) %>% dim()

census_stats_final <- census_stats_final %>%
  left_join(stand_dynamics %>%
              select(-any_of(c("census.date", "census.n", "tmt.plot.id",
                               "plot.area", "latitude", "longitude", "country"))) )



################################################################'
## 10. NA checks and fixes  ----
################################################################'

### NAs in census.interval  ----
# Even if census.data for prev. census exists??
# --> recalculate

if(any(is.na(census_stats_final$census.interval))) {
  message("NAs in census.interval. Will recalculate if census dates available.
            New colname: census_interval")
  census_stats_final %>%
    dplyr::filter(is.na(census.interval)) %>%
    with(table(database.code, census.n))
  
  census_info %>% filter(tmt.census.id == "NFL.105130_1.1")
  census_info %>% filter(tmt.census.id == "NFL.105130_1.2")
  
  #recalculate census interval: census_interval vs (old) census.interval
  census_info0 <- census_info %>%
    mutate(census.n = census.n + 1) %>%
    rename(census.date0 = census.date) %>%
    select(tmt.plot.id, census.n, census.date0)
  
  c_interval <- census_info %>%
    select(tmt.plot.id, census.n, census.date) %>%
    left_join(census_info0) %>%
    mutate(census_interval = census.date - census.date0)
  
  ci_latest <- census_stats_final %>%
    left_join(c_interval %>% select(!census.date))
  
  summary(ci_latest$census_interval)
  
  ci_latest %>% filter(is.na(census_interval)) %>%
    select(tmt.census.id, census.date, census.date0)
  
  ci_latest %>% filter(is.na(census_interval) & !is.na(census.date)) %>%
    select(tmt.census.id, census.date, census.date0)
  
  census_info %>% filter(tmt.census.id == "NNL.31710.7")
  tree %>% filter(tmt.census.id == "NNL.31710.7")
  
  # 224 NAs left, most with NA in census.date, 15 with NA in census.date0
  
  census_stats_final <- ci_latest
} else {
  message ("All ok!
        No NAs in census interval, creating identical col: census_interval")
  census_stats_final$census_interval <- census_stats_final$census.interval
  
  # add census.date0
  census_info0 <- census_info %>%
    mutate(census.n = census.n + 1) %>%
    rename(census.date0 = census.date) %>%
    select(tmt.plot.id, census.n, census.date0)
  
  census_stats_final <- census_stats_final %>%
    left_join(census_info0) 
  
}

dim(census_stats_final)

### Harvest variables NAs ----

table(census_stats_final$n_stems_obs.HARVEST, useNA = "always")
table(census_stats_final$harvest_any, useNA = "always")
table(census_stats_final$harvest_3class, useNA = "always")


################################################################'
## 12. Final edits harvest + predictors ----
## 
################################################################'

# census_stats_final <- readRDS("./data/processed/census_info2_latest_21-01-22.rds")

### Final edits and definitions ----
census_stats_final <- census_stats_final %>%
  mutate(
    #predictors
    non_native = factor(non_native, levels=c("native", "exotic", "outside-range")),
    ba0_m2 = ba_total0,
    d0_cm = d_mean_ht0/10,
    db_country = factor(paste(database.code, substr(country, 1, 3), sep="."))
  ) 

### Filter ----
# Exclude observations with census interval > 15 years or NA
# Exclude Flanders because  weird stuff going on (could be added back if figured out).
#   Also, in NFL the mode.death code combines harvested and fallen trees.
# Exclude Finland in FUNDIV data, because more recent NFI data added in FIN.Fin

with(census_stats_final, summary(census_interval))
with(census_stats_final, summary(census_interval > 15))
with(census_stats_final, summary(n_stems_obs0))
table(census_stats_final$db_country)

census_info2_latest_prefilter <- census_stats_final

dim(census_stats_final)
census_stats_final <- census_stats_final %>%
  filter(!is.na(census_interval)) %>%
  filter(census_interval < 15) %>%
  filter(!is.na(n_stems_obs0) )
dim(census_stats_final) # nothing filtered out in this step for NIR


################################################################'
## 15. Represented forest area ----
################################################################'

## as forest_area/number of plots

plots_per_region <- census_stats_final %>%
  group_by(country, database.code) %>%
  tally()

area_rep <- plots_per_region %>%
  left_join(soceco2015 %>% 
              select(country, forest_area)) %>%
  mutate(forest_area_ha = forest_area * 1000,
         forest_area_rep = forest_area_ha / n)

# combine
census_stats_final_arearep <- census_stats_final %>%
  mutate(plot.id.ger = ifelse(database.code == "NFG",
                              gsub(pattern="_", replacement = "00", x=plot.id), 
                              NA)) %>%
  left_join(area_rep %>% select(!forest_area)) 

nrow(census_stats_final_arearep) == nrow(census_stats_final)

summary(census_stats_final_arearep$forest_area_rep)


# Combine with the final data frame
census_stats_final_arearep <- census_stats_final_arearep %>%
  select(database.code, tmt.plot.id, tmt.census.id, forest_area_rep)

census_stats_final <- census_stats_final %>%
  select(!any_of("forest_area_rep")) %>%
  left_join(census_stats_final_arearep)

# Plot and check
census_stats_final %>%
  group_by(database.code, country) %>%
  summarize(nas = sum(is.na(forest_area_rep)))


################################################################'
## 16. One obs per year ----
################################################################'

# Generate one row for each year
# If harvest_any = TRUE, assign harvest to the first of the generated rows

# census_stats_final <- readRDS("./data/processed/census_stats_final_21-02-22.rds")

find_harvest_year <- function(x) {
  # find harvest year when harvest in the middle of the census interval
  y_out <- ifelse(x %% 2 == 0, 
                  ifelse(sample(c(TRUE, FALSE)),  # even integers, randomize if going up or down from middle
                         x/2, x/2 + 1),
                  ceiling(x/2) )
  return(y_out)
}

data_annual <- census_stats_final %>%
  rowwise() %>%
  mutate(interval_years = as.integer(round(census_interval)),
         mid_interval = find_harvest_year(interval_years)) %>%
  uncount(weights = interval_years, .id="ann.id", .remove=FALSE) %>%
  mutate(status = case_when(
    !harvest_any ~ "pre-harvest",
    harvest_any & ann.id < mid_interval ~ "pre-harvest",
    harvest_any & ann.id == mid_interval ~ "harvest",
    harvest_any & ann.id > mid_interval ~ "post-harvest"))

if (any(data_annual$mid_interval %% 1 > 0) ) {
  summary(data_annual$mid_interval %% 1)
  stop("Non-integer mid_interval values present, check where is the problem!")
}


with(census_stats_final, table(db_country, harvest_any))
# with(data_annual, table(country, harvest_any))
with(data_annual, table(country, status))

# For post-harvest rows, use variables calculated without the harvested trees
data_annual <- data_annual %>%
  mutate(harvest_any = ifelse(status == "harvest",
                              harvest_any,
                              FALSE),
         harvest_3class = factor(ifelse(status == "harvest",
                                        as.character(harvest_3class),
                                        "NO_HARVEST"), levels = c("NO_HARVEST", "PARTIAL_CUT", "ALL_CUT")),
         harvest_percent_stems = ifelse(status == "harvest",
                                        harvest_percent_stems,
                                        NA),
         harvest_percent_ba = ifelse(status == "harvest",
                                     harvest_percent_ba,
                                     NA),
         harvest_size_diff = ifelse(status == "harvest",
                                    harvest_size_diff,
                                    NA),
         harvest_d_cm = ifelse(status == "harvest",
                               harvest_d_cm,
                               NA),
         harvest_size_rel = ifelse(status == "harvest",
                                   harvest_size_rel,
                                   NA),
         gini_d_nplot0 = ifelse(status != "post-harvest", 
                                gini_d_nplot0,              # for status pre-harvest or harvest use the original values
                                ifelse(is.na(gini_d_nplot.NONHARVEST), 0, gini_d_nplot.NONHARVEST)), # for post-harvest use the values without harvested trees. if no trees left, these variables will be NA and some values need to be defined
         ba0_m2 = ifelse(status != "post-harvest", 
                         ba_total0, 
                         ifelse(is.na(ba_total.NONHARVEST), 0, ba_total.NONHARVEST)),
         ba_percent_dom0 = ifelse(status != "post-harvest", ba_percent_dom0, 
                                  ifelse(is.na(ba_percent_dom.NONHARVEST), 1, ba_percent_dom.NONHARVEST)),
         species_dom0 = ifelse(status != "post-harvest", species_dom0, 
                               ifelse(is.na(species_dom.NONHARVEST), species_dom0, species_dom.NONHARVEST)),
         genus_dom0 = ifelse(status != "post-harvest", genus_dom0, 
                             ifelse(is.na(genus_dom.NONHARVEST), genus_dom0, genus_dom.NONHARVEST)),
         family_dom0 = ifelse(status != "post-harvest", family_dom0, 
                              ifelse(is.na(family_dom.NONHARVEST), family_dom0, family_dom.NONHARVEST)),
         d0_cm = ifelse(status != "post-harvest", d0_cm, 
                        ifelse(is.na(d_mean_ht.NONHARVEST), 0, d_mean_ht.NONHARVEST/10)),
         n_stems_ha0 = ifelse(status != "post-harvest", n_stems_ha0, 
                              ifelse(is.na(n_stems_ha.NONHARVEST), 0, n_stems_ha.NONHARVEST))
  )

dim(data_annual)

table(data_annual$harvest_3class)
table(data_annual$country, data_annual$harvest_3class)

#### Remove updated plots not matching sampling criteria ----

idx_include <- which(data_annual$n_stems_ha0 > 0)
data_annual <- data_annual[idx_include,]

################################################################'
## Add new species variable ----
################################################################'

census_stats_final <- census_stats_final %>%
  mutate(conifer0 = family_dom0 %in% gymno_fam$family,
         species_classes = case_when(
           genus_dom0 %in% c("Picea") ~ "Picea",
           genus_dom0 %in% c("Pinus") ~ "Pinus",
           genus_dom0 %in% c("Fagus", "Quercus") ~ "FagusQuercus",
           # genus_dom0 %in% c("Eucalyptus") ~ "PlantationSp",
           genus_dom0 %in% c("Eucalyptus") | species_dom0 == "Pinus pinaster" ~ "PlantationSp",
           TRUE & !conifer0 ~ "OtherBroadleaved",
           TRUE & conifer0 ~ "OtherConifer"
         ))

# with(census_stats_final, table(species_dom0, species_classes))
data_annual <- data_annual %>%
  mutate(conifer0 = family_dom0 %in% gymno_fam$family,
         species_classes = case_when(
           genus_dom0 %in% c("Picea") ~ "Picea",
           genus_dom0 %in% c("Pinus") ~ "Pinus",
           genus_dom0 %in% c("Fagus", "Quercus") ~ "FagusQuercus",
           # genus_dom0 %in% c("Eucalyptus")  ~ "PlantationSp",
           genus_dom0 %in% c("Eucalyptus") | species_dom0 == "Pinus pinaster" ~ "PlantationSp",
           TRUE & !conifer0 ~ "OtherBroadleaved",
           TRUE & conifer0 ~ "OtherConifer"
         ))

# with(data_annual, table(species_dom0, species_classes))

################################################################'
# Define harvest01  ----
################################################################'
# (= harvest_any but factor)
data_annual$harvest01 <- as.factor(ifelse(data_annual$harvest_any, "HARVEST", "NO-HARVEST"))
census_stats_final$harvest01 <- as.factor(ifelse(census_stats_final$harvest_any, "HARVEST", "NO-HARVEST"))

table(census_stats_final$db_country)

################################################################'
## 17. Write files ----
################################################################'

fl_name1 <- paste0("./data/processed/census_stats_final_NIR_", fl_date, ".rds")
saveRDS(census_stats_final, file=fl_name1)

fl_name2 <- paste0("./data/processed/data_annual_NIR_", fl_date, ".rds")
saveRDS(data_annual, file=fl_name2)


#############################################################################'
##
## Additional edits from 02d_perpare_RF_data.R ------------------------------
##
#############################################################################'

## Dq_mean0 not updated post-harvest! -> Update Dq_mean0 
data_annual <- data_annual %>%
  mutate(Dq_mean0 = ifelse(status != "post-harvest", Dq_mean0,
                           ifelse(is.na(Dq_mean.NONHARVEST), 0, Dq_mean.NONHARVEST))
  )

# Species classifications 

# sp classes to factor
sp_class_levels <- c("PlantationSp", "Picea", "Pinus", "FagusQuercus", "OtherConifer",
                     "OtherBroadleaved")


census_stats_final$species_classes <- factor(census_stats_final$species_classes,
                                      levels = sp_class_levels)

census_stats_final$species_classes <- factor(census_stats_final$species_classes,
                                      levels = sp_class_levels)

# alternative sp-variable, separate PlantationSp to Eucalyptus and PinusPinaster

sp_class_levels2 <- c("Eucalyptus", "PinusPinaster", "Picea", "Pinus", "FagusQuercus", "OtherConifer",
                      "OtherBroadleaved")

census_stats_final <- census_stats_final %>%
  mutate(species_classes2 = case_when(
    genus_dom0 %in% c("Picea") ~ "Picea",
    genus_dom0 %in% c("Pinus") & species_dom0 != "Pinus pinaster"  ~ "Pinus",
    genus_dom0 %in% c("Fagus", "Quercus") ~ "FagusQuercus",
    genus_dom0 %in% c("Eucalyptus") ~ "Eucalyptus",
    species_dom0 == "Pinus pinaster" ~ "PinusPinaster",
    TRUE & !conifer0 ~ "OtherBroadleaved",
    TRUE & conifer0 ~ "OtherConifer"),
    species_classes2 = factor(species_classes2, levels = sp_class_levels2)) %>%
  st_drop_geometry()

data_annual <- data_annual %>%
  mutate(species_classes2 = case_when(
    genus_dom0 %in% c("Picea") ~ "Picea",
    genus_dom0 %in% c("Pinus") & species_dom0 != "Pinus pinaster" ~ "Pinus",
    genus_dom0 %in% c("Fagus", "Quercus") ~ "FagusQuercus",
    genus_dom0 %in% c("Eucalyptus") ~ "Eucalyptus",
    species_dom0 == "Pinus pinaster" ~ "PinusPinaster",
    TRUE & !conifer0 ~ "OtherBroadleaved",
    TRUE & conifer0 ~ "OtherConifer"),
    species_classes2 = factor(species_classes2, levels = sp_class_levels2)) %>%
  st_drop_geometry()

summary(census_stats_final$species_classes2)


# Weights 
# weights based on 
#  - represented forest area
#   (( - the annualization (for data_annual only) ))

census_stats_final$rep_area_weights <- census_stats_final$forest_area_rep / sum(census_stats_final$forest_area_rep) * nrow(census_stats_final)
data_annual$rep_area_weights <- data_annual$forest_area_rep / sum(data_annual$forest_area_rep) * nrow(data_annual)

# check
"census.date0" %in% colnames(census_stats_final)
"census.date0" %in% colnames(data_annual)

# Combine with the other data ---------------------------------------------

data_annual_prev <-  read_rds("./process_harvest_sim/data/ForMMI/data_annual_06-08-24_RFready.rds")
data_census_prev <-  read_rds("./process_harvest_sim/data/ForMMI/census_stats_final_06-08-24_RFready.rds")

# data_annual

setdiff(colnames(data_annual_prev), colnames(data_annual))
setdiff(colnames(data_annual), colnames(data_annual_prev))

data_annual_prev2 <- data_annual_prev %>%
  select(any_of(colnames(data_annual)))

data_annual_out <- data_annual %>%
  select(any_of(colnames(data_annual_prev2))) %>%
  rbind(data_annual_prev2)

table(data_annual_out$country)

# census data
setdiff(colnames(data_census_prev), colnames(census_stats_final))
setdiff(colnames(census_stats_final), colnames(data_census_prev))

data_census_prev2 <- data_census_prev %>%
  select(any_of(colnames(census_stats_final)))

data_census_out <- census_stats_final %>%
  select(any_of(colnames(data_census_prev2))) %>%
  rbind(data_census_prev2)

table(data_census_out$country)

# check
"census.date0" %in% colnames(data_census_out)
"census.date0" %in% colnames(data_annual_out)

# write files
fl_annual <- paste0("./data/processed/data_annual_inclNIR_", fl_date, ".rds")
saveRDS(data_annual_out, file = fl_annual)

fl_census <- paste0("./data/processed/census_stats_final_inclNIR_", fl_date, ".rds")
saveRDS(data_census_out, file = fl_census)


