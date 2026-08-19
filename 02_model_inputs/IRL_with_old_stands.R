# Combine NIR data with the old stand types
# (file created from NOR_with_old_stands.R 10/3/2025)
#
# Update 22/4/2025: 
# - match P. sitchensis with the P. abies PFT (added id "PiceaFix" to the output file names)
#
# (original file: https://github.com/sussesu/Model_Tmt_evaluation/blob/main/src/IRL_with_old_stands.R)
#

library(tidyverse)
library(viridis)

monostand_thold <- 0.75
thold_sp_cover <- .15

# READ FILES ----

# read NIR data
datapath_NIR <- "../TreeMort-database/ClimbForest_new/NIR/"
tree_NIR <- read.csv(paste0(datapath_NIR, "01_treedata-biomass_TMt_NIR.csv"), row.names = 1)

plot_info_NIR <- read.csv(paste0(datapath_NIR, "04_plot-info_TMt_NIR.csv"), row.names = 1)


table(tree_NIR$census.n)
tree_NIR <- tree_NIR %>% filter(census.n == 4)

# read list of species parametrized in LPJ-GUESS
species_guess <- read.csv("./data/species/lpjguess_species_table.csv")

# read and process shade tolerance data
shade_tol <- read.csv("./data/species/shade_tolerance/appendix_table.csv")

shade_tol$shade_tolerance <- as.numeric(map_chr(strsplit(shade_tol$Shade.tolerance, split="±"), 1))

# read list of Gymnosperm families
gymno_fam <- read.table("./data/species/gymnosperm_families.txt", 
                        skip=1, header=1)

# read number of plots where species/group is dominant (in the prev. data set)
sp_dom_n <- read.csv("./data/species/n_species_dominant_in_plots.csv")

sp_classification <- read.csv("./outputs/species_classifications.csv", row.names = 1)

combinations_OLD <- read.csv("./outputs/species_combinations_final.csv",
                             row.names = 1)

# Combine sp classifications with NIR trees ---- 

tree_NIR

spclass_lst <- sapply(sp_classification$species, strsplit, split = ", ")
names(spclass_lst) <- sp_classification$sp_to_model

for(i in 1:length(spclass_lst)) {
  spclass_lst[[i]] <- data.frame(sp_to_model = rep(names(spclass_lst)[i], length(spclass_lst[[i]] )),
                                 species = spclass_lst[[i]] )
}

spclass <- do.call(rbind, spclass_lst)

# are all NIR species found here?
# 15 "new" species names to old list, partially subspecies, hybrids and typos
# --> edit

summary(tree_NIR$species.cor %in% spclass$species)

tree_NIR %>%
  filter(!(species.cor %in% spclass$species)) %>%
  group_by(species.cor) %>%
  tally()

# subspecies or typos / other marking fixes
tree_NIR$species.cor[tree_NIR$species.cor == "salix alba"] <- "Salix alba"
tree_NIR$species.cor[tree_NIR$species.cor == "Salix sp."] <- "Salix indet"
tree_NIR$species.cor[tree_NIR$species.cor == "Pinus silvestris"] <- "Pinus sylvestris"
tree_NIR$species.cor[tree_NIR$species.cor%in%c("Pinus contorta v. NC", "Pinus contorta v. SC",
                                              "Pinus contorta v. inland", "Pinus contorta v. lulu")] <- "Pinus contorta"
tree_NIR$species.cor[tree_NIR$species.cor == "Pinus nigra v. Arnold"] <- "Pinus nigra"
tree_NIR$species.cor[tree_NIR$species.cor == "Notofagus procera"] <- "Nothofagus procera" # fixing the typo in genus name


# relassifications
tree_NIR$species.cor[tree_NIR$species.cor == "Larix x eurolepis"] <- "Larix decidua" # Larix x eurolepis is a hybrid between L. decidua and L. kaempferi

# Let's just keep these as is --> will fall into the general categories
tree_NIR$species.cor[tree_NIR$species.cor == "Ulmus procera"] # or to "Ulmus minor"? # because synonym U. minor ssp. minor https://powo.science.kew.org/results?q=Ulmus+procera 
tree_NIR$species.cor[tree_NIR$species.cor == "Eucalyptus gunnii"] # or to "Eucalyptus indet" ?
tree_NIR$species.cor[tree_NIR$species.cor == "Chamaecyparis lawsonia"] # this is also found in the prev TMt data sets, but dropped out from the sp. combinations (low % per stand?)

newSp_NIR <- setdiff(tree_NIR$species.cor, spclass$species) # these are left as new ones, check later that they are assigned ok to the general groups

# grep("Nothofagus", unique(tree$species.cor), value = TRUE) # Checks after reading in trees with lines from from Species_fromTMt_puhti.R
# grep("Not", unique(shade_tol$Species), value = TRUE)

# Ireland tree combinations
species_plot_NIR <- tree_NIR %>%
  mutate(conifer = family.cor %in% gymno_fam$family,
         species.cor_old = species.cor,
         species.cor = ifelse(species.cor == "Picea sitchensis", "Picea abies", species.cor)) %>% # update 4/25, P. sitchensis grouped together with P. abies
  group_by(database.code, tmt.plot.id, tmt.census.id, census.n, conifer, species.cor) %>%
  summarise(ba_species = sum(ba * n.ha)) %>%
  group_by(database.code, tmt.plot.id, tmt.census.id, census.n) %>%
  mutate(ba_total = sum(ba_species),
         sp_perc_ba = ba_species / ba_total,
         ba_species_max = max(ba_species),
         ba_perc_max = ba_species_max/ba_total,
         species_dom = species.cor[ba_species == max(ba_species)][1],
         is_mixed = ba_perc_max < monostand_thold,
         sp_in_guess = species.cor%in%species_guess$Species_or_PFT) %>%
  ungroup() %>%
  left_join(shade_tol %>% select(Species, shade_tolerance), by=c(species.cor = "Species"))

species_plot_NIR <- species_plot_NIR %>%
  filter(is_mixed | (!is_mixed & species.cor == species_dom)) 

# Check - new species still in after filtering for monospecific stands and min. thold_sp_cover
species_plot_NIR %>%
  filter(species.cor %in% newSp_NIR) %>%
  filter(sp_perc_ba  > thold_sp_cover)

# n per species
species_plot_NIR <- species_plot_NIR %>%
  ungroup() %>%  group_by(species.cor) %>%
  mutate(n_plots = n()) %>% ungroup()

### excluded PFTs ----
# Let's use only those species-PFTs found from at least 500 plots in the previous data set
# (excluding "Ulmus glabra"        "Picea sitchensis"    "Juniperus oxycedrus")

in_model_exclude <- c("Ulmus glabra", "Picea sitchensis", "Juniperus oxycedrus")

species_plot_NIR %>%
  filter(species.cor %in% in_model_exclude) %>%
  group_by(species.cor) %>%
  tally()

species_plot_NIR <- species_plot_NIR %>%
  mutate(sp_in_guess = ifelse(species.cor %in% in_model_exclude, 
                              FALSE, sp_in_guess) )

with(species_plot_NIR, table(species.cor, sp_in_guess))

### shade tolerance ----
# Let's set sp with shade tolerance (Niinemets) < Q.pubescens as intolerant,
# shade tol. > T. cordata as tolerant, and between those values as intermediate

thold_intolerant <- shade_tol %>% filter(Species == "Quercus pubescens") %>% pull(shade_tolerance)
thold_tolerant <- shade_tol %>% filter(Species == "Tilia cordata") %>% pull(shade_tolerance)

species_plot_NIR <- species_plot_NIR %>%
  mutate(shade_class_new = case_when(
    shade_tolerance < thold_intolerant ~ "intolerant",
    shade_tolerance > thold_tolerant ~ "tolerant",
    TRUE ~ "intermediate" ),
    conifer_chr = ifelse(conifer, "conifer", "broadleaved"),
    class_shade_conifer = paste(shade_class_new, conifer_chr, sep="_"),
    sp_to_model = ifelse(sp_in_guess, species.cor, class_shade_conifer),
    sp_to_model = gsub(pattern=" ", replacement = "_", x=sp_to_model)
  )

unique(species_plot_NIR$sp_to_model) 

species_plot_NIR %>% 
  filter(species.cor %in% c(in_model_exclude, newSp_NIR)) %>%
  select(species.cor, sp_to_model) %>%
  distinct()
  
sp_classes_NIR <- species_plot_NIR %>%
  arrange(desc(sp_in_guess), sp_to_model) %>%
  select(species.cor, sp_to_model) %>%
  distinct() %>% 
  group_by(sp_to_model) %>% 
  summarise(species = paste(species.cor, collapse=", ")) %>% 
  arrange(desc(grepl("^[[:upper:]]", sp_to_model)))


# Combine NIR plots to old stand types ----

## create combinations
allsp_per_plot_NIR <- species_plot_NIR %>%
  filter(sp_perc_ba  > thold_sp_cover) %>%
  dplyr::select(tmt.plot.id, sp_to_model) %>%
  distinct() %>%
  left_join(sp_dom_n) %>%
  group_by(tmt.plot.id) %>%
  arrange(desc(n_dominant)) %>%
  summarize(all_sp = paste(sp_to_model, collapse=", ")) 

# compare with the old stand types
allsp_per_plot_NIR <- allsp_per_plot_NIR %>%
  left_join(combinations_OLD %>% rename(n_oldStand = n))

allsp_per_plot_NIR %>% filter(is.na(n_oldStand)) %>%
  select(all_sp) %>%  #dim()
  distinct()

fraction_covered <- sum(!is.na(allsp_per_plot_NIR$n_oldStand))/nrow(allsp_per_plot_NIR)
message(paste("Combinations cover", round(fraction_covered, 3)*100, "% of all the plots"))


###### a. drop all non-dominant euro-PFTs, if NIR combination not included in the original -----
species_plot_NIR2 <- species_plot_NIR  %>%
  arrange(tmt.plot.id) %>%
  # left_join(allsp_per_plot_NIR %>% rename (all_sp_old = all_sp)) %>%
  left_join(species_guess %>% rename(species.cor = Species_or_PFT)) %>%
  mutate(new_sp = ifelse(sp_in_guess, 
                         paste(shade_class, conifer_chr, sep="_"), 
                         paste(shade_class_new, conifer_chr, sep="_")),
         sp_to_model_new = ifelse(species.cor == species_dom, 
                                  sp_to_model,
                                  new_sp))

allsp_per_plot_NIR2 <- species_plot_NIR2 %>%
  filter(sp_perc_ba  > thold_sp_cover) %>%
  dplyr::select(tmt.plot.id, sp_to_model_new) %>%
  distinct() %>%
  left_join(sp_dom_n, by = c(sp_to_model_new = "sp_to_model")) %>%
  left_join(allsp_per_plot_NIR  %>% rename(all_sp_old = all_sp)) %>%
  # left_join(combinations_OLD, by = c(all_sp_old = "all_sp")) %>%
  group_by(tmt.plot.id, all_sp_old) %>%
  arrange(desc(n_dominant)) %>%
  summarize(all_sp_new = paste(sp_to_model_new, collapse=", "),
            old_ok = all(all_sp_old %in% combinations_OLD$all_sp),
            sp_all = ifelse(old_ok, all_sp_old, all_sp_new),
            updated_ok = all(sp_all %in% combinations_OLD$all_sp))


summary(allsp_per_plot_NIR2$updated_ok)
summary(!is.na(allsp_per_plot_NIR$n_oldStand))

fraction_covered <- sum(allsp_per_plot_NIR2$updated_ok)/nrow(allsp_per_plot_NIR2)
message(paste("Combinations cover", round(fraction_covered, 3)*100, "% of all the plots"))

na1 <- allsp_per_plot_NIR %>% filter(is.na(n_oldStand)) %>% pull(tmt.plot.id)
na2 <- allsp_per_plot_NIR2 %>% filter(!updated_ok) %>% pull(tmt.plot.id)

setdiff(na1, na2)
setdiff(na2, na1)

allsp_per_plot_NIR %>% filter(tmt.plot.id == "NIR.10335")
allsp_per_plot_NIR2 %>% filter(tmt.plot.id == "NIR.10335")


###### b. keep only dominant sp (from the ones not still not included) ----
allsp_per_plot_NIR3 <- species_plot_NIR2  %>%
  left_join(allsp_per_plot_NIR2 %>%
              select(tmt.plot.id, sp_all, updated_ok) %>%
              rename(sp_all_old = sp_all,
                     include_spclass = updated_ok)) %>%
  filter(species.cor == species_dom) %>%
  filter(sp_perc_ba  > thold_sp_cover) %>%
  select(tmt.plot.id, sp_to_model, include_spclass, sp_all_old) %>%
  distinct()  %>%
  left_join(sp_dom_n) %>%
  group_by(tmt.plot.id) %>%
  arrange(desc(n_dominant)) %>%
  summarize(sp_all_new = paste(sp_to_model, collapse=", "),
            all_sp = ifelse(include_spclass, sp_all_old, sp_all_new)) %>%
  distinct()

combinations_n3 <- allsp_per_plot_NIR3 %>%
  group_by(all_sp) %>%
  summarise(n = n()) %>%
  arrange(desc(n))

setdiff(combinations_n3$all_sp, combinations_OLD$all_sp)

###### c. deal with remaining small classes -----

# what are tolerant broadleaves? - Acer platanoides --> combine with F. sylvatica -- These not present in NIR data, but keeping the script here
tolBL <- allsp_per_plot_NIR3 %>% filter(all_sp == "tolerant_broadleaved")

species_plot_NIR2 %>%
  filter(species.cor == species_dom) %>%
  filter(tmt.plot.id %in% tolBL$tmt.plot.id) %>%
  with(table(species.cor))

allsp_per_plot_NIR3$all_sp[allsp_per_plot_NIR3$all_sp == "tolerant_broadleaved"] <- "Fagus_sylvatica"

# what are tolerant conifers? In NIR: 1 plot with Sequoia sempervirens, 1 plot with Tsuga heterophylla --> combine with P. abies
"tolerant_conifer" %in% combinations_n3$all_sp

tolCON <- allsp_per_plot_NIR3 %>% filter(all_sp %in% "tolerant_conifer")
species_plot_NIR2 %>% 
  filter(species.cor == species_dom) %>%
  filter(tmt.plot.id %in% tolCON$tmt.plot.id) %>%
  with(table(species.cor))

allsp_per_plot_NIR3$all_sp[allsp_per_plot_NIR3$all_sp == "tolerant_conifer"] <- "Picea_abies"

# Tilia cordata (3 plots) --> intermediate broadleaved
allsp_per_plot_NIR3$all_sp[allsp_per_plot_NIR3$all_sp == "Tilia_cordata"] <- "intermediate_broadleaved"

# Corylus avellana (12 plots) --> intolerate broadleaved
allsp_per_plot_NIR3$all_sp[allsp_per_plot_NIR3$all_sp == "Corylus_avellana"] <- "intolerant_broadleaved"

# Let's leave P. tremula

##### d. other fixes-----
# If combination of Euro-PFT and sp-group containing the Euro-PFT, keep only sp-group
# - none of these found in NIR data
allsp_per_plot_NIR3$all_sp[allsp_per_plot_NIR3$all_sp == "intermediate_broadleaved, Fraxinus_excelsior"] #<- "intolerant_broadleaved"
allsp_per_plot_NIR3$all_sp[allsp_per_plot_NIR3$all_sp == "intermediate_broadleaved, Quercus_ilex"] #<- "intolerant_broadleaved"
allsp_per_plot_NIR3$all_sp[allsp_per_plot_NIR3$all_sp == "intermediate_broadleaved, Carpinus_betulus"] #<- "intolerant_broadleaved"
allsp_per_plot_NIR3$all_sp[allsp_per_plot_NIR3$all_sp == "intermediate_broadleaved, Quercus_robur"] #<- "intolerant_broadleaved"

# check combinations again
combinations_n3 <- allsp_per_plot_NIR3 %>%
  group_by(all_sp) %>%
  summarise(n = n()) %>%
  arrange(desc(n))

summary(combinations_n3$all_sp %in% combinations_OLD$all_sp)

# barplot
combinations_n3 %>%
  ggplot(aes(n, reorder(all_sp, n), fill=n)) +
  geom_bar(stat="identity") +
  ylab("") +  xlab("") +
  theme_minimal()


# Sp groups in the grid ---------------------------------------------------

cell_offset <- .25 # offsetting cell center to something else than .0 (and .5) degrees
cellsize <- .5

sp_per_cell <- allsp_per_plot_NIR3 %>% 
  left_join(plot_info_NIR %>% select(tmt.plot.id, latitude, longitude)) %>%
  mutate(cell.y = round((latitude + cell_offset)/cellsize),
         cell.x = round((longitude + cell_offset)/cellsize),
         lat = cell.y * .5 - cell_offset,
         lon = cell.x * .5 - cell_offset) %>%
  group_by(lat, lon, all_sp) %>%
  summarise(n_sp_group = n()) %>%
  mutate(n_all = sum(n_sp_group),
         prob = n_sp_group/n_all,
         n_sp = n_distinct(all_sp))


sp_per_cell %>%
  # filter(prob > 0.01) %>%
  select(lat, lon, n_sp) %>% distinct() %>%
  ggplot(aes(lon, lat, col=n_sp)) +
  geom_point(size=.5) +
  scale_color_viridis() +
  coord_fixed() +
  theme_minimal() +
  ggtitle("Number of species combinations per cell")

sp_per_cell %>%
  # filter(prob > 0.01) %>%
  select(lat, lon, n_sp) %>% distinct() %>%
  ggplot(aes(n_sp)) + geom_histogram(bins=23) +
  xlab("number of species groups per cell") +
  theme_minimal()

ggplot(sp_per_cell, aes(lon, lat, col = n_sp)) + geom_point(size = 10)

# Write files -------------------------------------------------------------

write.csv(combinations_n3, file="./outputs/added_countries/species_combinations_final_NIR_PiceaFix.csv")
write.csv(sp_per_cell, file="./outputs/added_countries/species_fractions_per_cell_NIR_PiceaFix.csv")
