# Combine NOR data with the old stand types
# (Script copied from the UoB macbook to Puhti 7.3., first commit with org file)
#
# Update 22/4/2025: 
# (this was done mainly for Ireland but applying here too for consistency)
# - match P. sitchensis with the P. abies PFT (added id "PiceaFix" to the output file names)
#
# (original file: https://github.com/sussesu/Model_Tmt_evaluation/blob/main/src/NOR_with_old_stands.R)
#

library(tidyverse)
library(viridis)

monostand_thold <- 0.75
thold_sp_cover <- .15

# READ FILES ----

# read NOR data
datapath_NOR <- "../TreeMort-database/ForMMI_updated/Norway/processed_susanne/"
tree_NOR <- read.csv(paste0(datapath_NOR, "01_qc-treedata_TMt_NOR.csv"), row.names = 1)

plot_info_NOR <- read.csv(paste0(datapath_NOR, "04_plot-info_TMt_NOR.csv"), row.names = 1)


summary(tree_NOR$census.n)
tree_NOR <- tree_NOR %>% filter(census.n == 3)

# read list of species parametrized in LPJ-GUESS
species_guess <- read.csv("./data/species/lpjguess_species_table.csv")

# read and process shade tolerance data
shade_tol <- read.csv("./data/species/shade_tolerance/appendix_table.csv")

shade_tol$shade_tolerance <- as.numeric(map_chr(strsplit(shade_tol$Shade.tolerance, split="±"), 1))

# read list of Gymnosperm families
gymno_fam <- read.table("./data/species/gymnosperm_families.txt", 
                        skip=1, header=1)

# read number of plots where specites/group is dominant (in the prev. data set)
sp_dom_n <- read.csv("./data/species/n_species_dominant_in_plots.csv")

# Compare old stand types and the ones created with NOR included ----
# - only minor differences! ok to keep the old ones.
# species classifications original vs including NOR 

sp_classification <- read.csv("./outputs/species_classifications.csv", row.names = 1)

# sp_classification_NOR <- read.csv("./R/output/species_classifications_inclNOR.csv", row.names = 1)
# 
# 
# combinations_NOR <- read.csv("./outputs/species_combinations_final_inclNOR.csv",
#                              row.names = 1)

combinations_OLD <- read.csv("./outputs/species_combinations_final.csv",
                             row.names = 1)

# Combine sp classifications with NOR trees ---- 

tree_NOR

spclass_lst <- sapply(sp_classification$species, strsplit, split = ", ")
names(spclass_lst) <- sp_classification$sp_to_model

for(i in 1:length(spclass_lst)) {
  spclass_lst[[i]] <- data.frame(sp_to_model = rep(names(spclass_lst)[i], length(spclass_lst[[i]] )),
                                 species = spclass_lst[[i]] )
}

spclass <- do.call(rbind, spclass_lst)

# are all NOR species found here?
# Picea engelmannii not in the previous data, only 188 trees in total, combining with P. abies
summary(tree_NOR$species.cor %in% spclass$species)

tree_NOR %>%
  filter(!(species.cor %in% spclass$species)) %>%
  group_by(species.cor) %>%
  tally()

# check that all species.id == 2 ("Sitka/Lutzii/Other introduced Picea") in all Picea indet  
tree_NOR %>% filter(species.cor == "Picea indet") %>%
  with(table(species.id))

# Norway tree combinations
species_plot_NOR <- tree_NOR %>%
  mutate(species.cor = ifelse(species.cor == "Picea engelmannii", "Picea abies", species.cor),
         species.cor = ifelse(species.cor == "Picea indet", "Picea abies", species.cor), # update 4/25, P. sitchensis grouped together with P. abies
         conifer = family.cor %in% gymno_fam$family) %>%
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

species_plot_NOR <- species_plot_NOR %>%
  filter(is_mixed | (!is_mixed & species.cor == species_dom)) 

# n per species
species_plot_NOR <- species_plot_NOR %>%
  ungroup() %>%  group_by(species.cor) %>%
  mutate(n_plots = n()) %>% ungroup()

### excluded PFTs ----
# Let's use only those species-PFTs found from at least 500 plots in the previous data set
# (excluding "Ulmus glabra"        "Picea sitchensis"    "Juniperus oxycedrus")

in_model_exclude <- c("Ulmus glabra", "Picea sitchensis", "Juniperus oxycedrus")
species_plot_NOR <- species_plot_NOR %>%
  mutate(sp_in_guess = ifelse(species.cor %in% in_model_exclude, 
                              FALSE, sp_in_guess) )

with(species_plot_NOR, table(species.cor, sp_in_guess))

### shade tolerance ----
# Let's set sp with shade tolerance (Niinemets) < Q.pubescens as intolerant,
# shade tol. > T. cordata as tolerant, and between those values as intermediate

thold_intolerant <- shade_tol %>% filter(Species == "Quercus pubescens") %>% pull(shade_tolerance)
thold_tolerant <- shade_tol %>% filter(Species == "Tilia cordata") %>% pull(shade_tolerance)

species_plot_NOR <- species_plot_NOR %>%
  mutate(shade_class_new = case_when(
    shade_tolerance < thold_intolerant ~ "intolerant",
    shade_tolerance > thold_tolerant ~ "tolerant",
    TRUE ~ "intermediate" ),
    conifer_chr = ifelse(conifer, "conifer", "broadleaved"),
    class_shade_conifer = paste(shade_class_new, conifer_chr, sep="_"),
    sp_to_model = ifelse(sp_in_guess, species.cor, class_shade_conifer),
    sp_to_model = gsub(pattern=" ", replacement = "_", x=sp_to_model)
  )

unique(species_plot_NOR$sp_to_model) # in total 22 (15???? 10/3/25) species or shade/conifer classes

sp_classes_NOR <- species_plot_NOR %>%
  arrange(desc(sp_in_guess), sp_to_model) %>%
  select(species.cor, sp_to_model) %>%
  distinct() %>% 
  group_by(sp_to_model) %>% 
  summarise(species = paste(species.cor, collapse=", ")) %>% 
  arrange(desc(grepl("^[[:upper:]]", sp_to_model)))


# Combine NOR plots to old stand types ----

## create combinations
allsp_per_plot_NOR <- species_plot_NOR %>%
  filter(sp_perc_ba  > thold_sp_cover) %>%
  dplyr::select(tmt.plot.id, sp_to_model) %>%
  distinct() %>%
  left_join(sp_dom_n) %>%
  group_by(tmt.plot.id) %>%
  arrange(desc(n_dominant)) %>%
  summarize(all_sp = paste(sp_to_model, collapse=", ")) 

# compare with the old stand types
allsp_per_plot_NOR <- allsp_per_plot_NOR %>%
  left_join(combinations_OLD %>% rename(n_oldStand = n))

allsp_per_plot_NOR %>% filter(is.na(n_oldStand)) %>%
  select(all_sp) %>%  #dim()
  distinct()

fraction_covered <- sum(!is.na(allsp_per_plot_NOR$n_oldStand))/nrow(allsp_per_plot_NOR)
message(paste("Combinations cover", round(fraction_covered, 3)*100, "% of all the plots"))



###### a. drop all non-dominant euro-PFTs, if NOR combination not included in the original -----
species_plot_NOR2 <- species_plot_NOR  %>%
  arrange(tmt.plot.id) %>%
  # left_join(allsp_per_plot_NOR %>% rename (all_sp_old = all_sp)) %>%
  left_join(species_guess %>% rename(species.cor = Species_or_PFT)) %>%
  mutate(new_sp = ifelse(sp_in_guess, 
                         paste(shade_class, conifer_chr, sep="_"), 
                         paste(shade_class_new, conifer_chr, sep="_")),
         sp_to_model_new = ifelse(species.cor == species_dom, 
                                  sp_to_model,
                                  new_sp))

allsp_per_plot_NOR2 <- species_plot_NOR2 %>%
  filter(sp_perc_ba  > thold_sp_cover) %>%
  dplyr::select(tmt.plot.id, sp_to_model_new) %>%
  distinct() %>%
  left_join(sp_dom_n, by = c(sp_to_model_new = "sp_to_model")) %>%
  left_join(allsp_per_plot_NOR  %>% rename(all_sp_old = all_sp)) %>%
  # left_join(combinations_OLD, by = c(all_sp_old = "all_sp")) %>%
  group_by(tmt.plot.id, all_sp_old) %>%
  arrange(desc(n_dominant)) %>%
  summarize(all_sp_new = paste(sp_to_model_new, collapse=", "),
            old_ok = all(all_sp_old %in% combinations_OLD$all_sp),
            sp_all = ifelse(old_ok, all_sp_old, all_sp_new),
            updated_ok = all(sp_all %in% combinations_OLD$all_sp))


summary(allsp_per_plot_NOR2$updated_ok)
summary(!is.na(allsp_per_plot_NOR$n_oldStand))

fraction_covered <- sum(allsp_per_plot_NOR2$updated_ok)/nrow(allsp_per_plot_NOR2)
message(paste("Combinations cover", round(fraction_covered, 3)*100, "% of all the plots"))

na1 <- allsp_per_plot_NOR %>% filter(is.na(n_oldStand)) %>% pull(tmt.plot.id)
na2 <- allsp_per_plot_NOR2 %>% filter(!updated_ok) %>% pull(tmt.plot.id)

setdiff(na1, na2)
setdiff(na2, na1)

allsp_per_plot_NOR %>% filter(tmt.plot.id == "NOR.F15109")
allsp_per_plot_NOR2 %>% filter(tmt.plot.id == "NOR.F15109") 


###### b. keep only dominant sp (from the ones not still not included) ----
allsp_per_plot_NOR3 <- species_plot_NOR2  %>%
  left_join(allsp_per_plot_NOR2 %>%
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

combinations_n3 <- allsp_per_plot_NOR3 %>%
  group_by(all_sp) %>%
  summarise(n = n()) %>%
  arrange(desc(n))

setdiff(combinations_n3$all_sp, combinations_OLD$all_sp)

###### c. deal with remaining small classes -----

# what are tolerant broadleaves? - Acer platanoides --> combine with F. sylvatica
tolBL <- allsp_per_plot_NOR3 %>% filter(all_sp == "tolerant_broadleaved")
species_plot_NOR2 %>%
  filter(species.cor == species_dom) %>%
  filter(tmt.plot.id %in% tolBL$tmt.plot.id) %>%
  with(table(species.cor))

allsp_per_plot_NOR3$all_sp[allsp_per_plot_NOR3$all_sp == "tolerant_broadleaved"] <- "Fagus_sylvatica"

# what are tolerant conifers? - not found in Norway
"tolerant_conifer" %in% combinations_n3$all_sp

# Tilia cordata --> intermediate broadleaved
allsp_per_plot_NOR3$all_sp[allsp_per_plot_NOR3$all_sp == "Tilia_cordata"] <- "intermediate_broadleaved"

# Corylus avellana --> intolerate broadleaved
allsp_per_plot_NOR3$all_sp[allsp_per_plot_NOR3$all_sp == "Corylus_avellana"] <- "intolerant_broadleaved"

# Let's leave P. tremula

##### d. other fixes-----
# If combination of Euro-PFT and sp-group containing the Euro-PFT, keep only sp-group
# - none of these found in NOR data
allsp_per_plot_NOR3$all_sp[allsp_per_plot_NOR3$all_sp == "intermediate_broadleaved, Fraxinus_excelsior"] #<- "intolerant_broadleaved"
allsp_per_plot_NOR3$all_sp[allsp_per_plot_NOR3$all_sp == "intermediate_broadleaved, Quercus_ilex"] #<- "intolerant_broadleaved"
allsp_per_plot_NOR3$all_sp[allsp_per_plot_NOR3$all_sp == "intermediate_broadleaved, Carpinus_betulus"] #<- "intolerant_broadleaved"
allsp_per_plot_NOR3$all_sp[allsp_per_plot_NOR3$all_sp == "intermediate_broadleaved, Quercus_robur"] #<- "intolerant_broadleaved"


# check combinations again
combinations_n3 <- allsp_per_plot_NOR3 %>%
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

sp_per_cell <- allsp_per_plot_NOR3 %>% 
  left_join(plot_info_NOR %>% select(tmt.plot.id, latitude, longitude)) %>%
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


# Write files -------------------------------------------------------------

write.csv(combinations_n3, file="./outputs/added_countries/species_combinations_final_NOR_PiceaFix.csv")
write.csv(sp_per_cell, file="./outputs/added_countries/species_fractions_per_cell_NOR_PiceaFix.csv")


