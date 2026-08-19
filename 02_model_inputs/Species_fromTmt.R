############################################################################'
##
## Species from Tmt data
## - Characterizing species combinations for LPJ-GUESS stand definitions
##   using the Tmt data
##
##  APPROACH:
## - Consider stand to be mixed forest is %BA of dominant sp less than XX (80%?)
## - Remove other than dominant sp. in non-mixed forests
## - For remaining species:
##   * use species-specific Euro-PFT is exists
##   * if important sp and no PFT - can this be combined with another sp?
##   * all the other sp: classify as conifer vs broadleaved and shade tolerance level
## - Within each plot, exclude those species/sp.groups with less than XX (20?) %BA coverage
## - Define stand types as combinations of species
##
## (original file: https://github.com/sussesu/Model_Tmt_evaluation/blob/main/src/Species_fromTmt.R)
##
############################################################################'

library(tidyverse)
library(sf)
library(viridis)
library(patchwork)
source("/projappl/project_2008416/formmi_management/src/read_tmt_data.R")
source("/projappl/project_2008416/formmi_management/src/basic_stats_nplot.R")

load("../ForMMI_management/outputs/basemaps_europe.RData")

###################################################################'
## Set things ----
###################################################################'

## Threshold of mono-specific stand (%BA covered by the dominant sp)
monostand_thold <- 0.75

# How many observations of Euro-PFT needed to include it separately (otherwise grouped in general groups)
n_thold_PFT <- 500

# threshold on how much species must cover of the total BA to be included
thold_sp_cover <- .15

## Run for a subset of tree data only?
run_subset <- FALSE

## exclude data sets, give db_country (database.code + . + 3-letters of country)
exclude_db <- c("NFL.Belgium", "FUN.Finland")


###################################################################'
## 1. Preps and data in ----
###################################################################'

# read list of species parametrized in LPJ-GUESS
species_guess <- read.csv("./data/species/lpjguess_species_table.csv")

# read and process shade tolerance data
shade_tol <- read.csv("./data/species/shade_tolerance/appendix_table.csv")

shade_tol$shade_tolerance <- as.numeric(map_chr(strsplit(shade_tol$Shade.tolerance, split="±"), 1))

# read list of Gymnosperm families
gymno_fam <- read.table("../ForMMI_management/data/processed/species_class/gymnosperm_families.txt", 
                        skip=1, header=1)

# give database.codes for data coming from the TMt database
db_tmt_ready <- c("FUN", "NCZ", "NFG", "NFL", "NFR", "NNL", "NSI")

##### Small definitions ----

# date string for file names
fl_date <-format(Sys.Date(), "%d-%m-%y")

# projection def
proj_lambert_conic <- "+proj=lcc +lat_1=43 +lat_2=62 +lat_0=30 +lon_0=10 +x_0=0 +y_0=0 +ellps=intl +units=m no_defs"

##### Read TMt data ----

census_stats_final <- readRDS("../ForMMI_management/data/processed/census_stats_final_19-04-22.rds") #readRDS("./data/processed/census_stats_final_19-04-22.rds")

# tree
tree <- read_tmt("treedata_biomass", 
                 datatype="Processed_data", 
                 database.code = db_tmt_ready,
                 tmt.db.dir = "../ForMMI_management/data/raw/TreeMort-database")

plot_info <- read_tmt("plot", database.code = db_tmt_ready,
                      tmt.db.dir = "../ForMMI_management/data/raw/TreeMort-database")


tree <- tree %>%
  left_join(plot_info %>% select(tmt.plot.id, country))

#### Fixes ----
tree$species.cor[tree$species.cor == "Taxus baccata "] <- "Taxus baccata"

#### Add NPO & NSW ----

# Poland
data_path_NPO <- "../ForMMI_management/data/processed/Poland_filtered/"
tree_NPO <- read.csv(paste0(data_path_NPO, "01_treedata_NPO1.csv"), row.names = 1)
plot_info_NPO <- read.csv(paste0(data_path_NPO, "04_plot_info_NPO1.csv"), row.names = 1)

tree_NPO$d <- ifelse(tree_NPO$tree.status == 1, 0, tree_NPO$d)
tree_NPO$country <- "Poland"

# alive trees with diameter as NA --> remove(?)
tree_NPO <- tree_NPO %>%
  filter(!(tree.status == 0 & is.na(d)))

tree <- rbind(tree, tree_NPO[,intersect(colnames(tree_NPO), colnames(tree))])
plot_info <- rbind(plot_info, plot_info_NPO[,intersect(colnames(plot_info_NPO), colnames(plot_info))])


# Sweden
data_path_NSW <- "/Users/suvantss/Documents/ForMMI/TMt_data_workshop/Sweden_update/output/NSW/"
tree_NSW <- read.csv(paste0(data_path_NSW, "01_qc-treedata_TMt_NSW.csv"), row.names = 1)
plot_info_NSW <- read.csv(paste0(data_path_NSW, "04_plot-info_TMt_NSW.csv"), row.names = 1)


tree_NSW[,setdiff(colnames(tree), colnames(tree_NSW))] <- NA
tree_NSW <- tree_NSW[, colnames(tree)]
tree_NSW$country <- "Sweden"

tree <- rbind(tree, tree_NSW)
plot_info <- rbind(plot_info, plot_info_NSW)


#### Finnish data ----
tree_fin <- read.csv("../ForMMI_management/data/raw/VMI/TMt_format/01_qc-treedata_TMt_FIN_18-03-22.csv")
plot_info_fin <- read.csv("../ForMMI_management/data/raw/VMI/TMt_format/04_plot-info_TMt_FIN_18-03-22.csv")

tree_fin <- tree_fin %>%
  mutate(biomass = NA,
         biomass.plot = NA,
         biomass.ha = NA,
         ba.ha = g.plot,
         country = "Finland") %>%
  select(any_of(colnames(tree)))

plot_info_fin <- plot_info_fin %>%
  select(any_of(colnames(plot_info)))

tree <- rbind(tree, tree_fin)
plot_info <- rbind(plot_info, plot_info_fin)


# check duplicates - should be all FALSE
summary(duplicated(tree$tmt.obs.id))
table(tree$database.code, tree$census.n)

# 2. Calc species fractions -------------------------------------------------------
# Only from the latest census (but nfi11 for Finland, because of the plot design change)

tree1 <- tree %>%
  filter(!(database.code == "FIN" & census.n == 12)) %>%
  mutate(db_country = paste(database.code, country, sep=".")) %>%
  filter(!db_country%in%exclude_db) %>%
  group_by(database.code) %>%
  mutate(max.census = max(census.n),
         ba = ba/1e6) %>%
  group_by(tmt.plot.id) %>%
  mutate(total.n.census = n_distinct(census.n)) %>%
  ungroup() %>%
  filter(census.n == max.census) %>% # only latest census
  filter(tree.status == 0) %>% # only living trees
  mutate(w = ifelse(tree.status == 0, 1/n.ha, NA)) %>%
  ungroup()

table(tree1$db_country)

with(tree, table(database.code, census.n))
with(tree1, table(database.code, census.n))

species_per_plot <- tree1 %>%
  mutate(conifer = family.cor %in% gymno_fam$family) %>%
  group_by(database.code, tmt.plot.id, tmt.census.id, census.n, conifer, species.cor) %>%
  summarise(ba_species = sum(ba * n.ha)) %>%
  group_by(database.code, tmt.plot.id, tmt.census.id, census.n) %>%
  mutate(ba_total = sum(ba_species),
         sp_perc_ba = ba_species / ba_total,
         ba_species_max = max(ba_species),
         ba_perc_max = ba_species_max/ba_total,
         species_dom = species.cor[ba_species == max(ba_species)][1],
         is_mixed = ba_perc_max < monostand_thold,
         sp_in_guess = species.cor%in%species_guess$Species_or_PFT)  %>%
  ungroup() %>%
  left_join(shade_tol %>% select(Species, shade_tolerance), by=c(species.cor = "Species"))

head(species_per_plot)
dim(species_per_plot)

# 3. Define mono-specific plots  ----
# (dominant sp BA > threshold %)
# - Remove species with small fractions of BA in plots defined as mono-specific
# ((- Allocate the BA to the dominant species)) - not done yet, is this necessary??

species_per_plot2 <- species_per_plot %>%
  filter(is_mixed | (!is_mixed & species.cor == species_dom)) 

# Check - should remove the minority P.abies row from this plot
species_per_plot %>% filter(tmt.plot.id == "FIN.0508012_11") %>% 
  select(tmt.plot.id, species.cor, sp_perc_ba, species_dom, is_mixed)

species_per_plot2 %>% filter(tmt.plot.id == "FIN.0508012_11") %>% 
  select(tmt.plot.id, species.cor, sp_perc_ba, species_dom, is_mixed)

species_per_plot <- species_per_plot2



# 4. Explore species and available PFTs ----

species_n <- species_per_plot %>% # add n per species
  group_by(species.cor, sp_in_guess) %>%
  summarize(n = n())  %>% ungroup() %>%
  mutate(in_shadetol = species.cor %in% shade_tol$Species,
         in_list = case_when(
           sp_in_guess ~ "guess",
           !sp_in_guess & in_shadetol ~ "shade",
           TRUE ~ "none"
         ))
  
  
ggsp_bar_all <- species_n %>%
  ggplot(aes(reorder(species.cor, -n), n, fill = in_list)) +
  geom_bar(stat="identity", alpha=.5) +
  scale_fill_manual(values = c(guess = "dark green", shade = "blue", none = "red")) +
  theme_minimal() + 
  theme(axis.text.x = element_text(size=4, angle=45, hjust=1)) 
  
ggsp_bar_50 <- species_n %>%
  arrange(desc(n)) %>%
  slice_head(n = 40) %>%
  ggplot(aes(reorder(species.cor, -n), n, fill = in_list)) +
  geom_bar(stat="identity", alpha=.5) +
  scale_fill_manual(values = c(guess = "dark green", shade = "blue", none = "red")) +
  theme_minimal() + 
  theme(axis.text.x = element_text(size=8, angle=45, hjust=1)) 

# pdf(file="./output_figures/tmt_species_barplots.pdf", width=8)
ggsp_bar_all / ggsp_bar_50
# dev.off()


# 5. Select species-specific Euro-PFTs ----

# n per species
species_per_plot <- species_per_plot %>%
  ungroup() %>%  group_by(species.cor) %>%
  mutate(n_plots = n()) %>% ungroup()

# Species with their own PFTs and number of plots they are present
in_model_n <- species_per_plot %>%
  filter(sp_in_guess) %>%
  select(species.cor, n_plots) %>%
  distinct() %>%
  arrange(n_plots)

in_model_n

in_model_exclude <- in_model_n %>%
  filter(n_plots < n_thold_PFT) %>%
  pull(species.cor)

# Let's use only those species-PFTs found from at least 500 plots 
# (excluding "Ulmus glabra"        "Picea sitchensis"    "Juniperus oxycedrus")
species_per_plot <- species_per_plot %>%
  mutate(sp_in_guess = ifelse(species.cor %in% in_model_exclude, 
         FALSE, sp_in_guess) )

with(species_per_plot, table(species.cor, sp_in_guess))


# 6. Shade tolerance ---------------------------------------------------------

## Explore shade tolerance values
shade_tol_tmt <- shade_tol %>% 
  filter(Species%in%species_n$species.cor) %>%
  left_join(species_guess, by=c(Species = "Species_or_PFT")) %>%
  mutate(shade_class = factor(shade_class, levels=c("intolerant", "intermediate", "tolerant")))

shade_mean <- mean(shade_tol_tmt$shade_tolerance)
shade_sd <- sd(shade_tol_tmt$shade_tolerance)

gg_shadedist <- ggplot(shade_tol_tmt, aes(shade_tolerance)) +
  geom_density() +
  xlab("Shade tolerance (Niinimets values)") +
  ylab("Density") +
  theme_minimal()

gg_shadedist1 <- gg_shadedist +
  geom_vline(xintercept = c(shade_mean - shade_sd,
                            shade_mean + shade_sd),
             lwd=2, col="gray50", alpha=.5)  +
  annotate(geom="text", x=c(1, 2.4, 4), y=.05,
           label=c("Intolerant\n(<mean - 1/2sd)",
                   "Intermediate",
                   "Tolerant\n(>mean + 1/2sd)"),
           hjust = 0, col="gray50") 
  
gg_shadedist2 <- gg_shadedist1 +
  geom_vline(data = shade_tol_tmt %>% filter(!is.na(shade_class)),
             aes(xintercept= shade_tolerance, col=shade_class), alpha=.7 ) +
  geom_text(data = shade_tol_tmt %>% filter(!is.na(shade_class)),
            aes(x = shade_tolerance, y = .44, hjust=1,
                label=Species, col=shade_class), angle=90) +
  theme(legend.position = "bottom") + labs(col = "shade_class (Hickler):")

gg_shadedist3 <- gg_shadedist +
  geom_vline(data = shade_tol_tmt %>% filter(Species %in% c("Quercus pubescens", "Tilia cordata") ),
             aes(xintercept= shade_tolerance, col=shade_class) ) +
  geom_text(data = shade_tol_tmt  %>% filter(Species %in% c("Quercus pubescens", "Tilia cordata") ),
            aes(x = shade_tolerance, y = .44, hjust=1,
                label=Species, col=shade_class), angle=90) +
  scale_color_manual(values = c(intermediate = "#00BA38")) +
  annotate(geom="text", x=c(1.5, 3, 4.2), y=.05,
           label=c("Intolerant\n(< Q.petrea)",
                   "Intermediate",
                   "Tolerant\n(> T.cordata)"),
           hjust = 0, col="gray50") +
  theme(legend.position = "bottom") + labs(col = "shade_class (Hickler):")

# pdf(file="./output_figures/shade_tolerance_distributions.pdf", height=5)
gg_shadedist
gg_shadedist1
gg_shadedist2
gg_shadedist3
# dev.off()

# Let's set sp with shade tolerance (Niinemets) < Q.pubescens as intolerant,
# shade tol. > T. cordata as tolerant, and between those values as intermediate

thold_intolerant <- shade_tol %>% filter(Species == "Quercus pubescens") %>% pull(shade_tolerance)
thold_tolerant <- shade_tol %>% filter(Species == "Tilia cordata") %>% pull(shade_tolerance)

species_per_plot <- species_per_plot %>%
  mutate(shade_class_new = case_when(
    shade_tolerance < thold_intolerant ~ "intolerant",
    shade_tolerance > thold_tolerant ~ "tolerant",
    TRUE ~ "intermediate" ),
    conifer_chr = ifelse(conifer, "conifer", "broadleaved"),
    class_shade_conifer = paste(shade_class_new, conifer_chr, sep="_"),
    sp_to_model = ifelse(sp_in_guess, species.cor, class_shade_conifer),
    sp_to_model = gsub(pattern=" ", replacement = "_", x=sp_to_model)
  )

unique(species_per_plot$sp_to_model) # in total 22 species or shade/conifer classes

sp_classes <- species_per_plot %>%
  arrange(desc(sp_in_guess), sp_to_model) %>%
  select(species.cor, sp_to_model) %>%
  distinct() %>% 
  group_by(sp_to_model) %>% 
  summarise(species = paste(species.cor, collapse=", ")) %>% 
  arrange(desc(grepl("^[[:upper:]]", sp_to_model)))

write.csv(sp_classes, file="./R/output/species_classifications.csv")

# 7. Define combinations -----------------------------------------------------

# How many times sp/pft dominant sp in data 
sp_dom_n <- species_per_plot %>%
  filter(species.cor == species_dom) %>%
  group_by(sp_to_model, sp_in_guess) %>%
  summarize(n_dominant = n()) %>%
  arrange(desc(sp_in_guess), desc(n_dominant))

#
allsp_per_plot <- species_per_plot %>%
  filter(sp_perc_ba  > thold_sp_cover) %>%
  dplyr::select(tmt.plot.id, sp_to_model) %>%
  distinct() %>%
  left_join(sp_dom_n) %>%
  group_by(tmt.plot.id) %>%
  arrange(desc(n_dominant)) %>%
  summarize(all_sp = paste(sp_to_model, collapse=", ")) 

combinations_n <- allsp_per_plot %>%
  # select(tmt.plot.id, all_sp) %>%
  # distinct() %>%
  group_by(all_sp) %>%
  summarise(n = n()) %>%
  arrange(desc(n))

# combinations_n <- species_per_plot %>%
#   filter(sp_perc_ba  > .20) %>%
#   dplyr::select(tmt.plot.id, sp_to_model) %>%
#   distinct() %>%
#   left_join(sp_dom_n) %>%
#   group_by(tmt.plot.id) %>%
#   arrange(n_dominant) %>%
#   summarize(all_sp = paste(sp_to_model, collapse=", ")) %>%
#   group_by(all_sp) %>%
#   summarise(n = n()) %>%
#   arrange(desc(n))

combinations_n

fraction_covered <- sum(combinations_n$n[combinations_n$n > 1000])/sum(combinations_n$n)
message(paste("Combinations with n>1000 cover", round(fraction_covered, 2)*100, "% of all the plots"))

ggplot(combinations_n, aes(x = 1:nrow(combinations_n), y = cumsum(n))) +
  geom_line() +
  geom_hline(yintercept = sum(combinations_n$n), lty=2, col="gray50") +
  geom_vline(xintercept = sum(combinations_n$n > 1000), lty=2, col="gray50")


#### Reduce number of combinations ----
###### a. if less than 1000 obs for combination, drop non-dominant Euro-PFTs to general classes ----

species_per_plot2 <- species_per_plot  %>%
  left_join(species_guess %>% rename(species.cor = Species_or_PFT)) %>%
  left_join(allsp_per_plot %>%
              left_join(combinations_n)) %>%
  mutate(include_spclass = n > 1000,
         new_sp = ifelse(sp_in_guess, 
                         paste(shade_class, conifer_chr, sep="_"), 
                         paste(shade_class_new, conifer_chr, sep="_")),
         sp_to_model = ifelse(species.cor == species_dom, 
                              sp_to_model,
                              new_sp))

allsp_per_plot2 <- species_per_plot2 %>%
  filter(sp_perc_ba  > thold_sp_cover) %>%
  # filter(tmt.plot.id == "FIN.0510006_9") %>% # for testing
  dplyr::select(tmt.plot.id, sp_to_model, include_spclass) %>%
  distinct()  %>%
  left_join(sp_dom_n) %>%
  left_join(allsp_per_plot %>% rename(all_sp_old = all_sp)) %>%
  group_by(tmt.plot.id) %>%
  arrange(desc(n_dominant)) %>%
  summarize(all_sp = paste(sp_to_model, collapse=", "),
         all_sp = ifelse(include_spclass, all_sp_old, all_sp)) %>%
  distinct()
              # ifelse(include_spclass,
              #               all_sp_old,
              #               paste(sp_to_model, collapse=", ")) ) 

combinations_n2 <- allsp_per_plot2 %>%
  # select(tmt.plot.id, all_sp) %>%
  # distinct() %>%
  group_by(all_sp) %>%
  summarise(n = n()) %>%
  arrange(desc(n))

fraction_covered <- sum(combinations_n2$n[combinations_n2$n > 1000])/sum(combinations_n2$n)
message(paste("Round2 : Combinations with n>1000 cover", round(fraction_covered, 2)*100, "% of all the plots"))


# paste(sp_to_model, collapse=", ")


#check example NSW.875849203

allsp_per_plot %>%
  filter(tmt.plot.id == "NSW.875849203")

species_per_plot %>%
  filter(tmt.plot.id == "NSW.875849203") %>%
  select(tmt.plot.id, species.cor, species_dom, ba_species, sp_to_model)

species_per_plot2 %>%
  filter(tmt.plot.id == "NSW.875849203") %>%
  select(tmt.plot.id, species.cor, species_dom, new_sp, sp_to_model)

allsp_per_plot2 %>%
  filter(tmt.plot.id == "NSW.875849203")

###### b. keep only dominant sp (from the ones not still not included) ----

allsp_per_plot3 <- species_per_plot2  %>%
  mutate(include_spclass = n > 1000) %>%
  filter(species.cor == species_dom) %>%
  filter(sp_perc_ba  > thold_sp_cover) %>%
  select(tmt.plot.id, sp_to_model, include_spclass) %>%
  distinct()  %>%
  left_join(sp_dom_n) %>%
  left_join(allsp_per_plot %>% rename(all_sp_old = all_sp)) %>%
  group_by(tmt.plot.id) %>%
  arrange(desc(n_dominant)) %>%
  summarize(all_sp = paste(sp_to_model, collapse=", "),
            all_sp = ifelse(include_spclass, all_sp_old, all_sp)) %>%
  distinct()

combinations_n3 <- allsp_per_plot3 %>%
  group_by(all_sp) %>%
  summarise(n = n()) %>%
  arrange(desc(n))

sp_under1000 <- combinations_n3 %>% filter(n < 1000) %>% as.data.frame()

message("Species groups still under 1000 observations: \n", paste(capture.output(sp_under1000), collapse="\n"))

fraction_covered <- sum(combinations_n2$n[combinations_n3$n > 1000])/sum(combinations_n2$n)
message(paste("Round3 : Combinations with n>1000 cover", round(fraction_covered, 2)*100, "% of all the plots"))


###### c. deal with remaining small classes -----

# what are tolerant broadleaves? - n=109, Acer platanoides --> combine with F. sylvatica
tolBL <- allsp_per_plot3 %>% filter(all_sp %in% sp_under1000$all_sp[3])
species_per_plot2 %>% 
  filter(species.cor == species_dom) %>%
  filter(tmt.plot.id %in% tolBL$tmt.plot.id) %>%
  with(table(species.cor))

allsp_per_plot3$all_sp[allsp_per_plot3$all_sp == "tolerant_broadleaved"] <- "Fagus_sylvatica"

# what are tolerant conifers? - n = 28, 6 different sp --> combine with P. abies
tolCON <- allsp_per_plot3 %>% filter(all_sp %in% sp_under1000$all_sp[5])
species_per_plot2 %>% 
  filter(species.cor == species_dom) %>%
  filter(tmt.plot.id %in% tolCON$tmt.plot.id) %>%
  with(table(species.cor))

allsp_per_plot3$all_sp[allsp_per_plot3$all_sp == "tolerant_conifer"] <- "Picea_abies"

# Tilia cordata, n = 216 --> intermediate broadleaved
allsp_per_plot3$all_sp[allsp_per_plot3$all_sp == "Tilia_cordata"] <- "intermediate_broadleaved"

# Corylus avellana, n = 98 --> intolerate broadleaved
allsp_per_plot3$all_sp[allsp_per_plot3$all_sp == "Corylus_avellana"] <- "intolerant_broadleaved"

# Let's leave P. tremula with n=898

##### d. other fixes-----
# If combination of Euro-PFT and sp-group containing the Euro-PFT, keep only sp-group
allsp_per_plot3$all_sp[allsp_per_plot3$all_sp == "intermediate_broadleaved, Fraxinus_excelsior"] <- "intolerant_broadleaved"
allsp_per_plot3$all_sp[allsp_per_plot3$all_sp == "intermediate_broadleaved, Quercus_ilex"] <- "intolerant_broadleaved"
allsp_per_plot3$all_sp[allsp_per_plot3$all_sp == "intermediate_broadleaved, Carpinus_betulus"] <- "intolerant_broadleaved"
allsp_per_plot3$all_sp[allsp_per_plot3$all_sp == "intermediate_broadleaved, Quercus_robur"] <- "intolerant_broadleaved"


# check combinations again
combinations_n3 <- allsp_per_plot3 %>%
  group_by(all_sp) %>%
  summarise(n = n()) %>%
  arrange(desc(n))


# barplot

combinations_n3 %>%
  ggplot(aes(n, reorder(all_sp, n), fill=n)) +
  geom_bar(stat="identity") +
  ylab("") +  xlab("") +
  theme_minimal()

# Sp groups in the grid ---------------------------------------------------

cell_offset <- .25 # offsetting cell center to something else than .0 (and .5) degrees
cellsize <- .5

sp_per_cell <- allsp_per_plot3 %>% 
  left_join(plot_info %>% select(tmt.plot.id, latitude, longitude)) %>%
  mutate(cell.y = round((latitude + cell_offset)/cellsize),
         cell.x = round((longitude + cell_offset)/cellsize),
         lat = cell.y * .5 - cell_offset,
         lon = cell.x * .5 - cell_offset) %>%
  group_by(lat, lon, all_sp) %>%
  summarise(n_sp_group = n()) %>%
  mutate(n_all = sum(n_sp_group),
         prob = n_sp_group/n_all,
         n_sp = n_distinct(all_sp)) 

sp_per_cell %>% select(all_sp, n_sp_group, n_all, prob) %>% 
  filter(lat > 65 & n_all > 20) %>%
  as.data.frame() %>% head(n=20)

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

with(sp_per_cell %>%
       # filter(prob > 0.01) %>%
       select(lat, lon, n_sp) %>% distinct(),
     summary(n_sp))

combinations_n3

# Write files -------------------------------------------------------------

write.csv(combinations_n3, file="./R/output/species_combinations_final.csv")
write.csv(sp_per_cell, file="./R/output/species_fractions_per_cell.csv")



     