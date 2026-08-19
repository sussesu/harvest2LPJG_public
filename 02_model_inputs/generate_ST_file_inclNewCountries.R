#########################################################'
##
## Generate ST file and gridlist
## - stand types and fractions from TMt data
## (file copied here from macbook version generate_ST_file_inclNOR.R 11/3/25, edited from there)
##
## (original file: https://github.com/sussesu/Model_Tmt_evaluation/blob/main/src/generate_ST_file_inclNewCountries.R)
##
#########################################################'

library(dplyr)
library(tidyr)
library(ggplot2)

# Settings ----------------------------------------------------------------

n_thold <- 0 # how many obs needed to keep cell in?
p_thold <- 0.01 # what fraction of cell a stand type must cover to keep it in?

out_file_ST <- "./outputs/guess_input_files/ST_forest_tmt_1801_2010_Pucher_wNorIrl_nthold0_PiceaFix.txt"
out_file_gridlist <- "./outputs/guess_input_files/gridlist_tmt_wNorIrl_nthold0.txt"
# out_file_gridlistTest <- "./R/output/guess_input_files/gridlist_tmt_test.txt"


# Read data ---------------------------------------------------------------
lc <- read.table("./outputs/guess_input_files/LC_europe_nat_for_1801_2010_Pucher_noNatural_HildaPlus.txt", header=1)

sp_per_cell <- read.csv("./outputs/from_macbook/species_fractions_per_cell.csv", row.names=1)
sp_per_cell_NOR <- read.csv("./outputs/added_countries/species_fractions_per_cell_NOR_PiceaFix.csv", row.names = 1)
sp_per_cell_NIR <- read.csv("./outputs/added_countries/species_fractions_per_cell_NIR_PiceaFix.csv", row.names = 1)

stands <- read.csv("./outputs/from_macbook/stands_table.csv")

ggplot(sp_per_cell %>% filter(lat > 50), aes(lon, lat)) + 
  geom_point() +
  geom_point(data = sp_per_cell_NOR, col= 2, pch = 2) +
  geom_point(data = sp_per_cell_NIR, col = 3, pch = 2)

# Combine NOR -------------------------------------------------------------
# There are shared grid cells between Norway and Sweden, so the information
# needs to be combined from the two countries.
sp_per_cell %>% head()
sp_per_cell_NOR %>% head()

sp_per_cell_FULL <- sp_per_cell %>% 
  select(!any_of(c("n_sp", "prob"))) %>%
  full_join(sp_per_cell_NOR %>% 
              select(!any_of(c("n_sp", "prob"))) %>%
              rename(n_sp_group_NOR = n_sp_group,
                     n_all_NOR = n_all)) %>%
  group_by(lon, lat) %>%
  mutate(in_NOR = any(!is.na(n_sp_group_NOR)),
         in_ORG = any(!is.na(n_sp_group)),
         in_BOTH = in_NOR & in_ORG) %>%
  ungroup() %>%
  mutate(n_sp_group_NOR = replace_na(n_sp_group_NOR, 0),
         n_sp_group = replace_na(n_sp_group, 0),
         n_all_NOR = replace_na(n_all_NOR, 0),
         n_all = replace_na(n_all, 0),
         
         n_sp_group_FULL = n_sp_group_NOR + n_sp_group,
         n_all_FULL = n_all_NOR + n_all,
         
         prob = n_sp_group_FULL/n_all_FULL
  ) %>%
  group_by(lat, lon) %>%
  mutate(n_sp = n_distinct(all_sp)) %>%
  ungroup()


ggplot(sp_per_cell_FULL, aes(lon, lat, 
                             col = in_BOTH)) +
  geom_point(alpha=0.5)

# sp_per_cell_FULL %>% 
#   filter(in_BOTH) %>%
#   select(lat, lon, all_sp, n_sp_group:n_all_NOR, n_sp_group_FULL:n_sp) %>%
#   View()

sp_per_cell_CLEAN <- sp_per_cell_FULL %>%
  select(lat, lon, all_sp, n_sp_group_FULL,
         n_all_FULL, prob, n_sp) %>%
  rename(n_sp_group = n_sp_group_FULL,
         n_all = n_all_FULL)

# Combine NIR -------------------------------------------------------------
# These are spatially completely separate, so can just be added to the prev data frame

sp_per_cell_CLEAN %>% head()
sp_per_cell_NIR %>% head()

sp_per_cell_CLEAN2 <- rbind(sp_per_cell_CLEAN, sp_per_cell_NIR)

ggplot(sp_per_cell_CLEAN2, aes(lon, lat, col = all_sp)) + geom_point() +
  facet_wrap(all_sp ~ .) +
  theme(legend.position = "none")

# Format STs --------------------------------------------------------------

st_table <- sp_per_cell_CLEAN2 %>%
  filter(n_all >= n_thold) %>%
  filter(prob >= p_thold) %>%
  group_by(lat, lon) %>% # update probs after removing stands in prev. line
  mutate(n_all = sum(n_sp_group),
         prob = n_sp_group / n_all,
         n_sp = n()) %>%
  ungroup() %>%
  left_join(stands %>% select(all_sp, stand_name)) %>% # get stand names
  select(lat, lon, stand_name, prob) %>%
  arrange(stand_name) %>%
  rename(Lon = lon,
         Lat = lat) %>%
  left_join(lc %>%
              select(Lon, Lat, year, FOREST)) %>% # many-to-many warning ok? -> many stands in cell to many years in cell
  mutate(prob_FOREST = round(prob * FOREST, 7)) %>%
  pivot_wider(id_cols = c("Lat", "Lon", "year"),
              names_from=stand_name, 
              values_from = prob_FOREST, 
              values_fill = 0) %>%
  select(Lon, Lat, year, starts_with("ForestST")) %>%
  filter(!is.na(year)) %>%
  as.data.frame() 

# check that only one row per lat/lon/year - should be all 1's!
st_table %>% group_by(Lon, Lat, year) %>% tally() %>% with(summary(n))

dim(st_table)

ggplot(st_table, aes(year, ForestST01, group=paste(Lon, Lat))) +
  geom_line()

# Create gridlist ---------------------------------------------------------

gridlist <- st_table %>%
  select(Lon, Lat) %>%
  distinct() %>%
  arrange(Lon, Lat)

ggplot(gridlist, aes(Lon, Lat)) + geom_point()

gridlist_test <- gridlist %>%
  slice_sample(n=20)

ggplot(gridlist, aes(Lon, Lat)) + 
  geom_point(col="gray50") +
  geom_point(data=gridlist_test, col=1)

# Write to file -----------------------------------------------------------

write.table(format(st_table, #%>% filter(Lon == 28.25 & Lat == 66.25) %>% select(Lon, Lat, year, ForestST01, ForestST02, ForestST03),
                   scientific = FALSE, digits=7),  # always 7 digits in output
            file = out_file_ST, 
            row.names = FALSE, quote = FALSE, sep="\t")

write.table(gridlist,
            col.names = FALSE,
            file = out_file_gridlist, 
            row.names = FALSE, quote = FALSE, sep="\t")

# write.table(gridlist_test,
#             col.names = FALSE,
#             file = out_file_gridlistTest, 
#             row.names = FALSE, quote = FALSE, sep="\t")



# Add ST03B for Nordics ---------------------------------------------------
# (this is standalone bit from the code above to add the ST03B stand to add Betula PFT for this stand in the Nordics)

# st_table <- read.table( "./outputs/guess_input_files/ST_forest_tmt_1801_2010_Pucher_wNorIrl_nthold0_PiceaFix.txt",
#                         header = 1)

st_table <- read.table( "./outputs/guess_input_files/gridlistExtent/ST_forest_tmt_1801_2010_Pucher_wNorIrl_nthold0_PiceaFix_gridlistExtent.txt",
                        header = 1)

ggplot(st_table %>% filter(year == 2010), aes(Lon, Lat, col = ForestST03 > 0)) + geom_point() # check


st_tableB <- st_table %>%
  mutate(ForestST03B = ifelse(Lat >= 55.25 & Lon > 0, ForestST03, 0),
         ForestST03 = ifelse(Lat >= 55.25 & Lon > 0, 0, ForestST03))

ggplot(st_tableB %>% filter(year == 2010), aes(Lon, Lat, col = ForestST03 > 0)) + geom_point() # check
ggplot(st_tableB %>% filter(year == 2010), aes(Lon, Lat, col = ForestST03B > 0)) + geom_point() # check


# out_file_ST_B <- "./outputs/guess_input_files/ST_forest_tmt_1801_2010_Pucher_wNorIrl_nthold0_PiceaFix_ST03B.txt"
out_file_ST_B <- "./outputs/guess_input_files/gridlistExtent/ST_forest_tmt_1801_2010_Pucher_wNorIrl_nthold0_PiceaFix_ST03B_gridlistExtent.txt"

write.table(format(st_tableB,
                   scientific = FALSE, digits=7),  # always 7 digits in output
            file = out_file_ST_B, 
            row.names = FALSE, quote = FALSE, sep="\t")

