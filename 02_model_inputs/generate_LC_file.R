#############################################################'
##
## Creating the LC input file for LPJ-GUESS
## S. Suvanto
## - Process Pucher data to LC ins file
## - Reference year 2010 (Pucher data from 2000-2010) 
## - Combine with processed HILDA+ data to include BARREN land class (=no forest)
##
## (original file: https://github.com/sussesu/Model_Tmt_evaluation/blob/main/src/generate_stand_types.R)
##
#############################################################'

library(tidyverse)
library(terra)
library(sf)
library(patchwork)
library(viridis)


# Set things --------------------------------------------------------------

# settings
n_years <- 210 # how many years to consider
y_ref <- 2010 # reference year

# last age class as natural or not?
oldest_as_natural <- FALSE

# input files
input_dir_orig <- "./data/update_pucher/Age/"
input_dir_resampled <- "./data/update_pucher/Age_pucher_resample_05degree/"

# read forest fraction per cell in 2010
forest_perc_2010 <- read.csv("./outputs/HILDAplus_processed/Hplus_forest_perc_2010.csv")

# output files
out_dir <- "./outputs/guess_input_files/"
out_file_ForNat <- paste0(out_dir, "LC_europe_nat_for_",
                          y_ref - n_years +1, "_",
                          y_ref, 
                          "_Pucher_noNatural_HildaPlus.txt")

# Read files --------------------------------------------------------------

## Original Moreno files
input_fls_orig <- list.files(input_dir_orig, 
                        pattern="perc_*.*\\.tif$",
                        full.names = TRUE)

age_orig <- rast(input_fls_orig)

## Resampled to .5 degree grid as weighted average
## resampling with GDAL, script in ./gdal_commands/resample_wAv.sh
input_dir_resampled <- list.files(input_dir_resampled, 
                             pattern="perc_*.*\\.tif$",
                             full.names = TRUE)

age_resampled <- rast(input_dir_resampled)

## Code used to get the extent files for GDAL script
ext_age <- ext(age_orig)
ext_grid <- ext(c(xmin = floor(ext_age$xmin),
                  xmax = ceiling(ext_age$xmax),
                  ymin = floor(ext_age$ymin),
                  ymax = ceiling(ext_age$ymax) ) )

print(ext_grid)

# Checks ------------------------------------------------------------------

## Sum of age classes remains 1 in resampled data

age_sum_resample <- sum(age_resampled)
plot(age_sum_resample)

max(abs(as.data.frame(age_sum_resample)$sum -1 )) # largest deviation from 1

## Age distribution across Europe remains same across data transformations

gg_agebars_orig <- age_orig %>%
  as.data.frame(xy = TRUE) %>%
  pivot_longer(cols=agecl_1_perc:agecl_8_perc) %>%
  group_by(name) %>%
  summarize(total_age_group = sum(value*(.113^2))) %>%
  ggplot(aes(name, total_age_group)) +
  geom_bar(stat="identity") +
  ggtitle("Original data")

gg_agebars_resample <- age_resampled %>%
  as.data.frame(xy = TRUE) %>%
  pivot_longer(cols=agecl_1_perc:agecl_8_perc) %>%
  group_by(name) %>%
  summarize(total_age_group = sum(value*(.5^2))) %>%
  ggplot(aes(name, total_age_group)) +
  geom_bar(stat="identity") +
  ggtitle("Resampled to .5 degree as weighted average")

gg_agebars_orig + gg_agebars_resample

plot(age_orig)
plot(age_resampled)


# Transform to LC file format ---------------------------------------------
# Age classes: 
#   1.	0-20
#   2.	21-40
#   3.	41-60
#   4.	61-80
#   5.	81-100
#   6.	101-120
#   7.	121-140
#   8.	> 140 years (set as NATURAL or as 140-240??)

if(oldest_as_natural) {
  age_class_info <- data.frame(age_class = 1:8,
                               age_min = c(0, 21, 41, 61, 81, 101, 121, 141)) %>%
    mutate(years_in_ageclass = 20,
           effective_from = ifelse(age_min < 141, 
                                   n_years - age_min - years_in_ageclass + 1,
                                   -1),
           effective_to = ifelse(age_min < 141,
                                 n_years - age_min,
                                 -1) )
} else {
  age_class_info <- data.frame(age_class = 1:8,
                               age_min = c(0, 21, 41, 61, 81, 101, 121, 141)) %>%
    mutate(years_in_ageclass = c(rep(20, 7), n_years - 20*7),
           effective_from = n_years - age_min - years_in_ageclass + 1,
           effective_to = n_years - age_min )
}



age_df <- age_resampled %>%
  as.data.frame(xy = TRUE) %>%
  pivot_longer(cols=agecl_1_perc:agecl_8_perc,
               names_prefix = "agecl_",
               names_to = "age_class",
               values_to = "fraction") %>%
  mutate(age_class = as.numeric(gsub(pattern="_perc", replacement = "", age_class))) %>%
  left_join(age_class_info)

# Check that each grid-cell sums to 1
age_df %>% 
  group_by(x, y) %>% 
  summarize(sum_frac = sum(fraction)) %>% 
  with(summary(sum_frac))

# small deviations from 1 in prev, so scaling to always sum to 1
age_df <- age_df %>%
  group_by(x, y) %>% 
  mutate(fraction = fraction/sum(fraction),
         frac_sum = sum(fraction)) %>%
  ungroup()

# check again - SHOULD BE ALL 1
summary(age_df$frac_sum)

# age_test <- age_df %>% 
#   group_by(x, y) %>%
#   mutate(some141 = any(age_class == 8 & fraction > 0.2)) %>%
#   ungroup() %>% filter(some141) %>%  slice_head(n=8)

allocate_change <- function(fraction, years_in_ageclass, freq, y.id) {
  frac_out <- fraction/(years_in_ageclass/freq)
  # change_y_idx <- seq(0, years_in_ageclass, freq) + 1
  # frac_out <- ifelse(y.id %in% change_y_idx, frac_out, 0)
  frac_out <- ifelse( (y.id-1) %% freq == 0, frac_out, 0)
  return(frac_out)
}

fractions_uniform_peryear <- age_df %>%
  uncount(weights = n_years, .remove=FALSE, .id = "y.id") %>%
  mutate(fraction = ifelse(y.id >= effective_from & y.id <= effective_to,
                           ifelse(age_class < 8 ,
                                  allocate_change(fraction, years_in_ageclass, freq=1, y.id),
                                  allocate_change(fraction, years_in_ageclass, freq=10, y.id)),
                           0) ) %>%
  group_by(x, y, age_class) %>%
  mutate(fraction_cumsum = cumsum(fraction)) %>%
  group_by(x, y, y.id) %>%
  summarize(fraction.total = sum(fraction_cumsum)) %>% ungroup() %>%
  mutate(year = y_ref - n_years + y.id) %>%
  rename(longitude = x,
         latitude = y)

fractions_uniform_peryear %>%
  ggplot(aes(year, fraction.total, col = latitude, group=paste(longitude, latitude, sep=","))) +
  geom_line(alpha=.1)  + geom_hline(yintercept = c(0,1), lty=2) +
  scale_color_viridis(direction=-1)

# Format to NATURAL and FOREST --------------------------------------------
# cols: Lon Lat year NATURAL FOREST

lc_out <- fractions_uniform_peryear %>%
  rename(Lon = longitude,
         Lat = latitude) %>%
  mutate(FOREST = round(fraction.total, 7),
         NATURAL = 1 - FOREST) %>%
  select(Lon, Lat, year, NATURAL, FOREST)

# Include forest fraction per cell ----------------------------------------

lc_forest_perc <- lc_out %>%
  left_join(forest_perc_2010)

# plot cells where HILDA data is missing - these excluded 
# (no missing values now after switching to HILDA+ - all should be FALSE on the map!)
ggplot(lc_forest_perc %>%
         select(Lon, Lat, forest_perc) %>%
         distinct(), aes(Lon, Lat, col = is.na(forest_perc))) + geom_point()

# scale NATURAL and FOREST so that they sum to forest_perc
lc_w_barren <- lc_forest_perc %>%
  filter(!is.na(forest_perc)) %>%
  mutate(BARREN = 1 - forest_perc,
         NATURAL_new = NATURAL * forest_perc,
         FOREST_new = FOREST * forest_perc) %>%
  rowwise() %>%
  mutate(new_sum = sum(BARREN, NATURAL_new, FOREST_new),
         sum_nat_for = sum(NATURAL_new, FOREST_new)) %>%
  ungroup() 


summary(lc_w_barren$new_sum) # check that scaled values sum to 1
summary(lc_w_barren$sum_nat_for - lc_w_barren$forest_perc) # check that Nat and For sum to forest_perc

# clean
lc_out_final <- lc_w_barren %>%
  select(Lon, Lat, year, NATURAL_new, FOREST_new, BARREN) %>%
  rename(NATURAL= NATURAL_new,
         FOREST = FOREST_new) %>%
  mutate(year = as.integer(year),
         NATURAL = round(NATURAL, 7),
         FOREST = round(FOREST, 7),
         BARREN = round(BARREN, 7) ) %>%
  as.data.frame()

str(lc_out_final)

# Visualize

pdf(file="./outputs/figures/LC_by_cell_by_year_UPDATED_03-25.pdf", width=7, height=3)
lc_out_final %>%
  pivot_longer(cols = NATURAL:BARREN,
               names_to = "landtype",
               values_to = "fraction") %>%
  mutate(landtype = factor(landtype, levels=c("BARREN", "NATURAL", "FOREST"))) %>%
  ggplot(aes(year, fraction, col = Lat, group=paste(Lon, Lat, sep=","))) +
  geom_line(alpha=.1)  + 
  facet_wrap(landtype ~ .) +
  geom_hline(yintercept = c(0,1), lty=2) +
  scale_color_viridis(direction=-1) +
  theme_minimal()
dev.off()

# Output LC file ----------------------------------------------------------

write.table(format(lc_out_final, scientific = FALSE, digits=7),  # always 7 digits in output
            file = out_file_ForNat, 
            row.names = FALSE, quote = FALSE, sep="\t")


# ## .5 grid for the cells where I'm using TmT data in the harvest analysis
# 
# tmt_fl <- "../ForMMI_management/data/processed/census_stats_final_19-04-22.rds"
# tmt_census_stats <- readRDS(tmt_fl)
# 
# find_cell_center <- function(coordinate, cellsize=.5) {
#   coord_cell_center <- round(coordinate - cellsize/2, digits=1) + cellsize/2
#   return(coord_cell_center)
# }
# 
# target_grid <- tmt_census_stats %>%
#   select(longitude, latitude) %>%
#   mutate(lon_cell_center = round(longitude - target_cell_size/2) + target_cell_size/2,
#          lat_cell_center = round(latitude - target_cell_size/2) + target_cell_size/2)
# 
# target_grid %>%
#   as.data.frame() %>%
#   head()


