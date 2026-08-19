##################################################################'
##
## Processing the HILDA+ land class data 
## to forest cover in .5 degree grid
##
## (original file: https://github.com/sussesu/Model_Tmt_evaluation/blob/main/src/HILDAplus_data_processing.R)
##
##################################################################'

library(tidyverse)
library(terra)


# Set things and read data -----------------------------------------

# input file
input_dir <- "./data/HILDAplus/hildap_vGLOB-1.0_geotiff_wgs84/hildap_GLOB-v1.0_lulc-states/"
input_file <- paste0(input_dir, "hilda_plus_2010_states_GLOB-v1-0_wgs84-nn.tif")

# output dir & files
output_dir <- "/scratch/project_2008416/Model_Tmt_evaluation/outputs/HILDAplus_processed/"
output_tif <- paste0(output_dir, "Hplus_forest_perc_2010.tif")
output_df <- paste0(output_dir, "Hplus_forest_perc_2010.csv")

# read LU data
lu2010 <- rast(input_file)

# read target grid from one of the resampled Moreno data files
target_grid <- rast("./data/update_pucher/Age_pucher_resample_05degree/agecl_1_perc.tif")

# change lu2010 extent from global to Europe

lu2010_europe <- crop(lu2010, target_grid)

# ext(lu2010) <- ext(target_grid)
# ext(lu2010) 
# ext(target_grid)

# Forest cover ratio per cell ---------------------------------------------

# raster with forests 1, others 0
lu_forest2010 <- lu2010_europe == 44

# raster with all 1
rast1 <- lu2010_europe
values(rast1) <- 1

# check
plot(lu2010_europe)
plot(lu_forest2010)
plot(rast1)

# total number of 1km cells in 1degree cell
total_cells <- resample(rast1, target_grid, method="sum")
forest_cells <- resample(lu_forest2010, target_grid, method="sum")

forest_fraction <- forest_cells / total_cells

plot(lu_forest2010)
plot(forest_cells)
plot(total_cells)
plot(forest_fraction)

# transform to data frame
forest_fraction_df <- as.data.frame(forest_fraction, xy=TRUE) %>%
  rename(Lon = x,
         Lat = y,
         forest_perc = 'hilda_plus_2010_states_GLOB-v1-0_wgs84-nn') %>%
  arrange(Lon, Lat)

# Save outputs ------------------------------------------------------------

writeRaster(forest_fraction, filename = output_tif)
write.csv(forest_fraction_df, file = output_df, row.names = FALSE)
