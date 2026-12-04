# Data-driven forest harvesting set-up for LPJ-GUESS

## General description
This repository contains the R codes for the article:  "Data-driven model representation of forest harvesting in Europe – integrating harvest information from forest inventories to LPJ-GUESS"  (submitted to Journal of Advances in Modeling Earth Systems, preprint/publications details will be added here once available).

The repository is divided into three folders:

1. 01_prob_harvest/ contains the code for deriving the harvest input files from the NFI data (preprint section 2)
2. 02_model_inputs/ contains the creation of additional input files needed for the gridded LPJ-GUESS simulations (land cover, stands)
3. 03_processing_simulations/ contains code used to process the simulation results into the figures presented in the preprint

The contents of each folder are further described below.

## 1. Probabilistic harvest

Folder: src/ 

* Contains files with function definitions sourced in other script files. 

File: 00_Tmt_processing_Ireland.R

* Adds Ireland to the data set (other countries processed earlier in https://github.com/sussesu/harvestregimes-public).

File: 00_create_harvest_grid_1deg.R

* Calculates summarized variables in 1 degree grid for the cluster analysis.

File: 05b_harvest_grouping_fromGrid.R.

* Carries our cluster analysis for defining the harvest regions.

File: 06_create_harvest_matrices_fromAnnual.R

* Creates harvest matrices, containing harvest variable values on DBH-BA class combinations.
* Writes the LPJ-GUESS input files for the probabilistic harvest.

File: 07_visualise_harvest_matrices_2025.R

* Visualization of the cluster analysis (Fig. 2).
* Visualizes the harvest matrices (Fig. 3).

File: 07b_harvest_check_NFI_MS.R

* Checks harvest rules against observed harvest in data (Fig. 4).


## 2. Other model inputs

### Land cover (LC) input

File: HILDAplus_data_processing.R

* Processes Hilda+ landcover data to forest cover grid in 0.5 resolution.

File: resample_wAv.sh

* Resamples forest age data to a 0.5 resolution grid.

File: generate_LC_file.R

* Generates landcover (LC) input file for the LPJ-GUESS gridded simulations.
* Uses the forest cover file created with HILDA+ and forest age data as inputs.

### Stand (ST) input

File: Species_fromTmt.R

* Creates simplified list of species combinations from the species combinations observed in forest inventory data. These are used for defining allowed species in different stand types in the LPJ-GUESS simulations.
* Writes out files: (1) list of final species combinations and (2) fractions of plots within each species combination in a grid.

File: NOR_with_old_stands.R

* Matches plots in the Norwegian NFI data with the stand types (= species combinations) created in the *Species_fromTmt.R* file and calculates fractions of plots within each stand type.
* This is done because data from Norway was incorporated in the work after the stand types had been defined.

File: IRL_with_old_stands.R

* Matches plots in the Irish NFI data with the stand types (= species combinations) created in the *Species_fromTmt.R* file and calculates fractions of plots within each stand type.
* This is done because data from Ireland was incorporated in the work after the stand types had been defined.

File: generate_ST_file_inclNewCountries.R

* Generates ST (stand) input file for LPG-GUESS simulations.
* Generates gridlist file for the gridded LPJ-GUESS simulations

File: generate_stand_types.R

* Generates a text file with the stand type definitions, which can then be copied to the ins file.

## 3. Processing of simulations

File: 00_process_FEdata.R

* Processes reported national values from the State of Europe's Forests report (Forest Europe)

File: 01_gridded_simulations_ms.R

* Processes and visualizes the gridded simulation results (Figs. 6 and 7)

File: 02_site_simulations_ms.R

* Process and visualise the site simulation results (Fig. 5)