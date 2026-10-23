############################################################################'
##
## Process country-level statistics to be compared to simulations
##
## UPDATE 6/26: Add fellings to file
##
############################################################################'

library(tidyverse)
library(patchwork)

datadir <- "/scratch/project_2008416/lpjg_harvest_cleanFolder/data/original/"

outdir <- "/scratch/project_2008416/lpjg_harvest_cleanFolder/outputs/reported_values_comparison/"


### Forest Europe files ----

# Forest area 2015 (FRA, seems to be same as in the SoEF report)
forestArea_FRA <- read.csv2(paste0(datadir, "Europe_reported_stats/panEuropean-2025-dataExport-forestArea2015-2026-06-01.csv"),
                            skip = 1, na.strings = "")
forestArea_FRA <- forestArea_FRA[1:45,] # skip last two lines containing metadata details

colnames(forestArea_FRA) <- c("country", "Forest_1000ha_FRA", "FAWS_1000ha_FRA")
forestArea_FRA$country <- gsub(pattern = " (Desk study)", replacement = "", x = forestArea_FRA$country, fixed = TRUE)
forestArea_FRA$country <- gsub(pattern = " (Kingdom of the)", replacement = "", x = forestArea_FRA$country, fixed = TRUE)
forestArea_FRA$country <- gsub(pattern = " of Great Britain and Northern Ireland", replacement = "", x = forestArea_FRA$country, fixed = TRUE)
forestArea_FRA$country <- gsub(pattern = "Republic of ", replacement = "", x = forestArea_FRA$country, fixed = TRUE)
forestArea_FRA$country <- gsub(pattern = "Czech Republic", replacement = "Czechia", x = forestArea_FRA$country, fixed = TRUE)

forestArea_FRA$Forest_1000ha_FRA <- as.numeric(forestArea_FRA$Forest_1000ha_FRA)
forestArea_FRA$FAWS_1000ha_FRA   <- as.numeric(forestArea_FRA$FAWS_1000ha_FRA )


# Fellings (FRA) - all forest area
fellings_FRA <- read.csv2(paste0(datadir, "Europe_reported_stats/panEuropean-incrementAndFellings2015_allForests_formatted.csv"), 
                          na.strings = "")

fellings_FRA <- fellings_FRA[1:45,] # skip last two empty lines 

fellings_FRA$Country <- gsub(pattern = " (Desk study)", replacement = "", x = fellings_FRA$Country, fixed = TRUE)
fellings_FRA$Country <- gsub(pattern = " (Kingdom of the)", replacement = "", x = fellings_FRA$Country, fixed = TRUE)
fellings_FRA$Country <- gsub(pattern = "Czech Republic", replacement = "Czechia", x = fellings_FRA$Country, fixed = TRUE)
fellings_FRA$Country <- gsub(pattern = " of Great Britain and Northern Ireland", replacement = "", x = fellings_FRA$Country, fixed = TRUE)
fellings_FRA$Country <- gsub(pattern = "Republic of ", replacement = "", x = fellings_FRA$Country, fixed = TRUE)

colnames(fellings_FRA) <- gsub(pattern = "..", replacement = ".", x = colnames(fellings_FRA), fixed = TRUE)

fellings_FRA <- fellings_FRA %>%
  mutate(across(Fellings.Total:Felling.Natural.losses, as.numeric))

# Fellings FAWS only

fellings_FAWS <- read.csv2(paste0(datadir, "Europe_reported_stats/panEuropean-incrementAndFellings2015_FAWSonly_formatted.csv"), 
                           na.strings = "")

fellings_FAWS <- fellings_FAWS[1:45,] # skip last two empty lines 

fellings_FAWS$Country <- gsub(pattern = " (Desk study)", replacement = "", x = fellings_FAWS$Country, fixed = TRUE)
fellings_FAWS$Country <- gsub(pattern = " (Kingdom of the)", replacement = "", x = fellings_FAWS$Country, fixed = TRUE)
fellings_FAWS$Country <- gsub(pattern = "Czech Republic", replacement = "Czechia", x = fellings_FAWS$Country, fixed = TRUE)
fellings_FAWS$Country <- gsub(pattern = " of Great Britain and Northern Ireland", replacement = "", x = fellings_FAWS$Country, fixed = TRUE)
fellings_FAWS$Country <- gsub(pattern = "Republic of ", replacement = "", x = fellings_FAWS$Country, fixed = TRUE)

colnames(fellings_FAWS) <- gsub(pattern = "..", replacement = ".", x = colnames(fellings_FAWS), fixed = TRUE)

fellings_FAWS <- fellings_FAWS %>%
  mutate(across(Fellings.Total.FAWS:Felling.Natural.losses.FAWS, as.numeric))


# Combine fellings and forest area

fellings_FRA <- fellings_FRA %>%
  left_join(fellings_FAWS) %>%
  left_join(forestArea_FRA, by = c(Country = "country"))


# Removals - from SoEF 2020 report
harvests_SoEF <- read.table(paste0(datadir, "Europe_reported_stats/RoundwoodRemovals_1990_2015.txt"),
                            skip = 1, header = 2,
                            na.strings = "-")

harvests_SoEF$Country <- gsub(pattern = "_", replacement = " ", x = harvests_SoEF$Country)
harvests_SoEF$Country <- ifelse(harvests_SoEF$Country == "Czech Republic", "Czechia", harvests_SoEF$Country)
harvests_SoEF$Country <- gsub(pattern = "Republic of ", replacement = "", x = harvests_SoEF$Country, fixed = TRUE)
harvests_SoEF$Country <- gsub(pattern = "Turkey", replacement = "Türkiye", x = harvests_SoEF$Country, fixed = TRUE)


colnames(harvests_SoEF) <- gsub(pattern = "m3perha", replacement = "m3perhaFAWS", x = colnames(harvests_SoEF))
colnames(harvests_SoEF) <- gsub(pattern = "Vol", replacement = "RemovalVol", x = colnames(harvests_SoEF))

harvests_SoEF <- harvests_SoEF %>%
  select(Country, Forest_area_1000ha, contains("2015")) %>%
  mutate(RemovalVol_2015_m3perha = RemovalVol_2015_1000m3 / Forest_area_1000ha)

# ggplot(harvests_SoEF,
#        aes(RemovalVol_2015_m3perha, RemovalVol_2015_m3perhaFAWS)) + 
#   geom_point() +
#   geom_abline(intercept = 0, slope = 1, lty = 2) +
#   geom_text(aes(RemovalVol_2015_m3perha, RemovalVol_2015_m3perhaFAWS, label = Country), 
#             nudge_x=0.3, nudge_y = 0.1)


str(harvests_SoEF)

### NAI stats ----
### from Avitabile et al. 2024
nai_stats <- read.csv2(paste0(datadir, "EuropeForestMaps_Avitabile2024/NAI_stats_forest_area.csv"))
nai_stats <- nai_stats %>%
  mutate(ForestArea_2015_ha = as.numeric(gsub(pattern = " ", replacement = "", ForestArea_2015_ha)),
         NAI_m3_yr = as.numeric(gsub(pattern = " ", replacement = "", NAI_m3_yr)),
         NAI_m3_ha_yr  = as.numeric(gsub(pattern = " ", replacement = "", NAI_m3_ha_yr))
  ) 

nai_stats_country <- nai_stats %>%
  filter(ISO == NUTS) %>%
  mutate(COUNTRY = ifelse(COUNTRY == "Czech Republic", "Czechia", COUNTRY))



# Calculate per area variable for fellings -------------------------------

fellings_FRA <- fellings_FRA %>%
  mutate(Fellings_m3perha = Fellings.Total/Forest_1000ha_FRA)

# Combine FRA, SoEF and Avitabile ----------------------------------------------

head(fellings_FRA)
head(harvests_SoEF)

stats2015_combined <- fellings_FRA %>%
  left_join(harvests_SoEF)  %>%
  left_join(nai_stats_country %>%
              select(COUNTRY, ForestArea_2015_ha, NAI_m3_yr, NAI_m3_ha_yr),
            by = c(Country = "COUNTRY")) #%>%
# mutate(Removal_percent_NAI_Avitabile = RemovalVol_2015_1000m3/(NAI_m3_yr/1000),
#        Fellings_percent_NAI_Avitabile = Fellings.Total/(NAI_m3_yr/1000),
#        Removal_percent_NAI = RemovalVol_2015_1000m3/Net.annual.increment,
#        Fellings_percent_NAI = Fellings.Total/Net.annual.increment)


# Compare --------------------------------------------

### Forest area ---- 
# - slight differences in FRA vs SoEF?? Avitabile has the same as SoEF
ggplot(stats2015_combined, aes(Forest_1000ha_FRA, Forest_area_1000ha)) + geom_point() + geom_abline(slope = 1, intercept = 0)
ggplot(stats2015_combined, aes(ForestArea_2015_ha/1000, Forest_area_1000ha)) + geom_point() + geom_abline(slope = 1, intercept = 0)

stats2015_combined %>%
  filter(Country == "Netherlands") %>%
  select(Country, Forest_1000ha_FRA, Forest_area_1000ha)

### Removals vs Fellings ----
# Removals vs Fellings, total
ggcomp_totfellings <- ggplot(stats2015_combined, aes(RemovalVol_2015_1000m3/1000, Fellings.Total/1000)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  geom_text(aes(RemovalVol_2015_1000m3/1000, Fellings.Total/1000, label = Country), 
            nudge_x=0.3, nudge_y = 0.1, alpha = 0.2) +
  coord_cartesian(ylim=c(0,100)) +
  ylab("Total fellings 2015, million m3\n(FAO/UNECE/ForestEurope)") +
  xlab("Total roundwood removals 2015, million m3\n(SoEF 2020)")+
  ggtitle("Comp. to TOTAL FELLINGS")

ggcomp_fawsfellings <- ggplot(stats2015_combined, aes(RemovalVol_2015_1000m3/1000, Fellings.Total.FAWS/1000)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  geom_text(aes(RemovalVol_2015_1000m3/1000, Fellings.Total.FAWS/1000, label = Country), 
            nudge_x=0.3, nudge_y = 0.1, alpha = 0.2)  +
  coord_cartesian(ylim=c(0,100)) +
  ylab("Fellings from FAWS 2015, million m3\n(FAO/UNECE/ForestEurope)") +
  xlab("Total roundwood removals 2015, million m3\n(SoEF 2020)") +
  ggtitle("Comp. to FELLINGS FROM FAWS")

ggcomp_totfellings + ggcomp_fawsfellings
ggsave(
  paste0(outdir, "RemovalsVsFellings_scatters.png"),
  width=8, height = 3.5, unit = "in")

# Removals vs Fellings, per ha
ggplot(stats2015_combined, aes(RemovalVol_2015_m3perha, Fellings_m3perha)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  geom_text(aes(RemovalVol_2015_m3perha, Fellings_m3perha, label = Country), 
            nudge_x=0.3, nudge_y = 0.1, alpha = 0.2) +
  ggtitle("Fellings vs Removals, per ha")
ggsave(
  paste0(outdir, "RemovalsVsFellings_perHa_scatters.png"),
  width=4.5, height = 4, unit = "in")

stats2015_combined %>%
  filter(RemovalVol_2015_1000m3 > Fellings.Total)

# Fellings FAWS vs total forest area

ggplot(stats2015_combined, aes(Fellings.Total.FAWS, Fellings.Total)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  geom_text(aes(label = Country), 
            nudge_x=0.3, nudge_y = 0.1, alpha = 0.2)

### NAI ----
# NAI for total forest area Avitabile vs FAO

gg_nai <- ggplot(stats2015_combined, aes(NAI_m3_yr/1000, Net.annual.increment)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  geom_text(aes(label = Country), 
            nudge_x=0.3, nudge_y = 0.1, alpha = 0.2) +
  coord_cartesian(ylim=c(0, 125000)) +
  ylab("NAI, 1000 m3\n(FAO/UNECE/Forest Europe)") +
  xlab("NAI, 1000 m3\nAvitabile et al.")


gg_naiFAWS <- ggplot(stats2015_combined, aes(NAI_m3_yr/1000, Net.annual.increment.FAWS)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  geom_text(aes(label = Country), 
            nudge_x=0.3, nudge_y = 0.1, alpha = 0.2) +
  coord_cartesian(ylim=c(0, 125000)) +
  ylab("NAI, FAWS, 1000 m3\n(FAO/UNECE/Forest Europe)") +
  xlab("NAI, 1000 m3\nAvitabile et al.")

gg_nai / gg_naiFAWS
ggsave(
  paste0(outdir, "NAI_FAO_vs_Avitabile_scatters.png"),
  width=4.5, height = 8, unit = "in")

# Fellings percent from NAI: NAI from Avitabile vs FRA?

ggplot(stats2015_combined, aes(Fellings.Total/(NAI_m3_yr/1000), Fellings.Total/Net.annual.increment)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  geom_text(aes(label = Country), 
            alpha = 0.2) +
  coord_fixed(ylim = c(0,1.25), xlim = c(0,1.25)) +
  ggtitle("Fellings/NAI comparison") +
  ylab("Fellings/NAI\n(NAI from FAO/UNECE/Forest Europe") +
  xlab("Fellings/NAI\n(NAI from Avitabile et al.)")
ggsave(
  paste0(outdir, "PercNAIFelled_FAO_vs_Avitabile_scatters.png"),
  width=5, height = 4.5, unit = "in")

# Missing values ----------------------------------------------------------
# - in countries included in the simulations
# - missing values for France and Spain

stats2015_combined %>%
  select(Country, Fellings.Total, Fellings_m3perha, Net.annual.increment, Forest_1000ha_FRA) %>%
  filter(Country %in% c("Finland", "Sweden", "Norway", "Poland", "Germany", "Czechia", "Switzerland", "Netherlands", "France", "Spain", "Ireland"))

# France: reported values available for FAWS, let's use those
fellings_FAWS %>% filter(Country == "France")
stats2015_combined %>% filter(Country == "France")

stats2015_combined %>%
  filter(Country == "France") %>%
  select(NAI_m3_yr, Net.annual.increment.FAWS, )

stats2015_combined$Fellings.Total[stats2015_combined$Country == "France"] <- fellings_FAWS$Fellings.Total.FAWS[fellings_FAWS$Country == "France"]
stats2015_combined$Net.annual.increment[stats2015_combined$Country == "France"] <- fellings_FAWS$Net.annual.increment.FAWS[fellings_FAWS$Country == "France"]

# Spain: 
# - NAI and removals reported, fellings missing
# - use data from other countries to approximate f's from r's

fellings_FAWS %>% filter(Country == "Spain")
stats2015_combined %>% filter(Country == "Spain")


stats2015_combined <- stats2015_combined %>%
  mutate(ratio_fellings_removals = Fellings.Total/RemovalVol_2015_1000m3)

ggplot(stats2015_combined, aes(ratio_fellings_removals)) +
  geom_vline(aes(xintercept = ratio_fellings_removals), col ="gray70")  +
  geom_density() +
  # geom_vline(xintercept = mean(stats2015_combined$ratio_fellings_removals, na.rm=TRUE), lwd = 1.5, col = 2)
  geom_vline(xintercept = median(stats2015_combined$ratio_fellings_removals, na.rm=TRUE), lwd = 1.5, col = 2)

stats2015_combined %>% filter(ratio_fellings_removals > 1)

ratio_RemovalsToFellings <- median(stats2015_combined$ratio_fellings_removals, na.rm=TRUE)

stats2015_combined$Fellings.Total[stats2015_combined$Country == "Spain"] <- ratio_RemovalsToFellings * stats2015_combined$RemovalVol_2015_1000m3[stats2015_combined$Country == "Spain"]

# calc fellings per ha
stats2015_combined <- stats2015_combined %>%
  mutate(Fellings_m3perha = ifelse(is.na(Fellings_m3perha),
                                   Fellings.Total / Forest_1000ha_FRA,
                                   Fellings_m3perha))


# Write out ------------------------------------------------------------------


stats2015_combined %>%
  select(!ForestArea_2015_ha) %>%
  write_csv(file = "/scratch/project_2008416/lpjg_harvest_cleanFolder/data/processed/Harvest_statistics_2015_update2026.csv")
# write_csv(file = "./data/processed/Harvest_statistics/Harvest_statistics_2015_update2026.csv")

# ggplot(stats2015_combined, aes(Fellings_percent_NAI, Country)) +
#   geom_bar(stat = "identity") +
#   geom_vline(xintercept = 1)
# 
# stats2015_combined %>% filter(Fellings_percent_NAI > 1)


# 2020 Statistics ---------------------------------------------------------
# all values for total forest area (not only FAWS)

## forest area
forestArea_2020 <- read.csv(paste0(datadir, "Europe_reported_stats/year2020_soef2025/panEuropean-2025-dataExport-forestArea-2026-09-17.csv"),
                            skip = 1, na.strings = "")
forestArea_2020 <- forestArea_2020[1:45,] # skip last two lines containing metadata details
colnames(forestArea_2020) <- c("Country", "Area")

# Growing stock and total biomass C (for c to m3 expansion factors)
gstock <- read.csv(paste0(datadir, "Europe_reported_stats/year2020_soef2025/panEuropean-2025-dataExport-growingStock-2026-09-25.csv"), 
                   na.strings = "", skip = 1,
                   col.names = c("Country", "GStock_Total"))

biomass <- read.csv(paste0(datadir, "Europe_reported_stats/year2020_soef2025/panEuropean-2025-dataExport-carbonStock-2026-09-25.csv"), 
                    na.strings = "", skip = 1,
                    col.names = c("Country", "Carbon_AGB", "Carbon_BGB"))



# Fellings (FRA) - all forest area
fellings_2020 <- read.csv(paste0(datadir, "Europe_reported_stats/year2020_soef2025/panEuropean-2025-dataExport-incrementAndFellings-2026-09-17.csv"), 
                          na.strings = "", skip = 1,
                          col.names =  c("Country", "Fellings.Total", "Net.annual.increment"))

fellings_2020 <- fellings_2020[1:45,] # skip last two empty lines 

fellings_2020 <- fellings_2020 %>% 
  left_join(forestArea_2020) %>%
  left_join(biomass) %>%
  left_join(gstock)

fellings_2020$Country <- gsub(pattern = " (Desk study)", replacement = "", x = fellings_2020$Country, fixed = TRUE)
fellings_2020$Country <- gsub(pattern = " (Kingdom of the)", replacement = "", x = fellings_2020$Country, fixed = TRUE)
fellings_2020$Country <- gsub(pattern = "Czech Republic", replacement = "Czechia", x = fellings_2020$Country, fixed = TRUE)
fellings_2020$Country <- gsub(pattern = " of Great Britain and Northern Ireland", replacement = "", x = fellings_2020$Country, fixed = TRUE)
fellings_2020$Country <- gsub(pattern = "Republic of ", replacement = "", x = fellings_2020$Country, fixed = TRUE)

# Removals (copied from Soef2025 annex table 21 for year 2020, only the covered countries)
removals_txt <- "Finland	 64887
Sweden	 75236
Norway	 12639
Poland	 43746
Germany	78555
Czechia	 29398
Switzerland	 4733
Netherlands	3033
France	50633
Spain	 17513
Ireland	 3893"

removals2020 <- read.table(text=removals_txt, col.names = c("Country", "Removals"))

fellings_2020 <- fellings_2020 %>%
  left_join(removals2020)

## check values
fellings_2020 %>%
  filter(Country %in% c("Finland", "Sweden", "Norway", "Poland", "Germany", "Czechia", "Switzerland", "Netherlands", "France", "Spain", "Ireland"))

# France: use the Fellings from FAWS value
fellings_2020$Fellings.Total[fellings_2020$Country == "France"] <- 51355.00

# Spain: estimate fellings from removals
fellings_2020$ratio_fellings_removals <- fellings_2020$Fellings.Total/fellings_2020$Removals
ratio_median <- median(fellings_2020$ratio_fellings_removals, na.rm=TRUE)
plot(density(fellings_2020$ratio_fellings_removals, na.rm=TRUE))
abline(v=ratio_median, col = 2)

fellings_2020$Fellings.Total[fellings_2020$Country == "Spain"] <- ratio_median * fellings_2020$Removals[fellings_2020$Country == "Spain"]

## write to file
fellings_2020 %>%
  write_csv(file = "/scratch/project_2008416/lpjg_harvest_cleanFolder/data/processed/Harvest_statistics_2020_soef2025.csv")