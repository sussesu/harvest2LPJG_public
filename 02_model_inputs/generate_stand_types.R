#########################################################'
##
## Generate stand type descriptions for ins file
##
## (original file: https://github.com/sussesu/Model_Tmt_evaluation/blob/main/src/generate_stand_types.R)
##
#########################################################'


# Set things --------------------------------------------------------------

##Outputs
# - stands (df: stand_name, pft_selection, all_sp)
out_stands_table <- "./R/output/stands_table.csv"

# - stand type desctiptions (txt) for ins file
out_stand_types <- "./R/output/stand_types.txt"


# Read data ---------------------------------------------------------------

sp_combinations <- read.csv("./R/output/species_combinations_final.csv",
                            row.names=1)

sp_table <- read.csv("./data/species/lpjguess_species_table.csv")


# Format ------------------------------------------------------------------

sp_classes <- sp_table %>%
  group_by(shade_class, type) %>%
  summarise(sp_class = paste(shade_class, type, sep="_"),
            pft = paste(pft, collapse = " ")) %>%
  ungroup() %>%
  select(sp_class, pft) %>%
  distinct() %>%
  rbind(sp_table %>% 
          rename(sp_class = Species_or_PFT) %>% 
          select(sp_class, pft))  %>%
  filter(!is.na(pft) & !grepl(pattern="NA", pft)) %>%
  mutate(sp_class = gsub(pattern = " ", replacement = "_", x = sp_class))
  

sp_combinations$pft <- gsub(pattern = ",", replacement = "", sp_combinations$all_sp)
for(i in 1:nrow(sp_classes)) {
  sp_combinations$pft <- gsub(pattern = sp_classes$sp_class[i], replacement = sp_classes$pft[i], x = sp_combinations$pft)
}

sp_combinations$stand_name <- sapply(1:nrow(sp_combinations), function(x) 
                                     paste0("ForestST", sprintf("%02d", x)))

sp_combinations <- sp_combinations %>%
  select(stand_name, all_sp, pft, n)


# Write files -------------------------------------------------------------

write.csv(sp_combinations, file = out_stands_table, row.names=FALSE)
stands_conifer <- read.csv("./R/output/stands_table_conifer.csv") # conifer status added manually in excel

mt_man <- ifelse(stands_conifer$conifer == 1, "mt_man_needleleaf", "mt_man_broadleaf")

for(i in 1:nrow(stands_conifer)) {
  print(i)
  write(paste0("! ", sp_combinations$all_sp[i]), file=out_stand_types, append = TRUE)
  write(paste0('st "', sp_combinations$stand_name[i], '" ('), file=out_stand_types, append = TRUE)
  write("\tstinclude 1", file=out_stand_types, append = TRUE)
  write("\tst_man", file=out_stand_types, append = TRUE)
  write(paste0("\t", mt_man[i]), file=out_stand_types, append = TRUE)
  write('\tplanting_system "SELECTION"', file=out_stand_types, append = TRUE)
  write(paste0('\tselection "', sp_combinations$pft[i], '"'), file=out_stand_types, append = TRUE)
  write(")\n", file=out_stand_types, append = TRUE)
}
