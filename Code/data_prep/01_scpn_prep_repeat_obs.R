# Load packages -----------------------------------------------------------

# Load packages, here and tidyverse for coding ease, 
package.list <- c("here", "tidyverse") 

## Installing them if they aren't already on the computer
new.packages <- package.list[!(package.list %in% installed.packages()[,"Package"])]
if(length(new.packages)) install.packages(new.packages)

## And loading them
for(i in package.list){library(i, character.only = T)}

theme_set(theme_bw())

# Load data ---------------------------------------------------------------

data <- read_csv(here('Raw_Data',
                      'SCPN_Data',
                      'all_species',
                      'NPS_07162025_all.csv'))

# path <- read_csv(here('SCPN_Data',
#                       'all_species',
#                       'FULLscpn_unique_sp.csv')) %>%
#   dplyr::select(CurrentSpecies, Pathway)
# 
# path2 <- read_csv(here("SCPN_Data",
#                        "grasses_forbs",
#                        "allscpnrepspecies_unique.csv")) %>%
#   dplyr::select(CurrentSpecies,Pathway)
# 
# path3 <- read_delim(here('TRY_Data',
#                          '52953.txt')) 
# 
# path3 <- read.delim(here('TRY_Data',
#                          '52953.txt'))
# 
# path3 <- path3 %>%
#   filter(str_detect(OriglName, "C3|C4|CAM|Photo"))
# 
# path4 <- path3 %>%
#   dplyr::select(AccSpeciesName,
#                 OrigValueStr) %>%
#   filter(str_detect(OrigValueStr, "C3|C4|CAM"))


# Clean up photosynthesis data from TRY -----------------------------------

# path5 <- path4 %>%
#   filter(OrigValueStr %in% c("C3", "C4", "CAM", "C3.")) %>%
#   mutate(OrigValueStr = case_when(OrigValueStr == "C3." ~ "C3",
#                                   TRUE ~ OrigValueStr))
# 
# #these are the species from TRY with a definite photosynthetic
# #pathway assigned - all others are a freaking mystery!
# path6 <- path5 %>%
#   distinct(AccSpeciesName, OrigValueStr) %>%
#   group_by(AccSpeciesName) %>%
#   mutate(total = n()) %>%
#   filter(total == 1) %>%
#   ungroup() %>%
#   dplyr::select(-total)

# Datasets needed: --------------------------------------------------------

#All unique species in the dataset - maybe with indication of which sites they've
##been observed at

#688 species and to genera
all_msp <- data  %>%
  distinct(CurrentSpecies) %>%
  filter(!str_detect(CurrentSpecies, "UNK1|unk1|UNK2|unk2|WUPA|WACA|PETR|PEFO|10052|MEVE|_|GLCA|UNK|GRCA|0712|Unk05|CHCU|_ANN|unk|Unk|BAND|-")) 

saveRDS(all_msp, here("Cleaned_Data",
                      "full_SCPN_genusspecies_list.RDS"))

#589 total species 
all_sp <- all_msp %>%
  filter(!str_detect(CurrentSpecies, "spp.")) 

#334 total genera with 1-19 species each
all_gen <- all_msp %>%
  separate(CurrentSpecies,
           into = c("Genus", "species"),
           sep = " ",
           remove = F) %>%
  group_by(Genus) %>%
  tally()

# Plot-year combos with repeat measurements -------------------------------

#All repeat observations linked to each other - and zero filled any species that 
## were observed in one observation and not another

rep_plots <- data %>%
  filter(Repeated == 1) %>%
  distinct(TransectQuadratID, Park, EcoSite, Plot, 
           Transect, Quadrat, EventYear, Obs_type) %>%
  unite("Transect_Year",
        c("TransectQuadratID", "EventYear"),
        sep = "_",
        remove = F) 

#764 repeated qaud-years
rep_plots %>%
  distinct(Transect_Year) %>%
  tally()

rep_plots %>%
  distinct(EcoSite)

# Filter dataset to repeat plot observations ------------------------------

dat2 <- data  %>%
  unite("Transect_Year",
        c("TransectQuadratID", "EventYear"),
        sep = "_",
        remove = F) %>%
  filter(Transect_Year %in% rep_plots$Transect_Year)

dat3 <- dat2 %>%
  dplyr::select(-Repeated) %>%
  pivot_wider(names_from = Obs_type,
              values_from = NestedQuadratSizeClass) %>%
  replace_na(list(Repeat = 0, Regular = 0)) %>%
  filter(!(Regular == 0 & Repeat == 0)) %>%
  filter(!str_detect(CurrentSpecies, "UNK1|unk1|UNK2|unk2|WUPA|WACA|PETR|PEFO|10052|MEVE|_|GLCA|UNK|GRCA|0712|Unk05|CHCU|_ANN|unk|Unk|BAND|-"))

#436 species and genera spp with a repeat observation (of 688)
rep_msp <- dat3 %>%
  distinct(CurrentSpecies)

dat4 <- dat3 %>%
  #filter(!str_detect(CurrentSpecies, "spp.")) %>%
  group_by(CurrentSpecies) %>%
  fill(Lifeform, .direction = "updown") %>%
  fill(Duration, .direction = "updown") %>%
  ungroup() %>%
  mutate(Lifeform = case_when(CurrentSpecies == "Allionia incarnata" ~ "forb",
                              CurrentSpecies == "Cordylanthus spp." ~ 'forb',
                              CurrentSpecies == "Hordeum spp." ~ 'graminoid',
                              TRUE ~ Lifeform),
         Duration = case_when(CurrentSpecies == "Allionia incarnata" ~ "perennial",
                              CurrentSpecies == "Cordylanthus spp." ~ 'annual',
                              CurrentSpecies == "Hordeum spp." ~ 'annual',
                              CurrentSpecies == "Heliotropium convolvulaceum" ~ "annual",
                              TRUE ~ Duration)) %>%
  mutate(to_species = case_when(str_detect(CurrentSpecies, "spp") ~ 0,
                                TRUE ~ 1))

#436 of 589 species with a repeat observation
rep_sp <- dat4 %>%
  distinct(CurrentSpecies) 

#239 genera represnted with 1-15 species per genera
rep_gen <- rep_msp%>%
  separate(CurrentSpecies,
           into = c("Genus", "species"),
           sep = " ",
           remove = F) %>%
  group_by(Genus) %>%
  tally()

# Summaries of number of species in dataset -------------------------------

dat4 %>%
  distinct(CurrentSpecies, Lifeform) %>%
  group_by(Lifeform) %>%
  tally()

# Lifeform      n
# <chr>     <int>
# cactus        8
# fern          1
# forb        312
# graminoid    60
# shrub        53
# succulent     2

dat4 %>%
  distinct(CurrentSpecies, Duration) %>%
  group_by(Duration) %>%
  tally()

# Duration      n
# <chr>     <int>
# annual      131
# biennial     18
# perennial   287

# No repeat species -------------------------------------------------------

#A list of species that are at the site but never in repeat observation plots - 
## how many are we missing??
#which genera are we missing??
#95 genera observed that are missing
miss_gen <- all_gen %>%
  anti_join(rep_gen, by = "Genus")

#210 species that were observed that are missing
miss_sp <- all_sp %>%
  anti_join(rep_sp, by = "CurrentSpecies")


# Export dataset ----------------------------------------------------------

saveRDS(dat4, here("Cleaned_Data",
                   "all_scpn_repeat_observations_nopathway.RDS"))






