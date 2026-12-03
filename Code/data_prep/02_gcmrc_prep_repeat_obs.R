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

gc_obs <- read_csv(here("Raw_Data", "GCMRC_Data",
                        "gcmrc_repeat_obs.csv")) %>%
  filter(!str_detect(ScientificName, "Unknown|unknown"))

#473 species and spp
gc_species <- read_csv(here("Raw_Data", "GCMRC_Data",
                            'gcmrc_speciesList.csv')) %>%
  filter(!is.na(ScientificName)) %>%
  filter(!str_detect(ScientificName, "Unknown|Aquatic|unknown"))

#416 species - (actually 415 species)
gc_species %>%
  filter(!str_detect(ScientificName, "spp")) %>%
  tally()

scpn_species <- read_csv(here("Raw_Data", 'SCPN_Data',
                                   'all_species',
                                   'NPS_07162025_all.csv')) 
scpn_sp2 <- scpn_species %>%
  distinct(CurrentSpecies, Duration) %>%
  filter(!is.na(Duration))

scpn_rep <- readRDS(here("Cleaned_Data",
                         "all_scpn_repeat_observations_nopathway.RDS")) %>%
  distinct(CurrentSpecies)

# Get species with rep observations ---------------------------------------

#136 species in the "rep" dataset
gc_rep_sp <- gc_obs %>%
  distinct(ScientificName, GenusName, GrowthFormFk, NativeStatusFk)

# Link SCPN with gc -------------------------------------------------------

gc_rep2 <- gc_rep_sp %>%
  left_join(scpn_sp2, by = c("ScientificName" = "CurrentSpecies")) 

gc_rep2 <- gc_rep2 %>%
  mutate(Duration = case_when(GrowthFormFk %in% c("Tree", "Shrub") ~ "perennial",
                              TRUE ~ Duration))
gc_rep2 %>%
  filter(is.na(Duration)) %>%
  tally()

dur_missing <- gc_rep2 %>%
  filter(is.na(Duration)) 

gc_rep3 <- gc_rep2 %>%
  mutate(Duration = case_when(
                              ScientificName == "Achnatherum speciosum" ~ "perennial",
                              ScientificName == "Equisetum arvense" ~ "perennial",
                              ScientificName == "Achnatherum speciosum" ~ "perennial",
                              ScientificName == "Agrostis gigantea" ~ "perennial",
                              ScientificName == "Agrostis stolonifera" ~ "perennial",
                              ScientificName == "Allionia incarnata" ~ "perennial",
                              ScientificName == "Andropogon glomeratus" ~ "perennial",
                              ScientificName == "Apocynum cannabinum" ~ "perennial",
                              ScientificName == "Argythamnia neomexicana" ~ "perennial",
                              ScientificName == "Aristida ternipes" ~ "perennial",
                              ScientificName == "Bothriochloa barbinodis" ~ "perennial",
                              ScientificName == "Bothriochloa laguroides" ~ "perennial",
                              ScientificName == "Bothriochloa spp." ~ "perennial",
                              ScientificName == "Bromus diandrus" ~ "annual",
                              ScientificName == "Carex emoryi" ~ "perennial",
                              ScientificName == "Chamaesyce micromera" ~ "annual",
                              ScientificName == "Chamaesyce serpillifolia" ~ "annual",
                              ScientificName == "Chamaesyce spp." ~ "annual",
                              ScientificName == "Cheilanthes parryi" ~ "perennial",
                              ScientificName == "Cryptantha racemosa" ~ "perennial",
                              ScientificName == "Cynodon dactylon" ~ "perennial",
                              ScientificName == "Datura wrightii" ~ "perennial",
                              ScientificName == "Eleocharis palustris" ~ "perennial",
                              ScientificName == "Epipactis gigantea" ~ "perennial",
                              ScientificName == "Equisetum ferrissii" ~ "perennial",
                              ScientificName == "Eragrostis cilianensis" ~ "annual",
                              ScientificName == "Euthamia occidentalis" ~ "perennial",
                              ScientificName == "Funastrum cynanchoides" ~ "perennial",
                              ScientificName == "Hilaria rigida" ~ "perennial",
                              ScientificName == "Imperata brevifolia" ~ "perennial",
                              ScientificName == "Juncus arcticus" ~ "perennial",
                              ScientificName == "Juncus articulatus" ~ "perennial",
                              ScientificName == "Muhlenbergia asperifolia" ~ "perennial",
                              ScientificName == "Oenothera curtiflora" ~ "annual",
                              ScientificName == "Panicum capillare" ~ "annual",
                              ScientificName == "Phragmites australis" ~ "perennial",
                              ScientificName == "Piptatherum milliceum" ~ "perennial",
                              ScientificName == "Plantago lanceolata" ~ "perennial",
                              ScientificName == "Plantago major" ~ "perennial",
                              ScientificName == "Polypogon monspeliensis" ~ "annual",
                              ScientificName == "Polypogon viridis" ~ "perennial",
                              ScientificName == "Pseudognaphalium luteoalbum" ~ "annual",
                              ScientificName == "Pseudognaphalium sp." ~ "annual",
                              ScientificName == "Schoenoplectus americanus/pungens" ~ "perennial",
                              ScientificName == "Schismus arabicus" ~ "annual",
                              ScientificName == "Schedonorus arundinaceus" ~ "perennial",
                              ScientificName == "Sisyrinchium demissum" ~ "perennial",
                              ScientificName == "Sonchus spp." ~ "annual",
                              ScientificName == "Sphaeralcea ambigua" ~ "perennial",
                              ScientificName == "Sporobolus contractus" ~ "perennial",
                              ScientificName == "Sporobolus cryptandrus" ~ "perennial",
                              ScientificName == "Sporobolus cryptandrus Sporobolus flexuosus" ~ "perennial",
                              ScientificName == "Sprorobolus spp." ~ "perennial",
                              ScientificName == "Symphyotrichum subulatum" ~ "biennial",
                              ScientificName == "Tridens muticus" ~ "perennial",
                              ScientificName == "Zeltnera exaltata" ~ "annual",
                              ScientificName == "Boerhavia spp." ~ "annual",
                              ScientificName == "Bromus spp" ~ "annual",
                              TRUE ~ Duration)) %>%
  mutate(ScientificName = case_when(ScientificName == "Pseudognaphalium sp." ~ "Pseudognaphalium spp.",
                                     ScientificName == "Sprorobolus spp." ~ "Sporobolus spp.",
                                     ScientificName == "Sporobolus cryptandrus Sporobolus flexuosus" ~ "Sporobolus flexuosus",
                                     TRUE ~ ScientificName)) %>%
  mutate(GenusName = case_when(GenusName == "Sprorobolus" ~ "Sporobolus",
                               GenusName == "Sporobolus cryptandrus" ~ "Sporobolus",
                               TRUE ~ GenusName)) 

gc_rep3 %>%
  filter(is.na(Duration)) 

gc_rep3 <- gc_rep3 %>%
  mutate(Duration = case_when(ScientificName == "Galium stellatum" ~ "perennial",
                              ScientificName == "Glycyrrhiza lepidota" ~ "perennial",
                              ScientificName == "Hordeum jubatum" ~ "perennial",
                              ScientificName == "Juncus interior" ~ "perennial",
                              ScientificName == "Juncus torreyi" ~ "perennial",
                              ScientificName == "Juncus spp." ~ "perennial",
                              ScientificName == "Lepidium lasiocarpum" ~ "annual",
                              ScientificName == "Lepidium montanum" ~ "perennial",
                              ScientificName == "Mentha arvensis" ~ "perennial",
                              ScientificName == "Phragmites australis ssp. Americanus" ~ "perennial",
                              ScientificName == "Sphaeralcea grossulariifolia" ~ "perennial",
                              ScientificName == "Typha spp" ~ "perennial",
                              ScientificName == "Veronica anagallis-aquatica" ~ "perennial",
                              #not sure on these ones, but will put them this way and update
                              ScientificName == "Boerhavia coulteri" ~ "annual",
                              ScientificName == "Stephanomeria sp." ~ "perennial",
                              TRUE ~ Duration))
#ones i'm not sure on
#Boerhavia coulteri - annual??
#Stephanomeria spp. - perennial??
#Aster spp?

gc_rep3 %>%
  filter(is.na(Duration)) 
    
gc_rep4 <- gc_rep3 %>%
  #get rid of the aster that i don't know what it's duration is
  filter(!is.na(Duration)) %>%
  distinct(ScientificName, Duration)


# Prep observation data for model -----------------------------------------

gc_obs2 <- gc_obs %>%
  mutate(ScientificName = case_when(ScientificName == "Pseudognaphalium sp." ~ "Pseudognaphalium spp.",
                                    ScientificName == "Stephanomeria sp." ~ "Stephanomeria spp.",
                                    ScientificName == "Tamarix sp." ~ "Tamarix spp.",
                                    ScientificName == "Sprorobolus spp." ~ "Sporobolus spp.",
                                    ScientificName == "Sporobolus cryptandrus Sporobolus flexuosus" ~ "Sporobolus flexuosus",
                                    TRUE ~ ScientificName)) %>%
  filter(rep > 0 | og > 0) %>%
  #filter(rep > 0 | rep2 > 0) %>%
  mutate(GenusName = case_when(GenusName == "Sprorobolus" ~ "Sporobolus",
                               GenusName == "Sporobolus cryptandrus" ~ "Sporobolus",
                                TRUE ~ GenusName)) %>%
  left_join(gc_rep4, by = c("ScientificName")) %>%
  filter(!is.na(Duration)) %>%
  mutate(to_species = case_when(str_detect(ScientificName, "spp") ~ 0,
                                TRUE ~ 1))

#134 species with replicated data in the model
gc_obs2 %>%
  distinct(ScientificName) %>%
  tally()

#93 genera
gc_obs2 %>%
  distinct(GenusName) %>%
  tally()

#38 shared species with SCPN
gc_obs2 %>%
  distinct(ScientificName) %>%
  filter(ScientificName %in% scpn_sp2$CurrentSpecies) %>%
  tally()

#32 genera
gc_obs2 %>%
  filter(ScientificName %in% scpn_sp2$CurrentSpecies) %>%
  distinct(GenusName) %>%
  tally()

#29 shared across the "rep" datasets - so
#29 species for which we can compare detection error across studies
gc_obs2 %>%
  distinct(ScientificName) %>%
  filter(ScientificName %in% scpn_rep$CurrentSpecies) %>%
  tally()

#25 genera shared
gc_obs2 %>%
  filter(ScientificName %in% scpn_rep$CurrentSpecies) %>%
  distinct(GenusName) %>%
  tally()


# Export ------------------------------------------------------------------

saveRDS(gc_obs2, here("Cleaned_Data",
                      "all_gcmrc_repeat_observations_nopathway.RDS"))


