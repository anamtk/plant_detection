# Load packages -----------------------------------------------------------

# Load packages, here and tidyverse for coding ease, 
package.list <- c("here", "tidyverse", 'jagsUI',
                  'coda', 'MCMCvis', 'scico', 'patchwork', 'iNEXT',
                  'glmmTMB', 'DHARMa', "emmeans", 'performance', 'boot') 

## Installing them if they aren't already on the computer
new.packages <- package.list[!(package.list %in% installed.packages()[,"Package"])]
if(length(new.packages)) install.packages(new.packages)

## And loading them
for(i in package.list){library(i, character.only = T)}

theme_set(theme_bw())


# Load data ---------------------------------------------------------------

rep_data <- readRDS(here("Cleaned_Data",
                         "all_scpn_repeat_observations.RDS")) %>%
  mutate(Pathway = case_when(str_detect(CurrentSpecies, "Oenothera") ~ "C3",
                             TRUE ~ Pathway))%>%
  mutate(Lifeform = case_when(CurrentSpecies == "Cordylanthus spp." ~ "forb",
                              CurrentSpecies == "Hordeum spp." ~ "graminoid",
                              TRUE ~ Lifeform),
         Duration = case_when(CurrentSpecies == "Cordylanthus spp." ~ "annual",
                              TRUE ~ Duration)) %>%
  filter(Regular == 3 | Repeat== 3) %>%
  filter(Regular <= 3) %>%
  filter(Repeat <= 3)


gc_rep_data <- readRDS(here("Cleaned_Data",
                            "all_gcmrc_repeat_observations_nopathway.RDS")) 


# Find shared genera and which sites --------------------------------------

scpn_genera <- rep_data %>%
  separate(CurrentSpecies,
           into = c("Genus", "species"),
           sep = " ",
           remove = F) %>%
  distinct(Park,EcoSite, Genus)

gc_genera <- gc_rep_data %>%
  distinct(GenusName) %>%
  mutate(cat = "present_gc")

dff <- scpn_genera %>%
  left_join(gc_genera, by = c("Genus" = "GenusName")) %>%
  filter(cat == "present_gc")

#parks with data of shared genera with GC
dff %>%
  distinct(EcoSite)

sharedgenera <- dff %>%
  group_by(EcoSite) %>%
  distinct(Genus) %>%
  tally(name = "sharedgenera")

#which ones have a fair number of quadrats
numquads <- rep_data %>%
  distinct(Park, EcoSite, Plot, Transect, Quadrat) %>%
  group_by(EcoSite) %>%
  tally(name = "nquads")

df <- sharedgenera %>%
  left_join(numquads, by = "EcoSite")

#choice: PEFO_C, BAND_P, CHCU_S, PEFO_S, GLCA_H, GLCA_B
