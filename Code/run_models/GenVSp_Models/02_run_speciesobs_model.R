# Load packages -----------------------------------------------------------

# Load packages, here and tidyverse for coding ease, 
package.list <- c("here", "tidyverse", 'jagsUI',
                  'coda', 'MCMCvis') 

## Installing them if they aren't already on the computer
new.packages <- package.list[!(package.list %in% installed.packages()[,"Package"])]
if(length(new.packages)) install.packages(new.packages)

## And loading them
for(i in package.list){library(i, character.only = T)}

theme_set(theme_bw())

# Load data ---------------------------------------------------------------

scpn_dat <- readRDS(here("Cleaned_Data",
                         "all_scpn_repeat_observations_nopathway.RDS")) 

gcmrc_dat <- readRDS(here("Cleaned_Data",
                          "all_gcmrc_repeat_observations_nopathway.RDS"))


# Create columns for model ------------------------------------------------

scpn2 <- scpn_dat %>%
  separate(CurrentSpecies,
           into = c("Genus", "spp"),
           sep = " ",
           remove = F) %>%
  dplyr::select(-spp) %>%
  group_by(Genus) %>%
  mutate(genID = cur_group_id()) %>%
  ungroup() %>%
  #for now just set all biennial to "short-lived"
  mutate(Duration2 = case_when(Duration == "biennial" ~ "annual",
                               TRUE ~ Duration)) %>%
  group_by(Duration2) %>%
  mutate(durID = cur_group_id()) %>%
  ungroup()%>%
  mutate(y1 = case_when(Regular > 0 ~ 1,
                        TRUE ~ 0),
         y2 = case_when(Repeat > 0 ~ 1,
                        TRUE ~ 0)) %>%
  group_by(Lifeform) %>%
  mutate(LifeID = cur_group_id()) %>%
  group_by(CurrentSpecies) %>%
  mutate(taxaID = cur_group_id()) %>%
  ungroup()

gcmrc2 <- gcmrc_dat %>%
  mutate(GrowthFormFk = case_when(GrowthFormFk == "Not Applicable" ~ "Forb",
                                  TRUE ~ GrowthFormFk)) %>%
  group_by(GenusName) %>%
  mutate(genID = cur_group_id()) %>%
  ungroup() %>%
  #for now just set all biennial to "short-lived"
  mutate(Duration2 = case_when(Duration == "biennial" ~ "annual",
                               TRUE ~ Duration)) %>%
  group_by(Duration2) %>%
  mutate(durID = cur_group_id()) %>%
  ungroup()%>%
  mutate(y1 = case_when(og > 0 ~ 1,
                        TRUE ~ 0),
         y2 = case_when(rep > 0 ~ 1,
                        TRUE ~ 0)) %>%
  group_by(GrowthFormFk) %>%
  mutate(LifeID = cur_group_id()) %>%
  group_by(ScientificName) %>%
  mutate(taxaID = cur_group_id()) %>%
  ungroup()
  
# -------------------------------------------------------------------------

# Data prep function ------------------------------------------------------

data_list_fun <- function(df){
  
  Nerror <- nrow(df)
  
  Nrep <- 2
  
  Ntaxa <- length(unique(df$taxaID))
  
  Ngen <- length(unique(df$genID))
  
  Nlife <- length(unique(df$LifeID))
  
  y.repeat <- df %>%
    dplyr::select(y1, y2) %>%
    as.matrix()
  
  taxaID <- df$taxaID
  
  durID <- df$durID
  
  #this is length of Ntaxa:
  genID <- df %>%
    distinct(taxaID, genID) %>%
    arrange(taxaID) %>%
    dplyr::select(genID) %>%
    as_vector()
  
  #this is length of Ngen
  lifeID <- df %>%
    distinct(genID, LifeID) %>%
    arrange(genID) %>%
    dplyr::select(LifeID) %>%
    as_vector()
  
  data_list <- list(Nerror = Nerror,
                    Nrep = Nrep,
                    Ntaxa = Ntaxa,
                    Ngen = Ngen,
                    Nlife = Nlife,
                    y.repeat = y.repeat,
                    taxaID = taxaID,
                    genID = genID,
                    durID = durID,
                    to_species = df$to_species,
                    lifeID = lifeID)
  
  return(data_list)
}

scpn_data_list <- data_list_fun(scpn2)
gcmrc_data_list <- data_list_fun(gcmrc2)
