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

data <- readRDS(here("Cleaned_Data",
                     "all_gcmrc_repeat_observations_nopathway.RDS"))


# Prep data for model -----------------------------------------------------

dat2 <- data %>%
  group_by(GenusName) %>%
  mutate(genID = cur_group_id()) %>%
  ungroup() %>%
  #for now just set all biennial to "short-lived"
  mutate(Duration2 = case_when(Duration == "biennial" ~ "annual",
                               TRUE ~ Duration)) %>%
  group_by(Duration2) %>%
  mutate(durID = cur_group_id()) %>%
  ungroup() %>%
  mutate(y1 = case_when(og > 0 ~ 1,
                        TRUE ~ 0),
         y2 = case_when(rep > 0 ~ 1,
                        TRUE ~ 0)) %>%
  group_by(Site, Transect, Zone, PlotLocationId) %>%
  mutate(quadID = cur_group_id()) %>%
  ungroup()

# Data prep function ------------------------------------------------------

#need it to:
#subset the number of years I want

data_list_fun <- function(nyears){
  
  full_year_vec <- c(2024, 2025, 2026)
  
  years_vec <- full_year_vec[1:nyears]
  
  df <- dat2 %>%
    #get the number of years selected for the model
    filter(year %in% years_vec) %>%
    group_by(GenusName) %>%
    mutate(genID2 = cur_group_id()) %>%
    ungroup()
  
  #Nerror
  Nerror <- nrow(df)
  
  #Nrep
  Nrep <- 2
  
  #y.repeat[i ,r]
  y.repeat <- df %>%
    dplyr::select(y1, y2) %>%
    as.matrix()
  
  #genID[i]
  genID <- df$genID2
  #durID[i]
  durID <- df$durID
  
  #Ngen
  Ngen <- length(unique(df$genID))
  
  gen_df <- df %>%
    distinct(GenusName, genID2, GrowthFormFk) %>%
    arrange(genID2) %>%
    group_by(GrowthFormFk) %>%
    mutate(lifeID = cur_group_id()) %>%
    ungroup( )
  
  #pathID[g]
 # pathID <- gen_df$pathID
  
  #lifeID[g]
  lifeID <- gen_df$lifeID
  
  Nlife <- length(unique(lifeID))
  
  # Compile datalist --------------------------------------------------------
  
  data_list <- list(df = df,
                    Nerror = Nerror,
                    Nrep = Nrep,
                    y.repeat = y.repeat,
                    genID = genID,
                    durID = durID,
                    Ngen = Ngen,
                    #pathID = pathID,
                    lifeID = lifeID,
                    Nlife = Nlife)
  
  return(data_list)
  
}


list_list <- lapply(1:3, data_list_fun)

saveRDS(list_list, here("Cleaned_Data",
                        "Model_Inputs",
                        "YearQuadSub_Models",
                        "gcmrc_all_nyear_modelinputlists_list.RDS"))

# Run model ---------------------------------------------------------------

# Parameters to save ------------------------------------------------------

parms <- c('deviance',
           #beta parameters for pr.abs.error
           'a.p',
           'b.p',
           #genus level detection error
           'pr.abs.error',
           #genus by duration detection error
           'pr.abs.err',
           #functional group level probability for short lived
           'E.p',
           #beta distribution phi parameter
           'phi',
           #functional group level probability for long lived
           'E.p.all',
           #correction factor for long-lived
           'delta')

# Run jags model ----------------------------------------------------------

model_file <- here('Models',
                   'Model_repeated_obs_v1nopath.R')

jags_run_fun <- function(list_element){
  
  #get the data list we want
  data_list <- list_list[[list_element]]
  
  #remove the dataframe
  data_list <- data_list[-1]
  
det_mod <- jagsUI::jags(data = data_list,
                        inits = NULL,
                        parameters.to.save = parms,
                        model.file = model_file,
                        n.chains = 3,
                        n.iter = 60000,
                        n.burnin = 5000,
                        n.thin = 10,
                        parallel = T)

rhat <- det_mod$Rhat

rhat2 <- unlist(rhat)

if(all(rhat2 <= 1.1)){
  print(paste0("Model ", list_element, " converged"))
} else {
  print(paste0("Model ", list_element, " has not converged"))
}

return(det_mod)


}

element_vect <- 1:3
start <- Sys.time()
mod_list <- lapply(element_vect, jags_run_fun)
end <- Sys.time()
end-start

#not converged
vect_2 <- c(1,2)

jags_run_fun2 <- function(list_element){
  
  #get the data list we want
  data_list <- list_list[[list_element]]
  
  #remove the dataframe
  data_list <- data_list[-1]
  
  det_mod <- jagsUI::jags(data = data_list,
                          inits = NULL,
                          parameters.to.save = parms,
                          model.file = model_file,
                          n.chains = 3,
                          n.iter = 100000,
                          n.burnin = 10000,
                          n.thin = 20,
                          parallel = T)
  
  rhat <- det_mod$Rhat
  
  rhat2 <- unlist(rhat)
  
  if(all(rhat2 <= 1.1)){
    print(paste0("Model ", list_element, " converged"))
  } else {
    print(paste0("Model ", list_element, " has not converged"))
  }
  
  return(det_mod)
  
  
}


start <- Sys.time()
mod_list2 <- lapply(vect_2, jags_run_fun2)
end <- Sys.time()
end-start

jags_run_fun3 <- function(list_element){
  
  #get the data list we want
  data_list <- list_list[[list_element]]
  
  #remove the dataframe
  data_list <- data_list[-1]
  
  det_mod <- jagsUI::jags(data = data_list,
                          inits = NULL,
                          parameters.to.save = parms,
                          model.file = model_file,
                          n.chains = 3,
                          n.iter = 150000,
                          n.burnin = 50000,
                          n.thin = 20,
                          parallel = T)
  
  rhat <- det_mod$Rhat
  
  rhat2 <- unlist(rhat)
  
  if(all(rhat2 <= 1.1)){
    print(paste0("Model ", list_element, " converged"))
  } else {
    print(paste0("Model ", list_element, " has not converged"))
  }
  
  return(det_mod)
  
  
}

start <- Sys.time()
mod_list3 <- lapply(1, jags_run_fun3)
end <- Sys.time()
end-start

# Pull all converged models from data lists and combine -------------------

#converged elements: 
#mod_list <- lapply(element_vect, jags_run_fun)
names(mod_list) <- element_vect
keep1 <- c(3)
mod_listsub <- mod_list[names(mod_list) %in% keep1]

# vect_2 <- c()
#converged elements: 
#mod_list2 <- lapply(vect_2, jags_update_fun)
names(mod_list2) <- vect_2
keep2 <- c(2)
mod_list2sub <- mod_list2[names(mod_list2) %in% keep2]

names(mod_list3) <- 1
keep3 <- c(1)
mod_list3sub <- mod_list3[names(mod_list2) %in% keep3]


all_mods <- c(mod_listsub, mod_list2sub, mod_list3sub)

saveRDS(all_mods, here("Model_Outputs",
                       "YearQuadSub_Models",
                       "gcmrc_all_nyear_modeloutputs_list.RDS"))

