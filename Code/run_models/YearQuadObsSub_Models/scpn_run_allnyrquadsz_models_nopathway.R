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
                     "all_scpn_repeat_observations_nopathway.RDS")) 

# Prep data for model -----------------------------------------------------

#remove all spp without a pathway currently
dat2 <- data %>%
  #filter(!is.na(Duration)) %>%
  #filter(!is.na(Lifeform)) %>%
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
  ungroup() %>%
  # mutate(Lifeform = factor(Lifeform, levels = c("forb", 
  #                                               "graminoid",
  #                                               "fern",
  #                                               "cactus",
  #                                               "succulent",
  #                                               "shrub"))) %>%
  # group_by(Lifeform) %>%
  # mutate(lifeID = cur_group_id()) %>%
  ungroup()
# mutate(y1 = case_when(Regular > 0 ~ 1,
#                       TRUE ~ 0),
#        y2 = case_when(Repeat > 0 ~ 1,
#                       TRUE ~ 0))

t <- dat2 %>%
  filter((Repeat <= 3 | Regular <= 3)) %>%
  filter(!(Repeat == 0 & Regular >3)) %>%
  filter(!(Regular ==0 & Repeat > 3))


# Double check sampling years ---------------------------------------------

#is every ecosite surveyed every year with repeat surveys?
yrs <- dat2 %>%
  distinct(EcoSite, EventYear) %>%
  group_by(EcoSite) %>%
  tally(name = "n_years")

yrsite <- dat2 %>%
  distinct(EcoSite, EventYear)

#only one surveyed every year is GLCA_H, other two
#GLCA sites surveyed 5 years. Everywhere else 2-3 years
#is this a problem?? might only be if 
#there's something different about this ecosystem or 
#others that makes them more species rich??

spps <- dat2 %>%
  distinct(EcoSite, CurrentSpecies) %>%
  group_by(EcoSite) %>%
  tally(name = "n_species")

yrsp <- yrs %>%
  left_join(spps, by = "EcoSite")

#sort of a relationship?? but yr 3 just has a huge wide
#spread
# ggplot(yrsp, aes(x = n_years, y = n_species )) +
#   geom_point() +
#   labs(x = "Number of years surveyed (per site)",
#        y = "Number of species detected at site \n(repeat observations only)")
# 
# ggsave(here('Pictures',
#             'richness_years.jpg'),
#        height = 3, 
#        width = 4,
#        units = "in",
#        dpi = 600)
# Data prep function ------------------------------------------------------

#need it to:
#subset the number of years I want
#subset quadrat sizes I want

#to filter quadrat sizes
#If the plant was observed in the desired quadrat size or smaller in either observation, it is a 1 for that observation
#if the other observation occurred in a larger quadrat size, set that value = 0

data_list_fun <- function(nyears, quadsz){
  
  full_year_vec <- c(2018, 2019, 2021, 2022, 2023, 2024)
  
  years_vec <- full_year_vec[1:nyears]
  
  df <- dat2 %>%
    #get the number of years selected for the model
    filter(EventYear %in% years_vec) %>%
    #get any observations at or below the desired quadrat size
    filter((Repeat <= quadsz | Regular <= quadsz)) %>%
    #remove all observations where one is 0 and the other is bigger
    #than the desired quadrat size
    filter(!(Repeat == 0 & Regular > quadsz)) %>%
    filter(!(Regular == 0 & Repeat > quadsz)) %>%
    mutate(Repeat2 = case_when(Repeat > quadsz ~ 0,
                               TRUE~ Repeat)) %>%
    mutate(Regular2 = case_when(Regular > quadsz ~ 0,
                                TRUE ~ Regular)) %>%
    mutate(y1 = case_when(Regular2 > 0 ~ 1,
                          TRUE ~ 0),
           y2 = case_when(Repeat2 > 0 ~ 1,
                          TRUE ~ 0)) %>%
    group_by(Genus, Lifeform) %>%
    mutate(genID2 = cur_group_id()) %>%
    ungroup()  %>%
    group_by(Lifeform) %>%
    mutate(lifeID = cur_group_id()) %>%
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
  
  #lifeID[i]
  #lifeID <- df$lifeID
  
  #Ngen
  Ngen <- length(unique(df$genID2))
  
  # gen_df <- df %>%
  #   distinct(Genus, genID2, Lifeform) %>%
  #   arrange(genID2) %>%
  #   group_by(Lifeform) %>%
  #   mutate(lifeID = cur_group_id()) %>%
  #   ungroup( )
  
  #pathID[g]
  # pathID <- gen_df$pathID
  lifeID <- df$lifeID
  
  #lifeID[g]
  #lifeID <- gen_df$lifeID
  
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

combos <- expand.grid(nyears = 1:6, quadsz = 1:5)

saveRDS(combos, here('Cleaned_Data',
                     'Model_Inputs',
                     "YearQuadSub_Models",
                     'scpn_all_nyear_quadsize_modelinput_quadyrnumIDs.RDS'))

list_list <- lapply(1:nrow(combos), function(i){
  nyears <- combos$nyears[i]
  quadsz <- combos$quadsz[i]
  
  data_list_fun(nyears, quadsz)
})

saveRDS(list_list, here("Cleaned_Data",
                        "Model_Inputs",
                        "YearQuadSub_Models",
                        "scpn_all_nyear_quadsize_modelinputlists_list.RDS"))

# Run model ---------------------------------------------------------------

# Parameters to save ------------------------------------------------------

parms <- c('deviance',
           #beta parameters for pr.abs.error
           'a.p',
           'b.p',
           #genus level detection error
           'pr.abs.error',
           #genus x duration x lifeform detection error
           'pr.abs.err',
           #overall baseline detection error probability
           'E.p',
           #functional group level probability for all duration x lifeform
           'E.p.all',
           #correction factor for long-lived
           'delta')

# Run jags model ----------------------------------------------------------

model_file <- here('Models',
                   'Genus_detection_modelv2.R')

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
                          #n.iter = 1,
                          n.iter = 1500,
                          #n.burnin = 5000,
                          #n.thin = 10,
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
testrun <- jags_run_fun(30)
end <- Sys.time()
end-start
element_vect <- 1:30
start <- Sys.time()
#converged elements:  2,3 ,4, 7,10,13,14,16,17, 19, 20, 22, 23,24,25
## 26, 27, 28,38
#non-converged elements: 1,5,6,8,9,11,12,15,18,21,29
mod_list <- lapply(element_vect, jags_run_fun)
end <- Sys.time()
end-start

#not converged
vect_2 <- c(1,5,6,8,9,11,12,15,18,21,29)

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
#converged elements: 1, 5, 8, 15, 18, 21
#not-converged elements: 6, 9, 11,  12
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

#has not converged still
vect3 <- c(6, 9, 11,  12)

start <- Sys.time()
#converged: 9, 11
#not converged: 6, 12
mod_list3 <- lapply(vect3, jags_run_fun3)
end <- Sys.time()
end-start

jags_run_fun4 <- function(list_element){
  
  #get the data list we want
  data_list <- list_list[[list_element]]
  
  #remove the dataframe
  data_list <- data_list[-1]
  
  det_mod <- jagsUI::jags(data = data_list,
                          inits = NULL,
                          parameters.to.save = parms,
                          model.file = model_file,
                          n.chains = 3,
                          n.iter = 400000,
                          n.burnin = 100000,
                          n.thin = 50,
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

vect4 <- c(6, 12)
start <- Sys.time()
#converged: 12
#not converged: 6
mod_list4 <- lapply(vect4, jags_run_fun4)
end <- Sys.time()
end-start

vect5 <- c(6)
start <- Sys.time()
#converged: 
#not converged: 
mod_list5 <- lapply(vect5, jags_run_fun4)
end <- Sys.time()
end-start

# vect6 <- c(8)
# start <- Sys.time()
# #not converged:  
# mod_list6 <- lapply(vect6, jags_run_fun4)
# end <- Sys.time()
# end-start
# Pull all converged models from data lists and combine -------------------

#converged elements: 
#mod_list <- lapply(element_vect, jags_run_fun)
names(mod_list) <- element_vect
keep1 <- c(2,3 ,4, 7,10,13,14,16,17, 19, 20, 22, 23,24,25,
           26, 27, 28,30)
mod_listsub <- mod_list[names(mod_list) %in% keep1]

# vect_2 <- c()
#converged elements: 
#mod_list2 <- lapply(vect_2, jags_update_fun)
names(mod_list2) <- vect_2
keep2 <- c(1, 5, 8, 15, 18, 21, 29)
mod_list2sub <- mod_list2[names(mod_list2) %in% keep2]

# vect3 <- c()
#converged: 
#mod_list3 <- lapply(vect3, jags_run_fun)
names(mod_list3) <- vect3
keep3 <- c(9, 11)
mod_list3sub <- mod_list3[names(mod_list3) %in% keep3]

names(mod_list4) <- vect4
keep4 <- c(12)
mod_list4sub <- mod_list4[names(mod_list4) %in% keep4]

names(mod_list5) <- vect5
keep5 <- c(6)
mod_list5sub <- mod_list5[names(mod_list5) %in% keep5]

# names(mod_list6) <- vect6
# keep6 <- c(8)
# mod_list6sub <- mod_list6[names(mod_list6) %in% keep6]
# 

all_mods <- c(mod_listsub, mod_list2sub, mod_list3sub, mod_list4sub,
              mod_list5sub)

saveRDS(all_mods, here("Model_Outputs",
                       "YearQuadObsSub_Models",
                       "scpn_all_nyear_quadsize_modeloutputs_list.RDS"))



# Try to get 5 to run -----------------------------------------------------

# jags_update_fun <- function(list_element){
#   
#   #get the model we want from the list
#   model1 <- mod_list[[list_element]]
#   
#   det_mod <- update(model1,
#                     inits = NULL,
#                     parameters.to.save = parms,
#                     n.iter = 60000,
#                     n.thin = 10)
#   
#   rhat <- det_mod$Rhat
#   
#   rhat2 <- unlist(rhat)
#   
#   if(all(rhat2 <= 1.1)){
#     print(paste0("Model ", list_element, " converged"))
#   } else {
#     print(paste0("Model ", list_element, " has not converged"))
#   }
#   
#   return(det_mod)
#   
#   
# }

# all_mods <- readRDS(here("Model_Outputs",
#      "YearQuadSub_Models",
#      "all_nyear_quadsize_modeloutputs_list.RDS"))
# vect5 <- c(5)
# start <- Sys.time()
# #converged: 
# #not converged: 
# mod_list5 <- lapply(vect5, jags_run_fun4)
# end <- Sys.time()
# end-start
# 
# names(mod_list5) <- vect5
# 
# all_mods2 <- c(all_mods, mod_list5)
# 
# saveRDS(all_mods2, here("Model_Outputs",
#                        "YearQuadSub_Models",
#                        "all_nyear_quadsize_modeloutputs_list.RDS"))
