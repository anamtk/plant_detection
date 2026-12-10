# Load packages -----------------------------------------------------------

# Load packages, here and tidyverse for coding ease, 
package.list <- c("tidyverse", 'jagsUI') 

## Installing them if they aren't already on the computer
new.packages <- package.list[!(package.list %in% installed.packages()[,"Package"])]
if(length(new.packages)) install.packages(new.packages)

## And loading them
for(i in package.list){library(i, character.only = T)}


# Load data ---------------------------------------------------------------

list_list <- readRDS('/scratch/atm234/plant_detection/inputs/scpn_all_nyear_quadsize_modelinputlists_list.RDS')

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

model_file <- '/scratch/atm234/plant_detection/inputs/Genus_detection_modelv2.R'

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
                          n.iter = 100000,
                          n.burnin = 10000,
                          n.thin = 20,
                          parallel = T)
  
  rhat <- det_mod$Rhat
  
  rhat2 <- unlist(rhat)
  
  if(all(rhat2 <= 1.1, na.rm = T)){
    print(paste0("Model ", list_element, " converged"))
  } else {
    print(paste0("Model ", list_element, " has not converged"))
  }
  
  return(det_mod)
  
  
}

element_vect <- c(7, 15, 16, 20,
                  21, 22, 24, 25,
                  26,28,29,30)
start <- Sys.time()
mod_list <- lapply(element_vect, jags_run_fun)
end <- Sys.time()
end-start

# Save output list --------------------------------------------------------

saveRDS(mod_list, '/scratch/atm234/plant_detection/outputs/scpn_all_nyear_quadsize_model2outputs_list.RDS')


