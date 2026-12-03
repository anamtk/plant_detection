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

# Prep data for model -----------------------------------------------------

#full model - all sites and quadrats and years
#summarised at the genus-level
#both SCPN and GCMRC
#need to summarise data by genus at the plot/year level

scpn2 <- scpn_dat %>%
  filter(!is.na(Duration)) %>%
  filter(!is.na(Lifeform)) %>%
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
                        TRUE ~ 0)) 

scpn2 %>%
  group_by(Transect_Year, TransectQuadratID, Park, EcoSite, Plot, Transect, 
           Quadrat, EventYear, Genus) %>%
  mutate(num_in_genus = n()) %>%
  ungroup() %>%
  distinct(Transect_Year, TransectQuadratID, Park, EcoSite, Plot, Transect, 
           Quadrat, EventYear, Genus, num_in_genus) %>%
  ggplot() +
  geom_histogram(aes(x = num_in_genus))

scpn3 <- scpn2 %>%
  group_by(Transect_Year, TransectQuadratID, 
           Park, EcoSite, Plot, Transect, Quadrat,
           EventYear, Genus, Lifeform,
           genID, Duration2, durID) %>%
  reframe(sum1 = sum(y1),
          sum2 = sum(y2)) %>%
  ungroup() %>%
  mutate(y1 = case_when(sum1 > 0 ~ 1,
                        TRUE ~ 0),
         y2 = case_when(sum2 > 0 ~ 1, 
                        TRUE ~ 0)) %>%
  group_by(Lifeform) %>%
  mutate(LifeID = cur_group_id()) %>%
  ungroup()


gcmrc2 <- gcmrc_dat %>%
  group_by(GenusName) %>%
  mutate(genID = cur_group_id()) %>%
  ungroup() %>%
  #for now just set all biennial to "short-lived"
  mutate(Duration2 = case_when(Duration == "biennial" ~ "annual",
                               TRUE ~ Duration)) %>%
  group_by(Duration2) %>%
  mutate(durID = cur_group_id()) %>%
  ungroup() %>%
  mutate(y1 = case_when(og> 0 ~ 1,
                        TRUE ~ 0),
         y2 = case_when(rep > 0 ~ 1,
                        TRUE ~ 0)) %>%
  group_by(Site, Transect, Zone, PlotLocationId) %>%
  mutate(quadID = cur_group_id()) %>%
  ungroup()

gcmrc3 <- gcmrc2 %>%
  group_by(Site, year, Transect, Zone, PlotLocationId,
           GenusName, genID, Duration, Duration2, GrowthFormFk,
           durID) %>%
  reframe(sum1 = sum(y1),
          sum2 = sum(y2)) %>%
  ungroup() %>%
  mutate(y1 = case_when(sum1 > 0 ~ 1,
                        TRUE ~ 0),
         y2 = case_when(sum2 > 0 ~ 1, 
                        TRUE ~ 0))%>%
  group_by(GrowthFormFk) %>%
  mutate(LifeID = cur_group_id()) %>%
  ungroup()


# Data prep function ------------------------------------------------------

data_list_fun <- function(df){
  
  Nerror <- nrow(df)
  
  Nrep <- 2
  
  Ngen <- length(unique(df$genID))
  
  Nlife <- length(unique(df$LifeID))
  
  y.repeat <- df %>%
    dplyr::select(y1, y2) %>%
    as.matrix()
  
  genID <- df$genID
  
  durID <- df$durID
  
  lifeID <- df %>%
    distinct(genID, LifeID) %>%
    arrange(genID) %>%
    dplyr::select(LifeID) %>%
    as_vector()
  
  data_list <- list(Nerror = Nerror,
                    Nrep = Nrep,
                    Ngen = Ngen,
                    Nlife = Nlife,
                    y.repeat = y.repeat,
                    genID = genID,
                    durID = durID,
                    lifeID = lifeID)
  return(data_list)
}

scpn_list <- data_list_fun(scpn3)

gcmrc_list <- data_list_fun(gcmrc3)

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


scpn_mod <- jagsUI::jags(data = scpn_list,
                        inits = NULL,
                        parameters.to.save = parms,
                        model.file = model_file,
                        n.chains = 3,
                        n.iter = 4000,
                        #n.burnin = 5000,
                        #n.thin = 10,
                        parallel = T)

MCMCtrace(scpn_mod$samples,
          ISB = FALSE, 
          exact = TRUE,
          pdf = F)

scpn_rhat_list <- scpn_mod$Rhat %>%
  map_if(is.matrix, ~ as.data.frame(.x)) %>%
  map_if(is.data.frame, ~ pivot_longer(.x, cols = everything())) %>%
    map_if(is.data.frame, ~ select(.x, value)) %>%
  map_if(is.data.frame, ~ as_vector(.x))

scpn_rhat <- scpn_rhat_list %>%
  enframe(name = "list_name", value = "value") %>%
  unnest(value)

saveRDS(scpn_rhat,here('Model_Outputs',
                       'GenVSp_Models',
                       'SCPN_genussum_model_Rhat.RDS'))

ggplot(scpn_rhat) +
  geom_histogram(aes(x = value)) +
  geom_vline(xintercept = 1.1, linetype = 2, linewidth = 1)

gcmrc_mod <- jagsUI::jags(data = gcmrc_list,
                          inits = NULL,
                          parameters.to.save = parms,
                          model.file = model_file,
                          n.chains = 3,
                          n.iter = 100000,
                          n.burnin = 10000,
                          n.thin = 20,
                          parallel = T)

gcmrc_rhat_list <- gcmrc_mod$Rhat %>%
  map_if(is.matrix, ~ as.data.frame(.x)) %>%
  map_if(is.data.frame, ~ pivot_longer(.x, cols = everything())) %>%
  map_if(is.data.frame, ~ select(.x, value)) %>%
  map_if(is.data.frame, ~ as_vector(.x))

gcmrc_rhat <- gcmrc_rhat_list %>%
  enframe(name = "list_name", value = "value") %>%
  unnest(value)

saveRDS(gcmrc_rhat,here('Model_Outputs',
                        'GenVSp_Models',
                        'GCMRC_genussum_model_Rhat.RDS'))

ggplot(gcmrc_rhat) +
  geom_histogram(aes(x = value)) +
  geom_vline(xintercept = 1.1, linetype = 2, linewidth = 1)

MCMCtrace(gcmrc_mod$samples)

# Get summaries -----------------------------------------------------------

scpn_sum <- summary(scpn_mod$samples)
gcmrc_sum <- summary(gcmrc_mod$samples)

scpn_meds <- as.data.frame(scpn_sum$quantiles) %>%
  rownames_to_column(var = "parm")

saveRDS(scpn_meds, here('Model_Outputs',
                        'GenVSp_Models',
                        'SCPN_genussum_model_summary.RDS'))

gcmrc_meds <- as.data.frame(gcmrc_sum$quantiles) %>%
  rownames_to_column(var = "parm")

saveRDS(gcmrc_meds, here('Model_Outputs',
                        'GenVSp_Models',
                        'GCMRC_genussum_model_summary.RDS'))


# Get detection errors just for existing genera/durations -----------------

scpn_med2 <- scpn_meds %>%
  filter(str_detect(parm, 'pr.abs.err')) %>%
  filter(!str_detect(parm, "error")) %>%
  separate(parm, 
           into = c("genID",
                    "durID"),
           sep = ",") %>%
  mutate(genID = str_sub(genID, 12, nchar(genID)),
         durID = str_sub(durID, 1, (nchar(durID)-1))) %>%
  mutate(genID = as.numeric(genID),
         durID = as.numeric(durID))

scpn4 <- scpn3 %>%
  distinct(Genus, genID, Duration2, durID) %>%
  left_join(scpn_med2, by = c("genID", "durID"))

saveRDS(scpn4, here('Model_Outputs',
                        'GenVSp_Models',
                        'SCPN_genussum_detectionerrors.RDS'))

ggplot(scpn4) +
  geom_pointrange(aes(x = reorder(Genus, `50%`), y = `50%`,
                      color = Duration2,
                      ymin = `2.5%`,
                      ymax = `97.5%`),
                  position = position_jitterdodge(
                    jitter.width = 0.2,   # Spread points horizontally within the group
                    dodge.width = 0.75))+    # Separate different color groups side-by-side) 
  labs(x = "Genus",
       y = "Detection error \n (Median and 95% BCI)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1
  )) +
  scale_color_manual(values = c( "#c994c7","#dd1c77"),
                     labels = c("short-lived", "long-lived"),
                     name = "")

ggsave(here('Pictures',
            'GenusModel_Genus_Detection_Errors.jpg'),
       height = 6,
       width = 16,
       units = "in",
       dpi = 600)

gcmrc_med2 <- gcmrc_meds %>%
  filter(str_detect(parm, 'pr.abs.err')) %>%
  filter(!str_detect(parm, "error")) %>%
  separate(parm, 
           into = c("genID",
                    "durID"),
           sep = ",") %>%
  mutate(genID = str_sub(genID, 12, nchar(genID)),
         durID = str_sub(durID, 1, (nchar(durID)-1))) %>%
  mutate(genID = as.numeric(genID),
         durID = as.numeric(durID))

gcmrc4 <- gcmrc3 %>%
  distinct(GenusName, genID, Duration, Duration2, durID) %>%
  left_join(gcmrc_med2, by = c("genID", "durID"))

saveRDS(gcmrc4, here('Model_Outputs',
                    'GenVSp_Models',
                    'GCMRC_genussum_detectionerrors.RDS'))

ggplot(gcmrc4) +
  geom_pointrange(aes(x = reorder(GenusName, `50%`), y = `50%`,
                      color = Duration2,
                      ymin = `2.5%`,
                      ymax = `97.5%`),
                  position = position_jitterdodge(
                    jitter.width = 0.2,   # Spread points horizontally within the group
                    dodge.width = 0.75))+    # Separate different color groups side-by-side) 
  labs(x = "Genus",
       y = "Detection error \n (Median and 95% BCI)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1
  )) +
  scale_color_manual(values = c("#dd1c77", "#c994c7"),
                     labels = c("short-lived", "long-lived"),
                     name = "")
