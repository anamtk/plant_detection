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
  ungroup() %>%
mutate(y1 = case_when(Regular > 0 ~ 1,
                      TRUE ~ 0),
       y2 = case_when(Repeat > 0 ~ 1,
                      TRUE ~ 0))
  
#Nerror
Nerror <- nrow(dat2)

#Nrep
Nrep <- 2

#y.repeat[i ,r]
y.repeat <- dat2 %>%
  dplyr::select(y1, y2) %>%
  as.matrix()

#genID[i]
genID <- dat2$genID
#durID[i]
durID <- dat2$durID

#Ngen
Ngen <- length(unique(dat2$genID))


gen_df <- dat2 %>%
  distinct(Genus, genID, Lifeform) %>%
  arrange(genID) %>%
  group_by(Lifeform) %>%
  mutate(lifeID = cur_group_id()) %>%
  ungroup( )

#pathID[g]
#pathID <- gen_df$pathID

#lifeID[g]
lifeID <- gen_df$lifeID

Nlife <- length(unique(lifeID))


# Compile datalist --------------------------------------------------------

data_list <- list(Nerror = Nerror,
                  Nrep = Nrep,
                  y.repeat = y.repeat,
                  genID = genID,
                  durID = durID,
                  Ngen = Ngen,
                  Nlife = Nlife,
                  #pathID = pathID,
                  lifeID = lifeID)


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

det_mod <- jagsUI::jags(data = data_list,
                        inits = NULL,
                        parameters.to.save = parms,
                        model.file = model_file,
                        n.chains = 3,
                        n.iter = 4000,
                        #nburnin = 1000,
                        #n.thin = 5,
                        parallel = T)

MCMCtrace(det_mod$samples)


# Get summaries -----------------------------------------------------------

sum <- summary(det_mod$samples)

meds <- as.data.frame(sum$quantiles) %>%
  rownames_to_column(var = "parm")


# Plotting ----------------------------------------------------------------

#things I want to plot:
#genus and duration detection errors by genus

#functional group-level detection probabilities (pathway, lifeform, duration)

#genus and duration detection errors
gen_meds <- meds %>%
  filter(str_detect(parm, 'pr.abs.err')) %>%
  filter(!str_detect(parm, "error")) %>%
  separate(parm, 
           into = c("genID",
                    "durID"),
           sep = ",") %>%
  mutate(genID = str_sub(genID, 12, nchar(genID)),
         durID = str_sub(durID, 1, (nchar(durID)-1))) %>%
  mutate(genID = as.numeric(genID),
         durID = as.numeric(durID))# %>%
  #left_join(gen_df, by ="genID") %>%

gen_df2 <- dat2 %>%
  distinct(genID, durID)

gen_meds2 <- gen_df2 %>%
  left_join(gen_meds, by = c("genID", 'durID')) %>%
  mutate(Duration = case_when(durID == 1 ~ "short-lived",
                              TRUE ~ "long-lived")) %>%
  left_join(gen_df, by = "genID")


ggplot(gen_meds2) +
  geom_pointrange(aes(x = reorder(Genus, `50%`), y = `50%`,
                      color = Duration,
                      ymin = `2.5%`,
                      ymax = `97.5%`),
                  position = position_jitterdodge(
                    jitter.width = 0.2,   # Spread points horizontally within the group
                    dodge.width = 0.75))+    # Separate different color groups side-by-side) 
  labs(x = "Genus",
       y = "Detection error \n (Median and 95% BCI)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1
                                   )) +
  scale_color_manual(values = c("#dd1c77", "#c994c7"))

ggsave(here('Pictures',
             'Genus_Detection_Errors.jpg'),
        height = 6,
        width = 16,
        units = "in",
        dpi = 600)

life_paths <- gen_df %>%
  distinct(Lifeform, Pathway, lifeID, pathID)

#functional group-level detection probabilities (pathway, lifeform, duration)
fn_meds <- meds %>%
  filter(str_detect(parm, "E.p.all")) %>%
  separate(parm, 
           into = c('pathID',
                    'lifeID',
                    'durID'),
           sep = ",") %>%
  mutate(pathID = str_sub(pathID, 9, 9),
         durID = str_sub(durID, 1, 1)) %>%
  mutate(pathID = as.numeric(pathID),
         durID = as.numeric(durID),
         lifeID = as.numeric(lifeID)) %>%
  left_join(life_paths, by = c("pathID", "lifeID"))%>%
  mutate(Duration = case_when(durID == 1 ~ "short-lived",
                              TRUE ~ "long-lived")) %>%
  unite("Path_Life",
        c("Pathway", "Lifeform"),
        sep = " ",
        remove = F)

#make sure there are actually short and long lived c3 and c4 forbs and graminoids in dataset
#which there are
fn_df <- dat2 %>%
  distinct(Lifeform, Pathway, Duration)

ggplot(fn_meds) +
  geom_pointrange(aes(x  = reorder(Path_Life, `50%`),
                      y = `50%`,
                      ymin = `2.5%`,
                      ymax = `97.5%`,
                      color = Duration),
                  position = position_jitterdodge(
                    jitter.width = 0.2,   # Spread points horizontally within the group
                    dodge.width = 0.75))+
  scale_color_manual(values = c("#dd1c77", "#c994c7")) +
  labs(x = "Lifeform and pathway",
       y = "Detection error \n (Median and 95% BCI)") 


ggsave(here('Pictures',
            'LifePath_Detection_Errors.jpg'),
       height = 5,
       width = 6,
       units = "in",
       dpi = 600)


# How many genera missing? ------------------------------------------------

gn_inc <- dat2 %>%
  distinct(Genus)

gn_rm <- data %>%
  separate(CurrentSpecies,
           into = c("Genus", "spp"),
           sep = " ",
           remove = F) %>%
  distinct(Genus)

gn_rm %>%
  filter(!Genus %in% gn_inc$Genus) %>%
  tally()




