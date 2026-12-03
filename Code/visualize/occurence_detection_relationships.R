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

#SCPN
scpn_sum <- readRDS(here("Model_Outputs",
                       "YearQuadSub_Models",
                       "scpn_median_CIwidth_summaries_allmods.RDS"))  

scpn_dat <- read_csv(here('Raw_Data',
                          'SCPN_Data',
                         'all_species',
                         'NPS_07162025_all.csv'))%>%
  filter(!str_detect(CurrentSpecies, "UNK1|unk1|UNK2|unk2|WUPA|WACA|PETR|PEFO|10052|MEVE|_|GLCA|UNK|GRCA|0712|Unk05|CHCU|_ANN|unk|Unk|BAND|-")) 

#GCMRC
gcmrc_sum <- readRDS(here("Model_Outputs",
                       "YearQuadSub_Models",
                       "gcmrc_median_CIwidth_summaries_allmods.RDS"))  

gcmrc_dat <- read_csv(here('Raw_Data',
                           "GCMRC_Data",
                          "gcmrc_speciesList.csv"))


# Prep occurence datasets -------------------------------------------------

scpn_dat2 <- scpn_dat %>%
 # filter(Obs_type == "Regular") %>%
  separate(CurrentSpecies,
           into = c("Genus", "species"),
           sep = " ",
           remove = F) %>%
  filter(NestedQuadratSizeClass > 0 ) %>%
  group_by(Genus, NestedQuadratSizeClass) %>%
  reframe(num_occurence = n()) %>%
  ungroup()

gcmrc_dat2 <- gcmrc_dat %>%
  mutate(GenusName = case_when(GenusName %in% c("Sporobolus cryptandrus" ,"Sprorobolus") ~ "Sporobolus",
                               TRUE ~ GenusName)) %>%
  group_by(GenusName) %>%
  reframe(num_occurence = sum(NumberofFoliarObservations)) %>%
  ungroup()


# Combine occurence and detection datasets --------------------------------

gcmrc2 <- gcmrc_sum %>%
  left_join(gcmrc_dat2, by = "GenusName")

scpn2 <- scpn_sum %>%
  left_join(scpn_dat2, by = c("Genus", 'quadsz' = "NestedQuadratSizeClass"))


# Filter data of interest -------------------------------------------------

gcmrc3 <- gcmrc2 %>%
  filter(nyears == 2) %>%
  mutate(dataset = "GCMRC_1m2") %>%
  dplyr::select(dataset, median, CI_width, GenusName, num_occurence)

scpn3 <- scpn2 %>%
  filter(nyears == 6) %>%
  filter(quadsz %in% c(3, 5)) %>%
  mutate(dataset = case_when(quadsz == 3 ~ "SCPN_1m2",
                             quadsz == 5 ~ "SCPN_10m2")) %>%
  dplyr::select(dataset, median, CI_width, Genus, num_occurence) %>%
  rename(GenusName = Genus)

all_dat <- gcmrc3 %>%
  bind_rows(scpn3)


# Plot --------------------------------------------------------------------

pal <- scico(palette = "turku",
             n = 5)

a <- ggplot(all_dat) +
  geom_point(aes(x = num_occurence, y = median, color = dataset)) +
  scale_x_log10() +
  scale_color_manual(values = c('#c0bb99',"#FFE5E5", '#928B5A'))+
  labs(x= "Number of occurrences across dataset",
       y = "Median detection error")


b <- ggplot(all_dat) +
  geom_point(aes(x = num_occurence, y = CI_width, color = dataset))  +
  scale_x_log10() +
  scale_color_manual(values = c('#c0bb99',"#FFE5E5", '#928B5A')) +
  labs(x = "Number of occurrences across dataset",
       y = "Credible interval width")

a +b +
  plot_layout(guides = "collect") +
  plot_annotation(tag_level = "A")

ggsave(here('Pictures',
            'detection_error_occurrence.jpg'),
       height = 4,
       width = 8,
       units = "in")


