
# Load packages -----------------------------------------------------------

# Load packages, here and tidyverse for coding ease, 
package.list <- c("here", "tidyverse", 'scico', 'patchwork') 

## Installing them if they aren't already on the computer
new.packages <- package.list[!(package.list %in% installed.packages()[,"Package"])]
if(length(new.packages)) install.packages(new.packages)

## And loading them
for(i in package.list){library(i, character.only = T)}

theme_set(theme_bw())


# Load data ---------------------------------------------------------------


# Emily GCMRC results -----------------------------------------------------

gc_rep_data <- readRDS(here("Cleaned_Data",
                            "all_gcmrc_repeat_observations_nopathway.RDS")) 

gc_data_lists <- readRDS(here("Cleaned_Data",
                              "Model_Inputs",
                              'YearQuadSub_Models',
                              "gcmrc_all_nyear_modelinputlists_list.RDS"))

names(gc_data_lists) <- 1:3

#473 species and spp
gc_species <- read_csv(here("Raw_Data", "GCMRC_Data",
                            'gcmrc_speciesList.csv')) %>%
  filter(!is.na(ScientificName)) %>%
  filter(!str_detect(ScientificName, "Unknown|Aquatic|unknown")) %>%
  mutate(GenusName = case_when(GenusName %in% c("Sporobolus cryptandrus", 'Sprorobolus') ~ "Sporobolus",
                               TRUE ~ GenusName))

gc_model_outputs <- readRDS(here("Model_Outputs",
                                 "YearQuadSub_Models",
                                 "gcmrc_all_nyear_modeloutputs_list.RDS"))

#to match for shared genera:
scpn_results <- readRDS(here("Model_Outputs",
                             "YearQuadSub_Models",
                             "scpn_median_CIwidth_summaries_allmods.RDS")) %>%
  filter(nyears <= 3) %>%
  filter(quadsz == 3)


#Plots for Emily's data - compare to the 1m2 quadrat data from SCPN:
#detection error in the two years
#CI width in the two years
#change in detection error and CI in the two years
#filter just genera shared between two and plot the same above


# Frequency plots ---------------------------------------------------------

gen_sum <- gc_species %>%
  group_by(GenusName) %>%
  reframe(frequency = sum(NumberofFoliarObservations, na.rm = T)) %>%
  ungroup()

#how do the genera detected across all years vary in their frequency in the dataset
distrib_fun <- function(list_element){
  
  
  data_list <- gc_data_lists[[list_element]]
  df <- data_list[[1]]
  
  total <- df %>%
    distinct(Site, Transect, Zone, PlotLocationId) %>%
    tally(name = "total_quads") %>%
    dplyr::select(total_quads) %>%
    as_vector()
  
  freq_sum <- df %>%
    group_by(GenusName) %>%
    tally(name = "Genus_Frequency") %>%
    mutate(nyears = {{list_element}}) %>%
    mutate(n_quads = total) %>%
    ungroup()
  
  return(freq_sum)
  
}

vect <- c('1', '2', '3')

freq_list <- lapply(vect, distrib_fun)

freq_df <- bind_rows(freq_list) %>%
  rowwise( )%>%
  mutate(prop = Genus_Frequency/n_quads) %>%
  ungroup()

ggplot(freq_df, aes(x = nyears, y = Genus_Frequency)) +
  geom_violin(fill = '#c0bb99') +
  #scale_y_log10()+
  labs(x = "Number of survey years",
       y = "Frequency of detection (by genus)")

ggsave(here("Pictures",
            'gcmrc_freq_genera_quadsz_nyears.jpg'),
       height = 5,
       width = 7, 
       units = "in",
       dpi = 600)


# Detection error and CI across years -------------------------------------

sum_fun <- function(list_element){
  
  data_list <- gc_data_lists[[list_element]]
  
  df <- data_list[[1]]
  
  df2 <- df %>%
    distinct(GenusName, genID2, durID)
  
  md <- gc_model_outputs[[list_element]]
  
  sum <- summary(md$samples)
  
  quant <- as.data.frame(sum$quantiles) %>%
    rownames_to_column(var = "parm") %>%
    filter(str_detect(parm, "pr.abs.err")) %>%
    filter(!str_detect(parm, "error")) %>%
    rowwise() %>%
    mutate(CI_width = `97.5%` - `2.5%`) %>%
    ungroup() %>%
    rename(median = `50%`) %>%
    separate(parm, 
             into = c("genID2", "durID"),
             sep = ",") %>%
    mutate(genID2 = str_sub(genID2, 12, (nchar(genID2))),
           durID = str_sub(durID, 1, (nchar(durID)-1))) %>%
    mutate(genID2 = as.numeric(genID2),
           durID = as.numeric(durID)) %>%
    dplyr::select(genID2, durID, median, CI_width) %>%
    left_join(df2, by = c("genID2", "durID")) %>%
    filter(!is.na(GenusName)) %>%
    mutate(nyears = {{list_element}})
  
  return(quant)
  
}


quant_list <- lapply(c("1", "2", '3'), sum_fun)  
#names(quant_list) <- names(model_outputs)  

quant_df <- bind_rows(quant_list) %>%
  mutate(nyears = as.numeric(nyears) )

saveRDS(quant_df, here("Model_Outputs",
                       "YearQuadSub_Models",
                       "gcmrc_median_CIwidth_summaries_allmods.RDS"))  

pal <- scico(palette = "turku",
             n = 5)

n_models <- quant_df %>%
  distinct(GenusName, nyears) %>%
  group_by(GenusName) %>%
  tally(name= "n_models") %>%
  ungroup()

med_sum <- quant_df %>%
  group_by(nyears) %>%
  reframe(mean_med = mean(median),
          sd = sd(median),
          total = n(),
          median_median = median(median),
          lci = quantile(median, probs = 0.025, type = 8),
          uci = quantile(median, probs = 0.975, type = 8))

(med_plot1 <- med_sum  %>%
    mutate(nyears = as.factor(nyears)) %>%
    ggplot() +
    geom_line(aes(x = nyears, y = median_median, group = 1),
              color = "#928B5A") +
    geom_pointrange(aes(x = nyears, y = median_median,
                        ymin = lci, ymax = uci),
                    shape = 21,
                    color = "black",
                    fill = "#c0bb99") +
    labs(x = "Number of years of sampling \n(number of genera in dataset)",
         y = "Detection error probability \n(median and 95% BCI of posterior medians)",
         title = "All genera")+
    # scale_color_scico_d(palette = "turku",
    #                     labels = c("0.01", "0.1", "1", '5', '10'),
    #                     name = expression("Quadrat size (m"^2*")")) +
    scale_x_discrete(labels = c("1 \n(56)",
                                '2 \n(73)',
                                '3 \n(93)')) +
    theme(axis.text.x = element_blank(),
          axis.title.x = element_blank()))

#55 genera that occur across models
med_sum2 <- quant_df %>%
  left_join(n_models, by = "GenusName") %>%
  filter(n_models == 3) %>%
  group_by(nyears) %>%
  reframe(mean_med = mean(median),
          sd = sd(median),
          total = n(),
          median_median = median(median),
          lci = quantile(median, probs = 0.025, type = 8),
          uci = quantile(median, probs = 0.975, type = 8))

(med_plot2 <- med_sum2  %>%
    mutate(nyears = as.factor(nyears)) %>%
    ggplot() +
    geom_line(aes(x = nyears, y = median_median, group = 1),
              color = "#928B5A") +
    geom_pointrange(aes(x = nyears, y = median_median,
                        ymin = lci, ymax = uci),
                    shape = 21,
                    color = "black",
                    fill = "#c0bb99") +
    geom_line(aes(x = nyears, y = median_median),
              color = "#928B5A") +
    labs(x = "Number of years of sampling",
         y = "Detection error probability \n(median and 95% BCI of posterior medians)",
         title = "Genera shared across years (n = 55)")+
    # scale_color_scico_d(palette = "turku",
    #                     labels = c("0.01", "0.1", "1", '5', '10'),
    #                     name = expression("Quadrat size (m"^2*")")) +
    theme(axis.text = element_blank(),
          axis.title = element_blank()))

ci_sum <- quant_df %>%
  group_by(nyears) %>%
  reframe(mean_ciwidth = mean(CI_width),
          sd = sd(CI_width),
          median_ciwidth = median(CI_width),
          lci = quantile(CI_width, probs = 0.025, type = 8),
          uci = quantile(CI_width, probs = 0.975, type = 8))

(ci_plot1 <- ci_sum  %>%
    mutate(nyears = as.factor(nyears)) %>%
    ggplot() +
    geom_line(aes(x = nyears, y = median_ciwidth, group = 1),
              color = "#928B5A") +
    geom_pointrange(aes(x = nyears, y = median_ciwidth,
                        ymin = lci, ymax = uci),
                    shape = 21,
                    color = "black",
                    fill = "#c0bb99") +
    geom_line(aes(x = nyears, y = median_ciwidth),
              color = "#b6b088") +
    labs(x = "Number of years of sampling \n(number of genera in dataset)",
         y = "Detection error credible interval \n(median and 95% BCI of posterior medians)")+
    # scale_color_scico_d(palette = "turku",
    #                     labels = c("0.01", "0.1", "1", '5', '10'),
    #                     name = expression("Quadrat size (m"^2*")"))  +
    scale_x_discrete(labels = c("1 \n(56)",
                                '2 \n(73)',
                                '3 \n(93)')) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)))

ci_sum2 <- quant_df %>%
  left_join(n_models, by = "GenusName") %>%
  filter(n_models == 3) %>%
  group_by(nyears) %>%
  reframe(mean_ciwidth = mean(CI_width),
          sd = sd(CI_width),
          median_ciwidth = median(CI_width),
          lci = quantile(CI_width, probs = 0.025, type = 8),
          uci = quantile(CI_width, probs = 0.975, type = 8))

(ci_plot2 <- ci_sum2  %>%
    mutate(nyears = as.factor(nyears)) %>%
    ggplot() +
    geom_line(aes(x = nyears, y = median_ciwidth, group = 1),
              color = "#928B5A") +
    geom_pointrange(aes(x = nyears, y = median_ciwidth,
                        ymin = lci, ymax = uci),
                    shape = 21,
                    color = "black",
                    fill = "#c0bb99") +
    geom_line(aes(x = nyears, y = median_ciwidth),
              color = "#c0bb99") +
    labs(x = "Number of years of sampling",
         y = "Detection error credible interval \n(median and 95% BCI of posterior medians)")+
    # scale_color_scico_d(palette = "turku",
    #                     labels = c("0.01", "0.1", "1", '5', '10'),
    #                     name = expression("Quadrat size (m"^2*")"))  +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.text.y = element_blank(),
          axis.title.y = element_blank()))

(med_plot1 + med_plot2) / (ci_plot1 + ci_plot2) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A")

ggsave(here("Pictures",
            'gcmrc_medcideterror_allsharedgenera_byyear.jpg'),
       height = 8,
       width = 10,
       units = "in",
       dpi = 600)

# Compare to SCPN ---------------------------------------------------------

#cbc7aa

scpn2 <- scpn_results |> 
  filter(nyears == 3) |> 
  rename(GenusName = Genus) |> 
  mutate(dataset = "SCPN") |> 
  dplyr::select(-quadsz, -id)

quant2 <- quant_df |> 
  mutate(dataset = "GCMRC") |> 
  filter(nyears == 3) |> 
  bind_rows(scpn2) |> 
  group_by(GenusName, durID) |> 
  mutate(ndata = n()) |> 
  ungroup()

p1 <- ggplot(quant2,
             aes(x = dataset ,
                 y = median,
                 fill = dataset)) +
  geom_violin() +
  scale_fill_manual(values = c('#c0bb99', '#928B5A')) +
  labs(title = "All genera", 
       x = "Dataset",
       y = "Median genus-level detection error")


p2 <- quant2 %>%
  filter(ndata ==2 ) %>%
  ggplot(aes(x = dataset ,
             y = median,
             fill = dataset)) +
  geom_violin() +
  scale_fill_manual(values = c('#c0bb99', '#928B5A')) +
  labs(title = "Shared genera",
       x = "Dataset",
       y = "")


p3 <- ggplot(quant2,
             aes(x = dataset ,
                 y = CI_width,
                 fill = dataset)) +
  geom_violin() +
  scale_fill_manual(values = c('#c0bb99', '#928B5A')) +
  labs(title = "All genera", 
       x = "Dataset",
       y = "Detection error credible interval widths")


p4 <- quant2 %>%
  filter(ndata ==2 ) %>%
  ggplot(aes(x = dataset ,
             y = CI_width,
             fill = dataset)) +
  geom_violin() +
  scale_fill_manual(values = c('#c0bb99', '#928B5A')) +
  labs(title = "Shared genera",
       x = "Dataset",
       y = "")

(p1 + p2)/(p3 + p4) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A")

ggsave(here("Pictures",
            'gcmrc_scpn_deterrormedciwidth_comparison.jpg'),
       height = 6,
       width =6,
       units = "in",
       dpi = 600)


# Tile plot ---------------------------------------------------------------

tile_prep_fun <- function(list_element){
  
  data_list <- gc_data_lists[[list_element]]
  Ngen <- data_list$Ngen
  
  return(Ngen)
  
}

vect2 <- c('1','2', '3')

tile_list2 <- lapply(vect2, tile_prep_fun)

tile_df2 <- tibble(Ngen = unlist(tile_list2)) %>%
  mutate(id = 1:n()) %>%
  mutate(nyears = id)

ggplot(tile_df2,aes(x = nyears, y = 1, fill = Ngen)) +
  geom_tile(color = "white") +
  geom_text(aes(label = Ngen), color = "white") +
  scale_fill_viridis_c(option = "mako",
                       direction = -1, 
                       name = "Number \nof genera") +
  scale_x_continuous(breaks = c(1,2)) +
  labs(x = "Number of years",
       y = "") +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

ggsave(here("Pictures",
            'gcmrc_years_ngenera_tile.jpg'),
       height = 2,
       width = 5, 
       units = "in",
       dpi = 600)

# Pull out genus-duration detection errors for full model -----------------

data_list <- gc_data_lists$`3`

df <- data_list[[1]]

df2 <- df %>%
  distinct(GenusName, genID2, durID)

sum <- summary(gc_model_outputs$`3`$samples)

gcmrc_sum <- as.data.frame(sum$quantiles) %>%
  rownames_to_column(var = "parm") %>%
  filter(str_detect(parm, "pr.abs.err")) %>%
  filter(!str_detect(parm, "error")) %>%
  rowwise() %>%
  mutate(CI_width = `97.5%` - `2.5%`) %>%
  ungroup() %>%
  rename(median = `50%`,
         lci = `2.5%`,
         uci = `97.5%`) %>%
  separate(parm, 
           into = c("genID2", "durID"),
           sep = ",") %>%
  mutate(genID2 = str_sub(genID2, 12, (nchar(genID2))),
         durID = str_sub(durID, 1, (nchar(durID)-1))) %>%
  mutate(genID2 = as.numeric(genID2),
         durID = as.numeric(durID)) %>%
  dplyr::select(genID2, durID, median, lci, uci, CI_width) %>%
  left_join(df2, by = c("genID2", "durID")) %>%
  filter(!is.na(GenusName)) %>%
  mutate(Duration = case_when(durID == 1  ~ "short-lived",
                              durID == 2 ~ "long-lived")) %>%
  dplyr::select(GenusName, Duration, median, lci, uci, CI_width)

write_csv(gcmrc_sum, here('Model_Outputs',
                          'OG_Model',
                          'gcmrc_genus_detection_errors.csv'))

# look at differences between genus-level SCPN-GCMRC ----------------------

scpn3 <- scpn2 %>%
  mutate(Duration = case_when(durID == 1  ~ "short-lived",
                              durID == 2 ~ "long-lived")) %>%
  dplyr::select(GenusName, Duration, median, dataset) %>%
  mutate(dataset = 'SCPN_median')

all <- gcmrc_sum %>%
  mutate(dataset = "GCMRC_median") %>%
  dplyr::select(GenusName, Duration, median, dataset) %>%
  bind_rows(scpn3) %>%
  pivot_wider(names_from = dataset,
              values_from = median) %>%
  rowwise() %>%
  mutate(median_difference = SCPN_median-GCMRC_median) %>%
  ungroup() %>%
  mutate(sites = case_when(!is.na(SCPN_median) & is.na(GCMRC_median) ~ "SCPN",
                           !is.na(GCMRC_median) & is.na(SCPN_median) ~ "GCMRC",
                           !is.na(median_difference) ~ "BOTH",
                           TRUE ~ NA_character_))

ggplot(all) +
  geom_histogram(aes(x = median_difference)) +
  labs(x = "Difference in detection error between SCPN and GCMRC\n(negative = GCMRC higher; positive = SCPN higher)",
       y = "Number of genera")

ggsave(here("Pictures",
            'gcmrc_scpn_detection_differences.jpg'),
       height = 2,
       width = 5, 
       units = "in",
       dpi = 600)

saveRDS(all, here('Model_Outputs',
                  'OG_Model',
                  'GCMRC_SCPN_Differences_all_genera.RDS'))