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
                              TRUE ~ Duration))


ids <- readRDS(here('Cleaned_Data',
                     'Model_Inputs',
                    'YearQuadSub_Models',
                     'scpn_all_nyear_quadsize_modelinput_quadyrnumIDs.RDS')) %>%
  mutate(id = 1:n())

data_lists <- readRDS(here("Cleaned_Data",
                        "Model_Inputs",
                        'YearQuadSub_Models',
                        "scpn_all_nyear_quadsize_modelinputlists_list.RDS"))

names(data_lists) <- 1:30

model_outputs <- readRDS(here("Model_Outputs",
                       "YearQuadSub_Models",
                       "scpn_all_nyear_quadsize_modeloutputs_list.RDS"))

all_dat <- read_csv(here('Raw_Data',
                         'SCPN_Data',
                        'all_species',
                        'NPS_07162025_all.csv'))%>%
  filter(!str_detect(CurrentSpecies, "UNK1|unk1|UNK2|unk2|WUPA|WACA|PETR|PEFO|10052|MEVE|_|GLCA|UNK|GRCA|0712|Unk05|CHCU|_ANN|unk|Unk|BAND|-")) 

# Getting accumulation of #species/genera ---------------------------------

quad_sums <- rep_data %>%
  distinct(Park, EcoSite, Plot, Transect, Quadrat, EventYear) %>%
  group_by(Park, EcoSite, EventYear) %>%
  tally()

species_sum <- all_dat %>%
  distinct(Park, EcoSite, CurrentSpecies) %>%
  group_by(Park, EcoSite) %>%
  tally() %>%
  ungroup() %>%
  filter(Park != "ELMA")

genus_sum <- all_dat %>%
  separate(CurrentSpecies, 
           into = c("genus", "species"), 
           sep = " ",
           remove = F) %>%
  distinct(Park, EcoSite, genus) %>%
  group_by(Park, EcoSite) %>%
  tally(name = "n_totalgenera") %>%
  ungroup() %>%
  filter(Park != "ELMA")

rep_sp_sum <- rep_data %>%
  distinct(Park, EcoSite, CurrentSpecies) %>%
  group_by(Park, EcoSite) %>%
  tally() %>%
  ungroup() 

rep_gen_sum <- rep_data %>%
  separate(CurrentSpecies, 
           into = c("genus", "species"), 
           sep = " ",
           remove = F) %>%
  distinct(Park, EcoSite, genus) %>%
  group_by(Park, EcoSite) %>%
  tally() %>%
  ungroup() 
  
genus_sum_fun <- function(list_element){
  
  data_list <- data_lists[[list_element]]
  df <- data_list[[1]]
  
  gen_sum <- df %>%
    distinct(Park, EcoSite, Genus) %>%
    group_by(Park, EcoSite) %>%
    tally(name = "n_repgenera") %>%
    ungroup() 
  
  quad_sum <- df %>%
    distinct(Park, EcoSite, Plot, Transect, Quadrat) %>%
    group_by(Park, EcoSite) %>%
    tally(name = "num_quads")
  
  gen_sum2 <- genus_sum %>%
    left_join(gen_sum, by = c("Park", "EcoSite")) %>%
    left_join(quad_sum, by = c("EcoSite", "Park")) %>%
    replace_na(list(n_repgenera = 0, num_quads = 0)) %>%
    rowwise() %>%
    mutate(fail = n_totalgenera - n_repgenera) %>%
    mutate(prop = n_repgenera/n_totalgenera) %>%
    ungroup() %>%
    mutate(id = {{list_element}}) 
  
  return(gen_sum2)
  
}  

vect <- 1:30

genera_list <- lapply(vect, genus_sum_fun)

genera_df <- bind_rows(genera_list) %>%
  left_join(ids, by = 'id') %>%
  filter(num_quads > 0) %>%
  mutate(quadsz = as.factor(quadsz)) 

prop_mod <- glmmTMB(n_repgenera ~ num_quads*quadsz + (1|EcoSite),
                    weights = n_totalgenera,
                    data = genera_df,
                    family = poisson)

simulateResiduals(prop_mod, plot = T)

summary(prop_mod)

r2(prop_mod)
  
ggplot() +
  geom_point(data = genera_df, aes(x = num_quads, y = prop, color = quadsz)) +
  geom_smooth(data = genera_df, 
              aes(x = num_quads, y = prop, color = quadsz),
              method = "lm",
              se = F) +
  scale_color_scico_d(palette = "turku",
                      labels = c("0.01", "0.1", "1", '5', '10'),
                      name = expression("Quadrat size (m"^2*")")) +
  labs(x = "Number of quadrats surveyed",
       y = "Proportion of all genera observed")

ggsave(here("Pictures",
            'num_genera_quadsz_quadnum.jpg'),
       height = 4,
       width = 6, 
       units = "in",
       dpi = 600)


# Distribution of detection frequencies -----------------------------------

#MAYBE - instead of this - think about how I can show something like
#distributions of detection frequencies per species for each quad 
#and year - like - more getting at the "rare" vs "common" species 
#Does that distribution change a lot??

distrib_fun <- function(list_element){
  
  
  data_list <- data_lists[[list_element]]
  df <- data_list[[1]]
  
  total <- df %>%
    distinct(EcoSite, Plot, Transect, Quadrat) %>%
    tally(name = "total_quads") %>%
    dplyr::select(total_quads) %>%
    as_vector()
  
  freq_sum <- df %>%
    group_by(Genus) %>%
    tally(name = "Genus_Frequency") %>%
    mutate(id = {{list_element}}) %>%
    mutate(n_quads = total) %>%
    ungroup()
  
  return(freq_sum)
  
}

freq_list <- lapply(vect, distrib_fun)

freq_df <- bind_rows(freq_list) %>%
  left_join(ids, by = 'id') %>%
  #left_join(quad_sum, by = c("EcoSite", "Park")) %>%
  mutate(quadsz = as.factor(quadsz)) %>%
  mutate(nyears = as.factor(nyears)) %>%
  rowwise( )%>%
  mutate(prop = Genus_Frequency/n_quads) %>%
  ungroup()

ggplot(freq_df, aes(x = nyears, y = Genus_Frequency, fill = quadsz)) +
  geom_boxplot() +
  scale_y_log10()+
  scale_fill_scico_d(palette = "turku",
                     labels = c("0.01", "0.1", "1", '5', '10'),
                     name = expression("Quadrat size (m"^2*")"))  +
  labs(x = "Number of survey years",
       y = "Frequency of detection (by genus)")

ggsave(here("Pictures",
            'freq_genera_quadsz_nyears.jpg'),
       height = 5,
       width = 7, 
       units = "in",
       dpi = 600)

ggplot(freq_df, aes(x = nyears, y = prop, fill = quadsz)) +
  geom_violin() +
  scale_y_log10()+
  scale_fill_scico_d(palette = "turku",
                     labels = c("0.01", "0.1", "1", '5', '10'),
                     name = expression("Quadrat size (m"^2*")"))  +
  labs(x = "Number of survey years",
       y = "Proportion of quadrats in which genus observed")

ggsave(here("Pictures",
            'prop_genera_quadsz_nyears.jpg'),
       height = 4,
       width = 9, 
       units = "in",
       dpi = 600)


# Number of genera by quad and year tile plot -----------------------------

tile_prep_fun <- function(list_element){
  
  data_list <- data_lists[[list_element]]
  Ngen <- data_list$Ngen
  
  return(Ngen)

}

tile_list <- lapply(vect, tile_prep_fun)

tile_df <- tibble(Ngen = unlist(tile_list)) %>%
  mutate(id = 1:n()) %>%
  left_join(ids, by = 'id') %>%
  #filter(num_quads > 0) %>%
  mutate(quadsz = as.factor(quadsz)) 


ggplot(tile_df,aes(x = nyears, y = quadsz, fill = Ngen)) +
  geom_tile(color = "white") +
  geom_text(aes(label = Ngen), color = "white") +
  scale_fill_viridis_c(option = "mako",
                       direction = -1, 
                       name = "Number \nof genera") +
  scale_x_continuous(breaks = c(1,2,3,4,5,6)) +
  scale_y_discrete(labels = c("0.01", "0.1", "1", '5', '10')) +
  labs(x = "Number of years",
       y = expression("Quadrat size (m"^2*")"))

ggsave(here("Pictures",
            'years_quads_ngenera_tile.jpg'),
       height = 3,
       width = 5, 
       units = "in",
       dpi = 600)

# Detection error and CI across nyears and nquads -------------------------


md <- model_outputs[[1]]

sum <- summary(md$samples)

quant <- as.data.frame(sum$quantiles) %>%
  rownames_to_column(var = "parm") %>%
  filter(str_detect(parm, "pr.abs.err")) %>%
  filter(!str_detect(parm, "error")) %>%
  rowwise() %>%
  mutate(CI_width = `97.5%` - `2.5%`) %>%
  ungroup() %>%
  rename(median = `50%`) %>%
  dplyr::select(median, CI_width) %>%
  mutate(id = 1)

sum_fun <- function(list_element){
  
  data_list <- data_lists[[list_element]]
  
  df <- data_list[[1]]
  
  df2 <- df %>%
    distinct(Genus, genID2, durID)
  
  md <- model_outputs[[list_element]]
  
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
    filter(!is.na(Genus)) %>%
    mutate(id = {{list_element}})
  
  return(quant)
  
}

vect2 <- as.character(vect)
quant_list <- lapply(vect2, sum_fun)  
#names(quant_list) <- names(model_outputs)  
  
quant_df <- bind_rows(quant_list) %>%
  mutate(id = as.numeric(id) ) %>%
  left_join(ids, by  = "id")

saveRDS(quant_df, here("Model_Outputs",
                       "YearQuadSub_Models",
                       "scpn_median_CIwidth_summaries_allmods.RDS"))  

n_models <- quant_df %>%
  distinct(Genus, nyears, id, quadsz) %>%
  group_by(Genus) %>%
  tally(name= "n_models") %>%
  ungroup()


med_sum <- quant_df %>%
  group_by(nyears, quadsz) %>%
  reframe(mean_med = mean(median),
          sd = sd(median),
          total = n(),
          median_median = median(median),
          lci = quantile(median, probs = 0.025, type = 8),
          uci = quantile(median, probs = 0.975, type = 8))

med_plot1 <- med_sum  %>%
  mutate(nyears = as.factor(nyears),
         quadsz = as.factor(quadsz)) %>%
  ggplot() +
  geom_pointrange(aes(x = nyears, y = median_median,
                      ymin = lci, ymax = uci,
                      color = quadsz),
                  position = position_dodge(width = 0.4)) +
  geom_line(aes(x = nyears, y = median_median, color = quadsz, group = quadsz),
            position = position_dodge(width = 0.4)) +
  labs(x = "Number of years of sampling \n(number of genera in dataset)",
       y = "Detection error probability \n(median and 95% BCI of posterior medians)",
       title = "All genera")+
  scale_color_scico_d(palette = "turku",
                      labels = c("0.01", "0.1", "1", '5', '10'),
                      name = expression("Quadrat size (m"^2*")")) +
  scale_x_discrete(labels = c("1 \n(49-161)",
                              '2 \n(66-191)',
                              '3 \n(75-208)',
                              '4 \n(82-215)',
                              '5 \n(92-230)',
                              '6 \n(97-239)')) +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank())

# ggsave(here("Pictures",
#             'meddeterror_byyearquadsize.jpg'),
#        height = 5,
#        width = 7, 
#        units = "in",
#        dpi = 600)

#49 genera that occur across models
med_sum2 <- quant_df %>%
  left_join(n_models, by = "Genus") %>%
  filter(n_models == 30) %>%
  group_by(nyears, quadsz) %>%
  reframe(mean_med = mean(median),
          sd = sd(median),
          total = n(),
          median_median = median(median),
          lci = quantile(median, probs = 0.025, type = 8),
          uci = quantile(median, probs = 0.975, type = 8))

med_plot2 <- med_sum2  %>%
  mutate(nyears = as.factor(nyears),
         quadsz = as.factor(quadsz)) %>%
  ggplot() +
  geom_pointrange(aes(x = nyears, y = median_median,
                      ymin = lci, ymax = uci,
                      color = quadsz),
                  position = position_dodge(width = 0.4)) +
  geom_line(aes(x = nyears, y = median_median, color = quadsz, group = quadsz),
            position = position_dodge(width = 0.4)) +
  labs(x = "Number of years of sampling",
       y = "Detection error probability \n(median and 95% BCI of posterior medians)",
       title = "Genera shared across all models (n = 49)")+
  scale_color_scico_d(palette = "turku",
                      labels = c("0.01", "0.1", "1", '5', '10'),
                      name = expression("Quadrat size (m"^2*")")) +
  theme(axis.text = element_blank(),
        axis.title = element_blank())

ci_sum <- quant_df %>%
  group_by(nyears, quadsz) %>%
  reframe(mean_ciwidth = mean(CI_width),
          sd = sd(CI_width),
          median_ciwidth = median(CI_width),
          lci = quantile(CI_width, probs = 0.025, type = 8),
          uci = quantile(CI_width, probs = 0.975, type = 8))

ci_plot1 <- ci_sum  %>%
  mutate(nyears = as.factor(nyears),
         quadsz = as.factor(quadsz)) %>%
  ggplot() +
  geom_pointrange(aes(x = nyears, y = median_ciwidth,
                      ymin = lci, ymax = uci,
                      color = quadsz),
                  position = position_dodge(width = 0.4)) +
  geom_line(aes(x = nyears, y = median_ciwidth, color = quadsz, group = quadsz),
            position = position_dodge(width = 0.4)) +
  labs(x = "Number of years of sampling \n(number of genera in dataset)",
       y = "Detection error credible interval \n(median and 95% BCI of posterior medians)")+
  scale_color_scico_d(palette = "turku",
                      labels = c("0.01", "0.1", "1", '5', '10'),
                      name = expression("Quadrat size (m"^2*")"))  +
  scale_x_discrete(labels = c("1 \n(49-161)",
                              '2 \n(66-191)',
                              '3 \n(75-208)',
                              '4 \n(82-215)',
                              '5 \n(92-230)',
                              '6 \n(97-239)')) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ci_sum2 <- quant_df %>%
  left_join(n_models, by = "Genus") %>%
  filter(n_models == 30) %>%
  group_by(nyears, quadsz) %>%
  reframe(mean_ciwidth = mean(CI_width),
          sd = sd(CI_width),
          median_ciwidth = median(CI_width),
          lci = quantile(CI_width, probs = 0.025, type = 8),
          uci = quantile(CI_width, probs = 0.975, type = 8))

ci_plot2 <- ci_sum2  %>%
  mutate(nyears = as.factor(nyears),
         quadsz = as.factor(quadsz)) %>%
  ggplot() +
  geom_pointrange(aes(x = nyears, y = median_ciwidth,
                      ymin = lci, ymax = uci,
                      color = quadsz),
                  position = position_dodge(width = 0.4)) +
  geom_line(aes(x = nyears, y = median_ciwidth, color = quadsz, group = quadsz),
            position = position_dodge(width = 0.4)) +
  labs(x = "Number of years of sampling",
       y = "Detection error credible interval \n(median and 95% BCI of posterior medians)")+
  scale_color_scico_d(palette = "turku",
                      labels = c("0.01", "0.1", "1", '5', '10'),
                      name = expression("Quadrat size (m"^2*")"))  +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_blank(),
        axis.title.y = element_blank())

(med_plot1 + med_plot2) / (ci_plot1 + ci_plot2) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A")

ggsave(here("Pictures",
            'medcideterror_allsharedgenera_byyearquadsize.jpg'),
       height = 8,
       width = 10,
       units = "in",
       dpi = 600)

# quant_df %>%
#   mutate(nyears = as.factor(nyears),
#          quadsz = as.factor(quadsz)) %>%
#   ggplot(aes(x = nyears,
#              y = median,
#              fill = quadsz)) +
#   geom_boxplot()
# 
# quant_df %>%
#   mutate(nyears = as.factor(nyears),
#          quadsz = as.factor(quadsz)) %>%
#   ggplot(aes(x = nyears,
#              y = CI_width,
#              fill = quadsz)) +
#   geom_boxplot()
# 



# Compute changes in CI and detection error -------------------------------

delta_fun <- function(quadsize, 
                      variable,
                      variable_name){
  
  df <- quant_df %>%
    filter(quadsz == {{quadsize}})%>%
    dplyr::select(quadsz, durID, {{variable}}, Genus, nyears) %>%
    pivot_wider(names_from = "nyears",
                values_from = {{variable}}) %>%
    dplyr::select(durID, Genus, quadsz, `1`, `2`,
                  `3`, `4`, `5`, `6`) %>%
    rowwise() %>%
    mutate(dif21 = `2` - `1`,
           dif32 = `3` - `2`,
           dif43 = `4` - `3`,
           dif54 = `5` - `4`,
           dif65 = `6` - `5`) %>%
    ungroup() %>%
    dplyr::select(durID, Genus, quadsz, dif21:dif65) %>%
    pivot_longer(dif21:dif65,
                 names_to = "comparison",
                 values_to = variable_name) %>%
    mutate(comparisonID = case_when(comparison == "dif21" ~ 2,
                                    comparison == 'dif32' ~ 3,
                                    comparison == 'dif43' ~ 4,
                                    comparison == 'dif54' ~ 5,
                                    comparison == 'dif65' ~ 6)) 
  
  return(df)
  
  
}

quad_vec <- 1:5

median_list <- lapply(quad_vec, 
                      delta_fun, 
                      variable = 'median',
                      variable_name = 'delta_median')

ci_list <- lapply(quad_vec, 
                  delta_fun, 
                  variable = 'CI_width',
                  variable_name = 'delta_CI')


median_df <- bind_rows(median_list)

ci_df <- bind_rows(ci_list)


delta_med_plot <- median_df %>%
  left_join(n_models, by = "Genus") %>%
  filter(n_models == 30) %>%
  mutate(comparisonID = as.factor(comparisonID),
         quadsz = as.factor(quadsz)) %>%
ggplot(aes(x = comparisonID, 
                 y = delta_median,
           fill = quadsz)) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 2) +
  geom_boxplot()+
  scale_fill_scico_d(palette = "turku",
                      labels = c("0.01", "0.1", "1", '5', '10'),
                      name = expression("Quadrat size (m"^2*")"))  +
  scale_x_discrete(labels = c("2-1", "3-2", "4-3", "5-4", "6-5")) +
  labs(x = "",
       y = "Change in median detection error\n(negative = decrease with additional year - positive = increase with additional year)")+
  theme(axis.text.x = element_blank(),
        axist.title.x = element_blank())
  
  
delta_ci_plot <- ci_df %>%
  left_join(n_models, by = "Genus") %>%
  filter(n_models == 30) %>%
  mutate(comparisonID = as.factor(comparisonID),
         quadsz = as.factor(quadsz)) %>%
  ggplot(aes(x = comparisonID, 
             y = delta_CI,
             fill = quadsz)) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 2) +
  geom_boxplot()+
  scale_fill_scico_d(palette = "turku",
                     labels = c("0.01", "0.1", "1", '5', '10'),
                     name = expression("Quadrat size (m"^2*")"))  +
  scale_x_discrete(labels = c("2-1", "3-2", "4-3", "5-4", "6-5")) +
  labs(x = expression("Year comparison (t - t"[-1]*")"),
       y = "Change in detection error credible interval\n(negative = narrower with additional year - positive = wider with additional year)") 

delta_med_plot / delta_ci_plot +
  plot_layout(guides = "collect") +
  plot_annotation(tag_level = "A")
  
  
ggsave(here("Pictures",
            'deltadetandci_sharedgenera_byyearquadsize.jpg'),
       height = 12,
       width = 6,
       units = "in",
       dpi = 600)


# Rarefaction -------------------------------------------------------------

rare_df <- freq_df %>%
  filter(nyears == 6)

inc_fun <- function(quadsize){
  
  df <- rare_df %>%
    filter(quadsz == {{quadsize}})
  
  quadcnt <- df %>%
    distinct(n_quads) %>%
    as_vector()
  
  df2 <- df %>%
    dplyr::select(Genus_Frequency) %>%
    as_vector()
  
  df3 <- c(quadcnt, df2)
  
  return(df3)
  
  
}

inc_list <- lapply(c(1:5), inc_fun)


t <- seq(1, 2000, by = 10)

out.inc <- iNEXT(inc_list, q=0, datatype = "incidence_freq", size = t)

ggiNEXT(out.inc, type=1, color.var = "Assemblage") + 
  theme_bw(base_size = 18) + 
  theme(legend.position="none") 

inc_1 <- out.inc$iNextEst
inc_df <- inc_1$size_based

inc_obs <- inc_df %>%
  filter(Method == "Observed")

yr_sz_qd_range <- freq_df %>%
  distinct(n_quads, nyears, quadsz) %>%
  mutate(quadsz = as.numeric(quadsz)) %>%
  group_by(nyears) %>%
  reframe(mean_quads = mean(n_quads),
          sd_quads = sd(n_quads),
          total = n(),
          se_quads = sd_quads/sqrt(total)) %>%
  ungroup()

ggplot() +
  geom_segment(data = yr_sz_qd_range, aes(x = mean_quads, y = 1, yend = 220), 
               linetype = 2,,
               linewidth = 1,
               color = "lightgrey") +
  geom_rect(data = yr_sz_qd_range, aes(xmin = mean_quads - se_quads, xmax = mean_quads+se_quads, ymin = 1, ymax = 220), 
            fill = "lightgrey", 
            alpha = 0.2) +
  geom_text(data = yr_sz_qd_range, aes(x = mean_quads, y = 227, label = nyears),
            color = "grey60") +
  geom_hline(yintercept = 334, linetype = 2, linewidth = 1) +
  #geom_hline(yintercept = 239, linetype = 2, linewidth = 1) +
  geom_line(data = inc_df, aes(x = t, y = qD, color = Assemblage, linetype = Method),
            linewidth = 1) +
  geom_ribbon(data = inc_df, aes(x = t, ymin = qD.LCL, ymax = qD.UCL, fill = Assemblage),
              alpha = 0.2) +
  geom_point(data = inc_obs, aes(x = t, y = qD, color = Assemblage), size = 4) +
  scale_linetype_manual(values = c("dashed", "solid", "solid")) +
  scale_fill_scico_d(palette = "turku",
                     labels = c("0.01", "0.1", "1", '5', '10'),
                     name = expression("Quadrat size (m"^2*")"))  +
  scale_color_scico_d(palette = "turku",
                     labels = c("0.01", "0.1", "1", '5', '10'),
                     name = expression("Quadrat size (m"^2*")"))  +
  guides(linetype = "none") +
  labs(x = "Number of quadrats in repeat sampling",
       y = "Number of genera observed")

ggsave(here('Pictures',
            "rarefaction_byquadsz.jpg"),
       height = 5, 
       width = 7, 
       units = "in",
       dpi = 600)




