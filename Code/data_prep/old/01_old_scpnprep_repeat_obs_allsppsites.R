# Load packages -----------------------------------------------------------

# Load packages, here and tidyverse for coding ease, 
package.list <- c("here", "tidyverse") 

## Installing them if they aren't already on the computer
new.packages <- package.list[!(package.list %in% installed.packages()[,"Package"])]
if(length(new.packages)) install.packages(new.packages)

## And loading them
for(i in package.list){library(i, character.only = T)}

theme_set(theme_bw())


# Load data ---------------------------------------------------------------

data <- read_csv(here('SCPN_Data',
                      'all_species',
                      'NPS_07162025_all.csv'))

path <- read_csv(here('SCPN_Data',
                      'all_species',
                      'FULLscpn_unique_sp.csv')) %>%
  dplyr::select(CurrentSpecies, Pathway)

path2 <- read_csv(here("SCPN_Data",
                       "grasses_forbs",
                       "allscpnrepspecies_unique.csv")) %>%
  dplyr::select(CurrentSpecies,Pathway)

path3 <- read_delim(here('TRY_Data',
                         '52953.txt')) 

path3 <- read.delim(here('TRY_Data',
                         '52953.txt'))

path3 <- path3 %>%
  filter(str_detect(OriglName, "C3|C4|CAM|Photo"))

path4 <- path3 %>%
  dplyr::select(AccSpeciesName,
                OrigValueStr) %>%
  filter(str_detect(OrigValueStr, "C3|C4|CAM"))


# Clean up photosynthesis data from TRY -----------------------------------

path5 <- path4 %>%
  filter(OrigValueStr %in% c("C3", "C4", "CAM", "C3.")) %>%
  mutate(OrigValueStr = case_when(OrigValueStr == "C3." ~ "C3",
                                  TRUE ~ OrigValueStr))

#these are the species from TRY with a definite photosynthetic
#pathway assigned - all others are a freaking mystery!
path6 <- path5 %>%
  distinct(AccSpeciesName, OrigValueStr) %>%
  group_by(AccSpeciesName) %>%
  mutate(total = n()) %>%
  filter(total == 1) %>%
  ungroup() %>%
  dplyr::select(-total)

# Datasets needed: --------------------------------------------------------

#All unique species in the dataset - maybe with indication of which sites they've
##been observed at

#688 species and to genera morphospecies
all_msp <- data  %>%
  distinct(CurrentSpecies) %>%
  filter(!str_detect(CurrentSpecies, "UNK1|unk1|UNK2|unk2|WUPA|WACA|PETR|PEFO|10052|MEVE|_|GLCA|UNK|GRCA|0712|Unk05|CHCU|_ANN|unk|Unk|BAND|-")) 

saveRDS(all_msp, here("Cleaned_Data",
                      "full_SCPN_morphospecies_list.RDS"))

#589 total species 
all_sp <- all_msp %>%
  filter(!str_detect(CurrentSpecies, "spp.")) 

#334 total genera with 1-19 species each
all_gen <- all_msp %>%
  separate(CurrentSpecies,
           into = c("Genus", "species"),
           sep = " ",
           remove = F) %>%
  group_by(Genus) %>%
  tally()

# Plot-year combos with repeat measurements -------------------------------

#All repeat observations linked to each other - and zero filled any species that 
## were observed in one observation and not another

rep_plots <- data %>%
  filter(Repeated == 1) %>%
  distinct(TransectQuadratID, Park, EcoSite, Plot, 
           Transect, Quadrat, EventYear, Obs_type) %>%
  unite("Transect_Year",
        c("TransectQuadratID", "EventYear"),
        sep = "_",
        remove = F) 

#764 repeated qaud-years
rep_plots %>%
  distinct(Transect_Year) %>%
  tally()

rep_plots %>%
  distinct(EcoSite)

# Filter dataset to repeat plot observations ------------------------------

dat2 <- data  %>%
  unite("Transect_Year",
        c("TransectQuadratID", "EventYear"),
        sep = "_",
        remove = F) %>%
  filter(Transect_Year %in% rep_plots$Transect_Year)

dat3 <- dat2 %>%
  dplyr::select(-Repeated) %>%
  pivot_wider(names_from = Obs_type,
              values_from = NestedQuadratSizeClass) %>%
  replace_na(list(Repeat = 0, Regular = 0)) %>%
  filter(!(Regular == 0 & Repeat == 0)) %>%
  filter(!str_detect(CurrentSpecies, "UNK1|unk1|UNK2|unk2|WUPA|WACA|PETR|PEFO|10052|MEVE|_|GLCA|UNK|GRCA|0712|Unk05|CHCU|_ANN|unk|Unk|BAND|-"))

#436 species and genera morphospecies with a repeat observation (of 688)
rep_msp <- dat3 %>%
  distinct(CurrentSpecies)

dat4 <- dat3 %>%
  #filter(!str_detect(CurrentSpecies, "spp.")) %>%
  group_by(CurrentSpecies) %>%
  fill(Lifeform, .direction = "updown") %>%
  fill(Duration, .direction = "updown") %>%
  ungroup() %>%
  mutate(Lifeform = case_when(CurrentSpecies == "Allionia incarnata" ~ "forb",
                              TRUE ~ Lifeform),
         Duration = case_when(CurrentSpecies == "Allionia incarnata" ~ "perennial",
                              CurrentSpecies == "Heliotropium convolvulaceum" ~ "annual",
                              TRUE ~ Duration))

#379 of 589 species with a repeat observation
rep_sp <- dat4 %>%
  distinct(CurrentSpecies) 

#239 genera represnted with 1-15 species per genera
rep_gen <- rep_msp%>%
  separate(CurrentSpecies,
           into = c("Genus", "species"),
           sep = " ",
           remove = F) %>%
  group_by(Genus) %>%
  tally()


# Summaries of number of species in dataset -------------------------------

dat4 %>%
  distinct(CurrentSpecies, Lifeform) %>%
  group_by(Lifeform) %>%
  tally()

# Lifeform      n
# <chr>     <int>
# cactus        4
# fern          1
# forb        267
# graminoid    53
# shrub        52
# succulent     2

dat4 %>%
  distinct(CurrentSpecies, Duration) %>%
  group_by(Duration) %>%
  tally()

# Duration      n
# <chr>     <int>
# annual      109
# biennial     18
# perennial   252


# Pathways ----------------------------------------------------------------

rep_sp_path <- rep_msp %>%
  left_join(path2, by = "CurrentSpecies") %>%
  left_join(path6, by = c("CurrentSpecies" = "AccSpeciesName")) %>%
  mutate(Pathway = case_when(is.na(Pathway) ~ OrigValueStr,
                             TRUE ~ Pathway)) %>%
  dplyr::select(-OrigValueStr)

#42% (158/379) missing pathways
rep_sp_path %>%
  filter(is.na(Pathway)) %>%
  tally()

path7 <- rep_sp_path %>%
  filter(is.na(Pathway)) %>%
  mutate(Pathway2 = case_when(#all other in genus on TRY C3
                             CurrentSpecies == "Achnatherum nelsonii" ~ "C3",
                             #one other spp in try and in rest of dataset c3
                             CurrentSpecies == "Agoseris aurantiaca" ~ "C3",
                             #all genus in TRY c3
                             CurrentSpecies == "Agrostis idahoensis" ~ "C3",
                             CurrentSpecies == "Agrostis spp." ~ "C3",
                             #all other in TRY and SCPN C4
                             CurrentSpecies == "Allionia spp." ~ "C4",
                             #all other genus in TRY C3
                             CurrentSpecies == "Allium cernuum" ~ "C3",
                             #all other definite alyssum genus in TRY are c3
                             CurrentSpecies == "Alyssum desertorum" ~ "C3",
                             #all genus in TRY c3
                             CurrentSpecies == "Antennaria marginata" ~ "C3",
                             CurrentSpecies == "Antennaria spp." ~ "C3",
                             #all genus in TRY C3
                             CurrentSpecies == "Arabis spp." ~ "C3",
                             #from AI - but this is a hemiparasitic plant 
                             #where vegetation is mostly reproductive vs.
                             #photosynthetic, so not really sure what to make of that...
                             #CurrentSpecies == "Arceuthobium divaricatum" ~ "C3",
                             #another subspecies in TRY c3
                             CurrentSpecies == "Arenaria lanuginosa" ~ "C3",
                             #all genus in TRY c4
                             CurrentSpecies == "Aristida havardii" ~ "C4",
                             #all genus in TRY c3
                             CurrentSpecies == "Artemisia bigelovii" ~ "C3",
                             CurrentSpecies == "Artemisia dracunculus" ~ "C3",
                             CurrentSpecies == "Artemisia filifolia" ~ "C3",
                             CurrentSpecies == "Artemisia franserioides" ~ "C3",
                             #all genus in TRY C3
                             CurrentSpecies == "Astragalus calycosus" ~ "C3",
                             CurrentSpecies == "Astragalus newberryi" ~ "C3",
                             CurrentSpecies == "Astragalus nuttallianus" ~ "C3",
                             CurrentSpecies == "Astragalus oophorus" ~ "C3",
                             CurrentSpecies == "Astragalus schmolliae" ~ "C3",
                             CurrentSpecies == "Astragalus tephrodes" ~ "C3",
                             CurrentSpecies == "Astragalus wingatanus" ~ "C3",
                             #from literature:
                             CurrentSpecies == "Atriplex canescens" ~ "C4",
                             #one other genus in TRY C3
                             CurrentSpecies == "Balsamorhiza sagittata" ~ "C3",
                             #all genus in TRY C3
                             CurrentSpecies == "Berberis repens" ~ "C3",
                             #one other genus in TRY C3
                             CurrentSpecies == "Boechera spp." ~ "C3",
                             #all genus in TRY are c3
                             CurrentSpecies == "Carex spp." ~ "C3",
                             #all in TRY and other SCPN plants C3
                             CurrentSpecies == "Castilleja miniata" ~ "C3",
                             CurrentSpecies == "Castilleja spp." ~ "C3",
                             #all in SCPN C3
                             CurrentSpecies == "Chaenactis douglasii" ~ "C3",
                             #result from AI
                             #CurrentSpecies == "Chamaebatiaria millefolium" ~ "C3",
                             #based on literature
                             CurrentSpecies == "Chamerion angustifolium" ~ "C3",
                             #from literature
                             CurrentSpecies == "Chrysothamnus depressus" ~ "C3",
                             CurrentSpecies == "Chrysothamnus greenei" ~ "C3",
                             CurrentSpecies == "Chrysothamnus stylosus" ~ "C3",
                             #all genus in TRY c3
                             CurrentSpecies == "Cirsium parryi" ~ "C3",
                             CurrentSpecies == "Cirsium spp." ~ "C3",
                             #all genus in TRY c3
                             CurrentSpecies == "Clematis columbiana" ~ "C3",
                             #from AI
                             #CurrentSpecies == "Collinsia parviflora" ~ "C3",
                             #another species in genus C3 from SCPN
                             CurrentSpecies == "Cordylanthus parviflorus" ~ "C3",
                             CurrentSpecies == "Cordylanthus spp." ~ "C3",
                             #all other in genus in TRY and SCPN C3
                             CurrentSpecies == "Cryptantha bakeri" ~ "C3",
                             CurrentSpecies == "Cryptantha setosissima" ~ "C3",
                             #all other in TRY CAM
                             CurrentSpecies == "Cylindropuntia whipplei" ~ "CAM",
                             #all other in SCPN AND TRY C3
                             CurrentSpecies == "Dalea formosa" ~ "C3",
                             #all other in genus in TRY are c3
                             CurrentSpecies == "Danthonia parryi" ~ "C3",
                             #all genus in TRY c3
                             CurrentSpecies == "Descurainia spp." ~ "C3",
                             #all in genera on TRY CAM
                             CurrentSpecies == "Echinocereus spp." ~ "CAM",
                             CurrentSpecies == "Echinocereus triglochidiatus" ~ "CAM",
                             #all genus in TRY c3
                             CurrentSpecies == "Elymus trachycaulus" ~ "C3",
                             #all genus in TRY C3
                             CurrentSpecies == "Ephedra cutleri" ~ "C3",
                             CurrentSpecies == "phedra torreyana" ~ "C3",
                             CurrentSpecies == "Ephedra torreyana" ~ "C3",
                             #all in TRY and SCPN C3
                             CurrentSpecies == "Eriogonum abertianum" ~ "C3",
                             CurrentSpecies == "Eriogonum corymbosum" ~ "C3",
                             CurrentSpecies == "Eriogonum leptocladon" ~ "C3",
                             CurrentSpecies == "Eriogonum microthecum" ~ "C3",
                             CurrentSpecies == "Eriogonum polycladon" ~ "C3",
                             CurrentSpecies == "Eriogonum umbellatum" ~ "C3",
                             #from the internet - they're cacti
                             CurrentSpecies == "Escobaria spp." ~ "CAM",
                             CurrentSpecies == "Escobaria vivipara" ~ "CAM",
                             #from https://doi.org/10.1111/evo.12534
                             CurrentSpecies == "Euphorbia exstipulata" ~ "C4",
                             #from AI
                             #CurrentSpecies == "Fendlera rupicola" ~ "C3",
                             #all genus in TRY c3
                             CurrentSpecies == "Festuca sororia" ~ "C3",
                             CurrentSpecies == "Festuca thurberi" ~ "C3",
                             #from AI
                             #CurrentSpecies == "Gayophytum diffusum" ~ "C3",
                             #from AI 
                             #CurrentSpecies == "Glandularia gooddingii" ~ "C3",
                             #one other plant in Genus on TRY c3
                             CurrentSpecies == "Goodyera oblongifolia" ~ "C3",
                             #one other species in TRY C3
                             CurrentSpecies == "Hedeoma drummondii" ~ "C3",
                             CurrentSpecies == "Hedeoma nana" ~ "C3",
                             #an intermediate spp.
                             #https://doi.org/10.1111/j.1365-3040.2011.02367.x
                             CurrentSpecies == "Heliotropium convolvulaceum" ~ "C3-C4",
                             #AI
                            #CurrentSpecies == "Hesperidanthus linearifolius" ~ "C3",
                             #two other species in SCPN/TRY C3
                             CurrentSpecies == "Hoffmannseggia drepanocarpa" ~ "C3",
                             #all but one of 16 spp in TRY C3
                             CurrentSpecies == "Hordeum spp." ~ "C3",
                             #all other spp in SCPN/TRY C3
                             CurrentSpecies == "Hymenoxys bigelovii" ~ "C3",
                             #all in TRY C3
                             CurrentSpecies == "Ipomoea costellata" ~ "C3",
                             #based on AI
                             #CurrentSpecies == "Jamesia americana" ~ "C3",
                             #all in TRY C3
                             CurrentSpecies == "Lappula spp." ~ "C3",
                             #all other genus in TRY C3
                             CurrentSpecies == "Lathyrus lanszwertii" ~ "C3",
                             #all in TRY C3
                             CurrentSpecies == "Lepidium spp." ~ "C3",
                             #one other spp in genus C3
                             CurrentSpecies == "Ligusticum porteri" ~ "C3",
                             #all genus in TRY C3
                             CurrentSpecies == "Linum neomexicanum" ~ "C3",
                             CurrentSpecies == "Linum puberulum" ~ "C3",
                             #two spp on TRY C3
                             CurrentSpecies == "Lomatium spp." ~ "C3",
                             #all spp in genus on TRY C3
                             CurrentSpecies == "Lotus utahensis" ~ "C3",
                             CurrentSpecies == "Lotus wrightii" ~ "C3",
                             #all in genus on TRY C3
                             CurrentSpecies == "Lycium pallidum" ~ "C3",
                             #AI
                             #CurrentSpecies == "Machaeranthera tanacetifolia" ~ "C3",
                             #AI
                             #CurrentSpecies == "Melampodium leucanthum" ~ "C3",
                             #all genus in TRY c3
                             CurrentSpecies == "Mertensia lanceolata" ~ "C3",
                             #all in genera on TRY/SCPN C3
                             CurrentSpecies == "Mirabilis multiflora" ~ "C3",
                             #all genera in TRY C4
                             CurrentSpecies == "Muhlenbergia alopecuroides" ~ "C4",
                             CurrentSpecies == "Muhlenbergia brevis" ~ "C4",
                             CurrentSpecies == "Muhlenbergia porteri" ~ "C4",
                             CurrentSpecies == "Muhlenbergia tricholepis" ~ "C4",
                             #all genera in TRY C3
                             CurrentSpecies == "Noccaea fendleri" ~ "C3",
                             #from literature
                             CurrentSpecies == "Opuntia spp." ~ "CAM",
                             #based on where it is found (cool high elevation)
                             CurrentSpecies == "Oreochrysum parryi" ~ "C3",
                             #one spp on TRY C3
                             CurrentSpecies == "Orthocarpus purpureoalbus" ~ "C3",
                             #all species in family Apiaecea are C3
                             CurrentSpecies == "Osmorhiza depauperata" ~ "C3",
                             #all genus on TRY c3
                             CurrentSpecies == "Oxalis violacea" ~ "C3",
                             #all genus in TRY c3
                             CurrentSpecies == "Packera fendleri" ~ "C3",
                             CurrentSpecies == "Packera neomexicana" ~ "C3",
                             CurrentSpecies == "Packera spp." ~ "C3",
                             CurrentSpecies == "Packera werneriifolia" ~ "C3",
                             #"cool-season" in the literature so setting to c3:
                             CurrentSpecies == "Paxistima myrsinites" ~ "C3",
                             #from a dissertation I found
                             CurrentSpecies == "Pennellia longifolia" ~ "C3",
                             #all in TRY/SCPN C3
                             CurrentSpecies == "Penstemon ambiguus" ~ "C3",
                             CurrentSpecies == "Penstemon caespitosus" ~ "C3",
                             #AI
                             #CurrentSpecies == "Petradoria pumila" ~ "C3",
                             #all inTRY/SCPN C3
                             CurrentSpecies == "Phacelia heterophylla" ~ "C3",
                             #both in TRY
                             CurrentSpecies == "Phaseolus spp." ~ NA_character_,
                             #all TRY C3
                             CurrentSpecies == "Phlox austromontana" ~ "C3",
                             #all C3 in TRY
                             CurrentSpecies == "Physalis hederifolia" ~ "C3",
                             CurrentSpecies == "Physalis spp." ~ "C3",
                             #multiple in TRY/SCPN C3
                             CurrentSpecies == "Physaria acutifolia" ~ "C3",
                             CurrentSpecies == "Physaria fendleri" ~ "C3",
                             CurrentSpecies == "Physaria newberryi" ~ "C3",
                             CurrentSpecies == "Physaria rectipes" ~ "C3",
                             #all genus on TRY C3
                             CurrentSpecies == "Physocarpus monogynus" ~ "C3",
                             #one spp in TRY C3
                             CurrentSpecies == "Piptatherum micranthum" ~ "C3",
                             #AI
                             #CurrentSpecies == "Polanisia dodecandra" ~ "C3",
                             #all C3 in TRY
                             CurrentSpecies == "Polygonum spp." ~ "C3",
                             #all genus in TRY c3
                             CurrentSpecies == "Potentilla pulcherrima" ~ "C3",
                             #similar genus Cymopterus all C3
                             CurrentSpecies == 'Pseudocymopterus montanus' ~ "C3",
                             #AI
                             #CurrentSpecies == "Pseudostellaria jamesiana" ~ "C3",
                             #one in SCPN C3
                             CurrentSpecies == "Psoralidium tenuiflorum" ~ "C3",
                             #AI
                             #CurrentSpecies == "Psorothamnus fremontii" ~ "C3",
                             #all in TRY C3
                             CurrentSpecies == "Pyrola picta" ~ "C3",
                             #all in TRY C3
                             CurrentSpecies == "Quercus spp." ~ "C3",
                             #all genus in TRY c3
                             CurrentSpecies == "Ribes montigenum" ~ "C3",
                             CurrentSpecies == "Ribes inerme" ~ "C3",
                             CurrentSpecies == "Ribes wolfii" ~ "C3",
                             #cacti
                             CurrentSpecies == "Sclerocactus spp." ~ "CAM",
                             CurrentSpecies == "Sclerocactus whipplei" ~ "CAM",
                             #all genus in TRY c3
                             CurrentSpecies == "Senecio wootonii" ~ "C3",
                             #all other genus in TRY C3
                             CurrentSpecies == "Silene scouleri" ~ "C3",
                             CurrentSpecies == "Silene spp." ~ "C3",
                             #all C3 on TRY
                             CurrentSpecies == "Solanum elaeagnifolium" ~ "C3", 
                             #all genus in TRY c3
                             CurrentSpecies == "Solidago spp." ~ "C3",
                             #AI
                             #CurrentSpecies == "Stenotus armerioides" ~ "C3",
                             #AI
                             #CurrentSpecies == "Streptanthus cordatus" ~ "C3",
                             #all C3 in TRY
                             CurrentSpecies == "Symphoricarpos rotundifolius" ~ "C3",
                             #jornada LTER plant list
                             CurrentSpecies == "Tetraclea coulteri" ~ "C3",
                             CurrentSpecies == "Tetraclea spp." ~ "C3",
                             #AI
                             #CurrentSpecies == "Tetraneuris acaulis" ~ "C3",
                             #CurrentSpecies == "Tetraneuris ivesiana" ~ "C3",
                             #one other spp in SCPN C3
                             CurrentSpecies == "Thelesperma filifolium" ~ "C3",
                             #AI
                             #CurrentSpecies == "Tiquilia nuttallii" ~ "C3",
                             #all in TRY C3
                             CurrentSpecies == "Tradescantia spp." ~ "C3",
                             #all in TRY C3
                             CurrentSpecies == "Trifolium gymnocarpon" ~ "C3",
                             #all genus in TRY c3
                             CurrentSpecies == "Trisetum montanum" ~ "C3",
                             CurrentSpecies == "Trisetum spp." ~ "C3",
                             #another subspecies in TRY c3
                             CurrentSpecies == "Verbascum thapsus" ~ "C3",
                             #all genus in TRY C3
                             CurrentSpecies == "Viola spp." ~ "C3",
                             #AI
                             #CurrentSpecies == "Yucca angustissima" ~ "C3",
                             #TRY/AI
                             CurrentSpecies == "Yucca baccata" ~ "CAM",
                             TRUE ~ NA_character_))

rep_sp_path <- rep_msp %>%
  left_join(path2, by = "CurrentSpecies") %>%
  left_join(path6, by = c("CurrentSpecies" = "AccSpeciesName")) %>%
  left_join(path7, by = c("CurrentSpecies", "Pathway")) %>%
  mutate(Pathway = case_when(is.na(Pathway) ~ OrigValueStr,
                             TRUE ~ Pathway)) %>%
  mutate(Pathway = case_when(is.na(Pathway) ~ Pathway2,
                             TRUE ~ Pathway)) %>%
  dplyr::select(-OrigValueStr)

#6% (21/379) missing pathways
rep_sp_path %>%
  filter(is.na(Pathway)) %>%
  tally()

# Remaining questions -----------------------------------------------------
#do we wnat to model different quadrat sizes across surveys? 
#we need ocular cover data here

# No repeat species -------------------------------------------------------

#A list of species that are at the site but never in repeat observation plots - 
## how many are we missing??
#which genera are we missing??
#95 genera observed that are missing
miss_gen <- all_gen %>%
  anti_join(rep_gen, by = "Genus")

#210 species that were observed that are missing
miss_sp <- all_sp %>%
  anti_join(rep_sp, by = "CurrentSpecies")


# Export dataset ----------------------------------------------------------


dat5 <- dat4 %>%
  left_join(path2, by = "CurrentSpecies") %>%
  left_join(path6, by = c("CurrentSpecies" = "AccSpeciesName")) %>%
  left_join(path7, by = c("CurrentSpecies", "Pathway")) %>%
  mutate(Pathway = case_when(is.na(Pathway) ~ OrigValueStr,
                             TRUE ~ Pathway)) %>%
  mutate(Pathway = case_when(is.na(Pathway) ~ Pathway2,
                             TRUE ~ Pathway)) %>%
  dplyr::select(-OrigValueStr, -Pathway2)

saveRDS(dat5, here("Cleaned_Data",
                   "all_scpn_repeat_observations.RDS"))






