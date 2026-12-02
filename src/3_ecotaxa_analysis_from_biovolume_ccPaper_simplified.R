library(tidyverse)

dir.create('../results', recursive = TRUE, showWarnings = FALSE)

## GOALS
# PCoA with all stations and with just stations in the box, colored by ice coverage
# Diversity metrics by environmental variables - there is a test to determine if a species is significantly related to a variable

### NOTE
## Filtering step in 'ecotaxa_all' removes everything that is not a phytoplankton (supergroup Harosa, orphans, or unidentified cells)

#### Read in STACANI and Other Metadata ####
iceObserved <- read_csv('../data/bridge_cam_ice_labels_updated072425.csv')%>%
  mutate(station = STNNBR, ice_class = BRIDGE_CAM_ICE_OBS)%>%
  select(station, ice_class)%>%
  mutate(ice_class = ifelse(station == 29, 'miz', ice_class))

ctd_bottle_file <- read_csv('../data/final_qc_bottle_file_cleanFlags.csv')

stacani_ctd <- read_csv('../data/stacani.csv')%>%
  mutate(station = sta,
         cast = ca,
         bottle_num = ni,
         sample_id = samp,
         .keep = 'unused')%>%
  left_join(iceObserved)%>%
  left_join(ctd_bottle_file)%>%
  mutate(depth = pressure_dbar)

stacani_iceCore <- read_csv('../data/PlanktoScope Log Sheet - Source Samples-2.csv')%>%
  mutate(sample_id = `(CTD/Ice/Experiment)\nArrigo Number`,
         station_chr = `Station ID (or Local Sampling Timestamp)`,
         cast = `(CTD/Net)\nCast Number`,
         station_numeric = ifelse(str_detect(station_chr, '^S') == T, 
                                  as.numeric(str_extract(station_chr, '(?<=S)\\d{3}')),
                                  NA),
         notes = `Sample collection notes`)%>%
  filter(`Sample Type` == 'Ice Core')%>%
  mutate(sample_id = as.numeric(sample_id),
         station = station_numeric)%>%
  select(sample_id, station, notes)

#### Read in Ecotaxa Data (processed already by read_in_and_compute_biovolume.R) ####
ecotaxa_ctd <- read.csv('../results/ctd_ecotaxa_export_with_biovolume_threshold97_method.csv')%>%
  left_join(stacani_ctd)%>%
  mutate(sample_id = as.character(sample_id),
         sample_type = 'ctd',
         unique_id = paste('ctdCast', cast, 'station', station, 'depth', depth, 'sample', sample_id, sep = '_'))%>%
  select(-cast, -depth)

ecotaxa_iceCore <- read.csv('../results/iceCore_ecotaxa_export_with_biovolume_threshold97_method.csv')%>%
  left_join(stacani_iceCore)%>%
  mutate(sample_id = as.character(sample_id),
         ice_class = 'ice',
         sample_type = 'ice_core',
         unique_id = paste('ice_core_station', station, 'sample', sample_id, sep='_'))%>%
  select(-notes)

#### Split Hierarchical Classification Column into Taxonomic Levels ####
ecotaxa_all <- bind_rows(ecotaxa_ctd, ecotaxa_iceCore)%>%
  mutate(
    object_annotation_hierarchy = case_when(
      ## Phaeocystis Issue - No longer needed in new taxonomy
      ## The new structure already has proper levels for Phaeocystis
      
      ## Large Diatom Group Fixes ##
      ## diatom long+chained becomes Unclassified Diatom Chain
      object_annotation_hierarchy == "Biota>diatom long+chained" ~
        "Biota>Chromista>Heterokontophyta>Bacillariophytina>Unclassified Diatom Chain>Unclassified Diatom Chain>Unclassified Diatom Chain>Unclassified Diatom Chain>Unclassified Diatom Chain>Unclassified Diatom Chain",
      ## pennate diatom becomes Unclassified Diatom Pennate
      object_annotation_hierarchy == "Biota>pennate diatom" ~
        "Biota>Chromista>Heterokontophyta>Bacillariophytina>Unclassified Diatom Pennate>Unclassified Diatom Pennate>Unclassified Diatom Pennate>Unclassified Diatom Pennate>Unclassified Diatom Pennate>Unclassified Diatom Pennate",
      
      ## Diatom Temp Group Fixes ##
      ## Single Pennate temp categories (1-5) become Unclassified Diatom Pennate Single
      str_detect(object_annotation_hierarchy, "Biota>Chromista>Bacillariophyta>pennate>pennate [1-5] temp") ~
        "Biota>Chromista>Heterokontophyta>Bacillariophytina>Unclassified Diatom Pennate Single>Unclassified Diatom Pennate Single>Unclassified Diatom Pennate Single>Unclassified Diatom Pennate Single>Unclassified Diatom Pennate Single>Unclassified Diatom Pennate Single",
      ## Pennate Chain temp categories (6-9) become Unclassified Diatom Pennate Chain
      str_detect(object_annotation_hierarchy, "Biota>Chromista>Bacillariophyta>pennate>pennate [6-9] temp") ~
        "Biota>Chromista>Heterokontophyta>Bacillariophytina>Unclassified Diatom Pennate Chain>Unclassified Diatom Pennate Chain>Unclassified Diatom Pennate Chain>Unclassified Diatom Pennate Chain>Unclassified Diatom Pennate Chain>Unclassified Diatom Pennate Chain",
      ## Centric Chain temp categories (1-2) become Unclassified Diatom Centric Chain
      str_detect(object_annotation_hierarchy, "Biota>Chromista>Bacillariophyta>centric>centric [1-2] temp") ~
        "Biota>Chromista>Heterokontophyta>Bacillariophytina>Unclassified Diatom Centric Chain>Unclassified Diatom Centric Chain>Unclassified Diatom Centric Chain>Unclassified Diatom Centric Chain>Unclassified Diatom Centric Chain>Unclassified Diatom Centric Chain",
      
      ## Dinoflagellates and Ciliates
      # ## Dinoflagellates without full classification become Unclassified Dinoflagellate
      # object_annotation_hierarchy == "Biota>Chromista>Harosa>Alveolata>Myzozoa>Dinozoa>Dinoflagellata>Dinophyceae" ~
      #   "Biota>Chromista>Harosa>Alveolata>Myzozoa>Dinophyceae>Unclassified Dinoflagellate>Unclassified Dinoflagellate>Unclassified Dinoflagellate>Unclassified Dinoflagellate",
      
      ## Unclassified Dinoflagellates were confirmed genus Alexandrium by IFCB analysis of Fachon et al 
      object_annotation_hierarchy == "Biota>Chromista>Harosa>Alveolata>Myzozoa>Dinozoa>Dinoflagellata>Dinophyceae" ~
        "Biota>Chromista>Harosa>Alveolata>Myzozoa>Dinophyceae>Gonyaulacales>Ostreopsidaceae>Alexandrium>Alexandrium",
      
      ## ciliate other becomes Unclassified Ciliate 
      object_annotation_hierarchy == "Biota>Chromista>Harosa>Alveolata>Ciliophora>ciliate-other" ~
        "Biota>Chromista>Harosa>Alveolata>Ciliophora>Unclassified Ciliate>Unclassified Ciliate>Unclassified Ciliate>Unclassified Ciliate>Unclassified Ciliate",
      ## Ecotaxa taxonomy update added additional classification level to Ceratium, removing subfamily to correctly align genus information
      object_annotation_hierarchy == "Biota>Chromista>Harosa>Alveolata>Myzozoa>Dinozoa>Dinoflagellata>Dinophyceae>Peridiniphycidae>Gonyaulacales>Ceratiaceae>Ceratium" ~
        "Biota>Chromista>Harosa>Alveolata>Myzozoa>Dinozoa>Dinoflagellata>Dinophyceae>Peridiniphycidae>Ceratiaceae>Ceratium",
      
      
      ## General Unclassified ##
      object_annotation_hierarchy == "Biota>unidentified cells" ~
        "Biota>Unidentified Cell>Unidentified Cell>Unidentified Cell>Unidentified Cell>Unidentified Cell>Unidentified Cell>Unidentified Cell>Unidentified Cell>Unidentified Cell",
      
      ## Not Living ##
      ## Label Detritus at all levels
      object_annotation_hierarchy == "not-living>detritus>transparent" ~
        "not living>Detritus>Detritus>Detritus>Detritus>Detritus>Detritus>Detritus>Detritus>Detritus",
      
      TRUE ~ object_annotation_hierarchy  # keep all other values unchanged
    )
  )%>%
  separate(
    col = object_annotation_hierarchy,
    into = c('biota', "kingdom", "subkingdom", "phylum", 
             "subphylum", "class", "subclass", "order", "family", 'genus', 'species', 'additional_specificity'),
    sep = ">",
    fill = "right",
    remove = FALSE
  )%>%
  ## Replace NA with 'Unclassified'
  mutate(
    across(biota:species, ~ replace_na(.x, "Unclassified")),
  )%>%
  ## Get rid of transparent objects and bubbles
  filter(!str_detect(object_annotation_category, 'transparent|bubble'))%>%
  ## Keep only the phytoplankton 
  ## In new taxonomy: Chromista kingdom contains phytoplankton, also keep Unidentified cells
  filter(kingdom %in% c('Chromista', 'Unidentified Cell') | 
           str_detect(object_annotation_hierarchy, 'unidentified cells'),
         object_annotation_category != 'ciliate-other')%>%
  ## make sample type an ordered factor
  mutate(sample_type = factor(sample_type,
                              levels = c("ice_core",
                                         'ctd'),
                              ordered = TRUE))



#### Pull Environmental Data for every Sample_id - this could be written to csv and used for pcoa analysis
env_data <- ecotaxa_all %>%
  select(sample_id, station,
         line, section, ice_class,
         bottle_number, section_id,
         depth_of_water_col, lat, lon, date, time,
         pressure_dbar, temp,
         fluor_ug_l, xmiss_percent,
         par_uein_m2_s, par_mast_uein_m2_s,
         chla_ug_l, chla_sd_ug_l, chla_cv_percent,
         phaeo_ug_l, phaeo_sd_ug_l, phaeo_cv_percent,
         nutrient_number,
         phosphate_umol, silicate_umol,
         nitrate_umol, nitrite_umol, nh4_umol, din_umol,
         sal_psu, oxy_ml_l, sample_type)%>%
  unique()

#### Loop Through Taxonomic Levels Computing Relative Abundance at Each Level ####

# Define the levels
# tax_levels <- c('liveCell', "domain", "supergroup", "phylum_group", "phylum", 
#                 "clade", "subphylum", "class", "genus", 'species', 'additional_specificity')

tax_levels <- c('biota', "kingdom", "subkingdom", "phylum", 
                "subphylum", "class", "subclass", "order", "family", 'genus', 'species')

# Loop over levels and bind results
relAbundance <- purrr::map_dfr(
  tax_levels,
  ~ ecotaxa_all %>%
    ## group by ice_class, sample type, and taxonomic grouping
    group_by(ice_class, sample_type, !!sym(.x)) %>%
    ## summarize 
    summarize(category_bv = sum(biovolume_mL_L),
              category_count = n(), .groups = "drop_last") %>%
    mutate(
      total_bv = sum(category_bv),
      total_count = sum(category_count),
      relative_bv = category_bv / total_bv,
      percent_objects = category_count / total_count,
      tax_level = .x,
      tax_name = !!sym(.x)
    ) %>%
    ungroup()
)


#### Relative Abundance at the Sample Level ####
relAbundance_inSample <- purrr::map_dfr(
  tax_levels,
  ~ ecotaxa_all %>%
    group_by(ice_class, sample_type, sample_id, unique_id, !!sym(.x)) %>%
    ## summarize 
    summarize(category_bv = sum(biovolume_mL_L),
              category_count = n(), .groups = "drop_last") %>%
    mutate(
      total_bv = sum(category_bv),
      total_bv_noDetritus = sum(if_else(
        !str_detect(!!sym(.x), "Detritus|not living"),
        category_bv,
        0
      )),
      total_count = sum(category_count),
      total_count_noDetritus = sum(if_else(
        !str_detect(!!sym(.x), "Detritus|not living"),
        category_count,
        0
      )),
      relative_bv = category_bv / total_bv,
      relative_bv_noDetritus = if_else(
        !str_detect(!!sym(.x), "Detritus|not living"),
        category_bv / total_bv_noDetritus,
        NA_real_
      ),
      percent_objects = category_count / total_count,
      percent_objects_noDetritus = if_else(
        !str_detect(!!sym(.x), "Detritus|not living"),
        category_count / total_count_noDetritus,
        NA_real_
      ),
      tax_level = .x,
      tax_name = !!sym(.x)
    ) %>%
    ungroup()
)

genus_relAbundance_inSample <- relAbundance_inSample %>%
  filter(tax_level == 'genus')%>%
  # Recompute totals if you want the pooled "Other" to include all low-abundance taxa
  group_by(sample_id, unique_id, ice_class, sample_type, tax_name) %>%
  summarize(category_bv = sum(category_bv, na.rm = TRUE),
            relative_bv = sum(relative_bv, na.rm = TRUE),
            relative_bv_noDetritus = sum(relative_bv_noDetritus, na.rm = T),
            .groups = "drop")%>%
  mutate(
    ice_facet = case_when(
      ice_class == 'ice' ~ 'Consolidated Ice',
      ice_class == 'miz' ~ 'Marginal Ice Zone',
      ice_class == 'ow' ~ 'Open Water'),
    depth_facet = fct_recode(sample_type,
                             "Ice Core" = "ice_core",
                             'Water Column' = 'ctd'),
    station = as.numeric(str_extract(unique_id, '(?<=station_)\\d+(?=_)')))%>%
  arrange(station)

#### Prep data for PCoA ####

## beginning from relative abundance at sample level, genus level classification ##
streamlined_for_pcoa <- relAbundance_inSample %>% filter(tax_level == 'genus')%>%
    mutate(station = as.numeric(str_extract(unique_id, '(?<=station_)\\d+')),
           count = category_count,
           relative_count = percent_objects,
           relative_count_noDetritus = percent_objects_noDetritus,
           absolute_bv = category_bv)%>%
  select(unique_id, sample_id, station, ice_class, sample_type,
         tax_level, tax_name,
         count, relative_count, relative_count_noDetritus,
         absolute_bv, relative_bv, relative_bv_noDetritus)%>%
  group_by(unique_id, sample_id)%>%
  mutate(total_objects_in_sample = sum(count, na.rm = T),
         low_count_flag = ifelse(total_objects_in_sample < 50, T, F))%>%
  ungroup(.)

write.csv(streamlined_for_pcoa, '../results/ecotaxa_streamlined_for_pcoa.csv', row.names = F)

