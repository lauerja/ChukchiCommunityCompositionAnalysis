library(tidyverse)

dir.create('../results', recursive = TRUE, showWarnings = FALSE)

dilution_factors <- full_join(read_csv('../data/PlanktoScope Log Sheet - Source Samples-2.csv'), 
                              read_csv('../data/PlanktoScope Log Sheet - Sample Adjustments.csv'))%>%
  # modify dilution factor parts so that missing values = 1 (dilution factor for undiluted sample = 1)
  mutate(df_concentration = coalesce(as.numeric(`Concentration Adjustment Dilution Factor`), 1),
         df_filtration = coalesce(as.numeric(`Filtering Dilution Factor`), 1), 
         df_additional = coalesce(as.numeric(`Additional Dilution Factor`), 1))%>%
  select(`(CTD/Ice/Experiment)\nArrigo Number`,
         `tots-prakash Sample ID`,
         `(CTD/Ice)\nArrigo Bottle Name`,
         `Sample collection notes`,
         `Station ID`,
         `Required Concentration Adjustment`,
         `(Concentrating)\nFilter Mesh Size (um)`,
         df_concentration,
         df_filtration,
         df_additional,
         `Notes`
         )%>%
  unique()%>%
  mutate(sample_id = `(CTD/Ice/Experiment)\nArrigo Number`,
         prakash_sample_id = `tots-prakash Sample ID`,
         dilution_factor = df_concentration * df_filtration * df_additional,
         planktoscope_stationID = `Station ID`,
         planktoscope_bottle_name = `(CTD/Ice)\nArrigo Bottle Name`,
         planktoscope_collection_notes = `Sample collection notes`,
         required_concentration_adjustment = `Required Concentration Adjustment`,
         concentrating_filter_mesh_size = `(Concentrating)\nFilter Mesh Size (um)`,
         planktoscope_adjustment_notes = `Notes`,
         .keep = 'none'
         )%>%
  drop_na(dilution_factor)%>%
  # Correct Typo that resulted in duplicate Arrigo Number
  mutate(sample_id = ifelse(sample_id == '418' & planktoscope_bottle_name == "PlanktoScope Depth 2 (Surface)",
                            '419',
                            sample_id))%>%
  # 'adjusted-207' was rerun as 'adjusted-208' with different dilution factor
  # filter out 'adjusted-207' to prevent use of incorrect dilution factor
  filter(prakash_sample_id != 'adjusted-207',
         prakash_sample_id != 'adjusted-594') # sample swap - accidental rerun of earlier sample

write_csv(dilution_factors, '../results/planktoscope_dilution_factors.csv')
