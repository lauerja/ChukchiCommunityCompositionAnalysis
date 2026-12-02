library(tidyverse)
library(vegan)
library(multcompView)
library(rstatix)
library(patchwork)


set.seed(42)

depth_of_surface_subsurface_split <- 10 #m

low_count_cutoff <- 75 # objects/sample

samples_to_use <- 'all'
# samples_to_use <- 'noIceCore'

#### Create Directory ####
dir.create('../plots/environmental_boxplots', recursive = TRUE, showWarnings = FALSE)
dir.create('../plots/diversity_by_env', recursive = TRUE, showWarnings = FALSE)

#### Read in Taxonomic and Environmental Data ####
data <- read.csv('../results/ecotaxa_streamlined_for_pcoa.csv')%>%
  ungroup(.)%>%
  mutate(in_box = factor(station >= 9 & station <= 252,
                         levels = c(TRUE, FALSE),
                         labels = c("Inside Box", "Outside Box")),
         depth = as.numeric(ifelse(sample_type == 'ctd', str_extract(unique_id, '(?<=depth_)[^_]+'), NA)),
         sampling_depth = factor(
           case_when(
             depth <= depth_of_surface_subsurface_split ~ "Surface",
             depth > depth_of_surface_subsurface_split ~"Subsurface",
             TRUE ~ "Ice Core"),
           levels = c('Ice Core', 'Surface', 'Subsurface'),
           ordered = T),
         pcoa_group = paste(ice_class, sampling_depth, sep = '_'),
         low_count_flag = ifelse(total_objects_in_sample <= low_count_cutoff,
                                 T, F))%>%
  filter(low_count_flag ==F)%>%
  filter(station != 217) # Really wacky phaeocystis only station

if(samples_to_use == 'noIceCore'){
  data <- data %>%
    filter(sampling_depth != 'Ice Core')
}

sample_id_key <- data%>%
  select(sample_id, unique_id, station, in_box, ice_class, sample_type, pcoa_group, depth)%>% #, depthCat)%>%
  mutate(across(where(is.numeric), ~na_if(., -999)))%>%
  unique()%>%
  drop_na(sample_id)

env_data_bottle_file <- read.csv('../data/final_qc_bottle_file_cleanFlags.csv')%>%
  right_join(., sample_id_key)

env_data_ali <- read.csv('../data/env_data_by_sample.csv')%>%
  select(-station)%>%
  mutate(across(where(is.numeric), ~na_if(., -999)))%>%
  drop_na(sample_id)%>%
  mutate(
    sample_id = case_when(
      sample_id == 9086 ~ 9085,
      sample_id %in% setdiff(sample_id, sample_id_key$sample_id) & sample_id >=9000 ~ as.numeric(sample_id) + 1,
      TRUE ~ sample_id
    )
  )%>%
  rename(
    chla_ug_l = chl_ug_L,
    oxy_ml_l = oxy_mL_L,
    phosphate_umol = phosphate,
    silicate_umol = silicate,
    nitrate_umol = nitrate,
    nitrite_umol = nitrite,
    nh4_umol = nh4,
    din_umol = din,
    sal_psu = sal_psu,
    temp = temp,
    par_uein_m2_s = PAR,
    sample_id = sample_id    # Already matching
  )

env_data_merged <- full_join(env_data_bottle_file, env_data_ali, by = 'sample_id', suffix = c('.ctd', '.ali'))%>%
  drop_na(station)

for (v in setdiff(intersect(colnames(env_data_bottle_file), colnames(env_data_ali)), 'sample_id')) {
  env_data_merged[[v]] <- coalesce(env_data_merged[[paste0(v, ".ctd")]], env_data_merged[[paste0(v, ".ali")]])
}

env_data_withID <- env_data_merged %>%
  select(-matches("\\.ctd$|\\.ali$"))%>%
  group_by(station, cast)%>%
  # mutate(sampling_depth = ifelse(depth == min(depth), 'Surface', 'Deep'))%>%
  ungroup()%>%
  select(unique_id, line, section, in_box, ice_class, sample_type, #sampling_depth, #char
         # lat, lon, date, depth, # numeric meta
         station, lat, lon, depth, # numeric meta, date is messy unless corrected
         chla_ug_l, phaeo_ug_l, # numeric measured mean
         temp, sal_psu, oxy_ml_l, par_uein_m2_s, # numeric sensor
         phosphate_umol, silicate_umol, # nutrient
         nitrate_umol, nitrite_umol, nh4_umol, din_umol # nutrient
  )%>%
  unique()

sampling_categories <- env_data_withID %>%
  select(unique_id, line, section, in_box, ice_class, sample_type) #, sampling_depth)

#### Filter data to include only selected sample types ####
env_data_rownamed <- env_data_withID %>%
  column_to_rownames('unique_id')%>%
  mutate(sampling_depth = factor(
    case_when(
      depth <= depth_of_surface_subsurface_split ~ "Surface",
      depth > depth_of_surface_subsurface_split ~"Subsurface",
      TRUE ~ "Ice Core"),
    levels = c('Ice Core', 'Surface', 'Subsurface'),
    ordered = T))

env_data <- env_data_rownamed

data <- left_join(data, sampling_categories)%>%
  filter(low_count_flag !=T)

#### Compute Alpha Diversity Metrics for All Data ####
alpha_div <- data %>%
  ## Can only run diversity metrics on samples with sufficient cells
  filter(low_count_flag == F)%>%
  select(unique_id, tax_name, absolute_bv)%>%
  pivot_wider(names_from = tax_name,
              values_from = absolute_bv,
              values_fill = list(absolute_bv = 0))%>%
  column_to_rownames(var = "unique_id")%>%
  mutate(across(everything(), as.numeric)) %>%
  {data.frame(
    unique_id = rownames(.),
    richness = specnumber(.),
    shannon = diversity(., index = "shannon"),
    simpson = diversity(., index = "simpson"),
    evenness = diversity(., "shannon") / log(specnumber(.))
  )} %>%
  # computing hill numbers
  mutate(
    hill_q0 = richness, # hill q=0 is exactly the same as richness
    hill_q1 = exp(shannon),     # hill q=1 is exponentiated shannon diversity
    hill_q2 = 1 / (1 - simpson) # hill q=2 is the inverse simpson diversity. We subtract from 1 because vegan returns 1-simpson (gini-simpson)
  )


env_data_withDiversity <- env_data%>%
  rownames_to_column(., 'unique_id')%>%
  left_join(alpha_div, .)

simple <- alpha_div %>%
  pivot_longer(cols = -c(unique_id, richness),
               names_to = "metric",
               values_to = "value")%>%
  ggplot(.,
       aes(
         x = richness,
         y = value,
         color = metric
       ))+
  geom_point()+
  facet_wrap(~metric, scales = 'free_y')
simple

simple <- alpha_div %>%
  pivot_longer(cols = -c(unique_id, richness, evenness, shannon, simpson),
               names_to = "metric",
               values_to = "value")%>%
  ggplot(.,
         aes(
           # x = richness,
           # x = evenness,
           # x = shannon,
           x = simpson,
           y = value,
           color = metric
         ))+
  geom_point()+
  facet_wrap(~metric, scales = 'free_y')
simple

ggplot(alpha_div,
       aes(x = shannon,
           y = hill_q1))+
  geom_point()

ggplot(alpha_div,
       aes(x = simpson,
           y = hill_q2))+
  geom_point()
  

#### Plot Diversity Metrics Against Environmental Variables ####
# shannon by all env_data
env_data_withDiversity_long <- env_data %>%
  mutate(unique_id = rownames(.))%>%
  pivot_longer(
    cols = -c(unique_id, line, section, in_box, ice_class, sample_type, sampling_depth),
    # cols = -c(unique_id, line, section, in_box, ice_class, sample_type, depth),
    names_to = "env_variable", values_to = "value")%>%
  left_join(alpha_div, .)%>%
  mutate(groupVar = ifelse(in_box == 'Outside Box', 'OW CTD Outside Box',
                        ifelse(sample_type == 'ice_core', 'Ice Core',
                               ifelse(ice_class == 'ice' & sample_type == 'ctd', 'Ice CTD',
                                      ifelse(ice_class == 'miz' & sample_type == 'ctd', 'MIZ CTD',
                                             'OW CTD Inside Box')))),
         # depthCat = ifelse(depth <= 10, 'Surface', '> 10m'),
         # groupVar = ifelse(groupVar == 'Ice Core', groupVar, paste(groupVar, depthCat, sep = ' ')))
         groupVar = ifelse(groupVar == 'Ice Core', groupVar, paste(groupVar, sampling_depth, sep = ' ')))
  # mutate(groupVar = paste(ice_class, sample_type, in_box))

richness_plot <- ggplot(env_data_withDiversity_long,
       aes(x = value,
           y = richness,
           color = groupVar))+
  geom_point()+
  facet_wrap(~env_variable, scales = 'free_x')+
  theme_classic()

hill_q0_plot <- ggplot(env_data_withDiversity_long,
                     aes(x = value,
                         y = hill_q0,
                         color = groupVar))+
  geom_point()+
  facet_wrap(~env_variable, scales = 'free_x')+
  theme_classic()

evenness_plot <- ggplot(env_data_withDiversity_long,
                        aes(x = value,
                            y = evenness,
                            color = groupVar))+
  geom_point()+
  facet_wrap(~env_variable, scales = 'free_x')+
  theme_classic()

shannon_plot <- ggplot(env_data_withDiversity_long,
                        aes(x = value,
                            y = shannon,
                            color = groupVar))+
  geom_point()+
  facet_wrap(~env_variable, scales = 'free_x')+
  theme_classic()

hill_q1_plot <- ggplot(env_data_withDiversity_long,
                       aes(x = value,
                           y = hill_q1,
                           color = groupVar))+
  geom_point()+
  facet_wrap(~env_variable, scales = 'free_x')+
  theme_classic()

simpson_plot <- ggplot(env_data_withDiversity_long,
                       aes(x = value,
                           y = simpson,
                           color = groupVar))+
  geom_point()+
  facet_wrap(~env_variable, scales = 'free_x')+
  theme_classic()

hill_q2_plot <- ggplot(env_data_withDiversity_long,
                     aes(x = value,
                         y = hill_q2,
                         color = groupVar))+
  geom_point()+
  facet_wrap(~env_variable, scales = 'free_x')+
  theme_classic()


richness_plot
evenness_plot
shannon_plot
simpson_plot

hill_q0_plot
hill_q1_plot
hill_q2_plot

#### Plot Environmental Variables as Boxplots Separated by Grouping Var ####
envVars_boxplot <- ggplot(env_data_withDiversity_long,
                        aes(x = groupVar,
                            y = value,
                            # color = groupVar
                            ))+
  geom_boxplot()+
  facet_wrap(~env_variable, scales = 'free_y')+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
envVars_boxplot

env_data_withDiversity_long %>%
  # drop_na(depth)%>%
  # mutate(depthCat = ifelse(depth <= 10, 'Surface', '>10 m'),
  #        value_depth = paste(env_variable, depthCat))%>%
  ggplot(., aes(x = value, fill = groupVar)) +
  geom_density(alpha = 0.6) +
  facet_wrap(~ env_variable, scales = "free") +
  theme_minimal()

ggplot(env_data_withDiversity_long, aes(x = value, fill = groupVar)) +
  geom_histogram(bins = 30) +
  facet_grid(groupVar ~ env_variable, scales = "free") +
  theme_minimal()

#### loop for individual plots - not saving to memory just ggsave ####

## Surface
lapply(unique(env_data_withDiversity_long$env_variable), function(variable){
  df <- env_data_withDiversity_long %>%
    filter(env_variable == variable,
           sampling_depth == 'Surface') %>%
    drop_na(value)
  
  filename <- paste('../plots/environmental_boxplots/', variable, '_surface.png', sep = "")
  
  plot <- ggplot(df,
                 aes(x = groupVar,
                     y = value))+ #,
                     # color = groupVar))+
    geom_boxplot()+
    labs(y = variable, x = NULL)+
    # facet_grid(~sampling_depth, scales = 'free')+
    theme_classic()+
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(filename, plot)
})

## Subsurface
lapply(unique(env_data_withDiversity_long$env_variable), function(variable){
  df <- env_data_withDiversity_long %>%
    filter(env_variable == variable,
           sampling_depth == 'Subsurface') %>%
    drop_na(value)
  
  filename <- paste('../plots/environmental_boxplots/', variable, '_subsurface.png', sep = "")
  
  plot <- ggplot(df,
                 aes(x = groupVar,
                     y = value))+ #,
    # color = groupVar))+
    geom_boxplot()+
    labs(y = variable, x = NULL)+
    # facet_grid(~sampling_depth, scales = 'free')+
    theme_classic()+
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(filename, plot)
})

## Surface and Ice Core (!=Subsurface)
lapply(unique(env_data_withDiversity_long$env_variable), function(variable){
  df <- env_data_withDiversity_long %>%
    filter(env_variable == variable,
           sampling_depth != 'Subsurface') %>%
    drop_na(value)
  
  filename <- paste('../plots/environmental_boxplots/', variable, '_surface_with_iceCore.png', sep = "")
  
  plot <- ggplot(df,
                 aes(x = groupVar,
                     y = value))+ #,
    # color = groupVar))+
    geom_boxplot()+
    labs(y = variable, x = NULL)+
    # facet_grid(~sampling_depth, scales = 'free')+
    theme_classic()+
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(filename, plot)
})

## All
lapply(unique(env_data_withDiversity_long$env_variable), function(variable){
  df <- env_data_withDiversity_long %>%
    filter(env_variable == variable) %>%
    drop_na(value)
  
  filename <- paste('../plots/environmental_boxplots/', variable, '_facet.png', sep = "")
  
  plot <- ggplot(df,
                 aes(x = groupVar,
                     y = value))+ #,
    # color = groupVar))+
    geom_boxplot()+
    labs(y = variable, x = NULL)+
    facet_grid(~sampling_depth, scales = 'free')+
    theme_classic()+
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(filename, plot)
})

#### Plot Diversity Metrics as boxplots separated by grouping var ####

diversityBoxplotData <- env_data_withDiversity %>%
  mutate(
    axisLabel = case_when(
      sample_type == 'ice_core' ~ 'Ice',
      ice_class == 'ice' & sample_type == 'ctd' ~ 'UI',
      ice_class == 'miz' & sample_type == 'ctd' ~ 'MIZ',
      ice_class == 'ow' & in_box == 'Inside Box' ~ 'OW Inside Box',
      ice_class == 'ow' & in_box == 'Outside Box' ~ 'OW Outside Box',
      TRUE ~ 'Error'
    ),
    axisLabel = factor(axisLabel,
                       levels = c('Ice', 'UI', 'MIZ', 'OW Inside Box', 'OW Outside Box')),
    group = if_else(axisLabel != 'Ice',
                    paste(axisLabel, sampling_depth),
                    axisLabel)
  )

richness_boxplot <- ggplot(diversityBoxplotData,
                           aes(
                             # x = group,
                             x = axisLabel,
                             y = richness,
                             # color = group
                           ))+
  geom_boxplot()+
  theme_classic()+
  facet_grid(~sampling_depth, scales = 'free')+
  labs(x = NULL, y = 'Genus Richness')+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
richness_boxplot

evenness_boxplot <- ggplot(diversityBoxplotData,
                           aes(
                             # x = group,
                             x = axisLabel,
                             y = evenness,
                             # color = group
                           ))+
  geom_boxplot()+
  theme_classic()+
  facet_grid(~sampling_depth, scales = 'free')+
  labs(x = NULL, y = 'Evenness')+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
evenness_boxplot

shannon_boxplot <- ggplot(diversityBoxplotData,
                          aes(
                            # x = group,
                            x = axisLabel,
                            y = shannon,
                            # color = group
                          ))+
  geom_boxplot()+
  theme_classic()+
  facet_grid(~sampling_depth, scales = 'free')+
  labs(x = NULL, y = 'Shannon Diversity')+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
shannon_boxplot

simpson_boxplot <- ggplot(diversityBoxplotData,
                          aes(
                            # x = group,
                            x = axisLabel,
                            y = simpson,
                            # color = group
                          ))+
  geom_boxplot()+
  theme_classic()+
  facet_grid(~sampling_depth, scales = 'free')+
  labs(x = NULL, y = 'Simpson Diversity')+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
simpson_boxplot

#### Hill Numbers Boxplots ####
hill_q0_boxplot <- ggplot(diversityBoxplotData,
                          aes(
                            # x = group,
                            x = axisLabel,
                            y = hill_q0,
                            # color = group
                          ))+
  geom_boxplot()+
  theme_classic()+
  facet_grid(~sampling_depth, scales = 'free')+
  labs(x = NULL, y = 'Hill Q0')+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
hill_q0_boxplot

hill_q1_boxplot <- ggplot(diversityBoxplotData,
                          aes(
                            # x = group,
                            x = axisLabel,
                            y = hill_q1,
                            # color = group
                          ))+
  geom_boxplot()+
  theme_classic()+
  facet_grid(~sampling_depth, scales = 'free')+
  labs(x = NULL, y = 'Hill Q1')+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
hill_q1_boxplot

hill_q2_boxplot <- ggplot(diversityBoxplotData,
                          aes(
                            # x = group,
                            x = axisLabel,
                            y = hill_q2,
                            # color = group
                          ))+
  geom_boxplot()+
  theme_classic()+
  facet_grid(~sampling_depth, scales = 'free')+
  labs(x = NULL, y = 'Hill Q2')+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
hill_q2_boxplot

#### Statistics functions ####
get_welch_table_with_gh <- function(metric, data, group = "group"){
  data <- drop_na(data, metric)%>%
    ungroup()
  
  formula <- as.formula(paste(metric, '~', group))
  
  welch_p_value <- welch_anova_test(data, formula)$p
  
  games_howell <- games_howell_test(data, formula) %>%
    mutate(metric = `.y.`, 
           p_adj = `p.adj`,
           welch_p = welch_p_value,
           .keep = 'unused')
  
  return(games_howell)
}

#### Run Stats for Diversity Metrics by Grouping Variables ####

richness_welchAOV_gh <- get_welch_table_with_gh('richness', diversityBoxplotData)
richness_welchAOV_gh

evenness_welchAOV_gh <- get_welch_table_with_gh('evenness', diversityBoxplotData)
evenness_welchAOV_gh

simpson_welchAOV_gh <- get_welch_table_with_gh('simpson', diversityBoxplotData)
simpson_welchAOV_gh

shannon_welchAOV_gh <- get_welch_table_with_gh('shannon', diversityBoxplotData)
shannon_welchAOV_gh

hill_q0_welchAOV_gh <- get_welch_table_with_gh('hill_q0', diversityBoxplotData)
hill_q0_welchAOV_gh

hill_q1_welchAOV_gh <- get_welch_table_with_gh('hill_q1', diversityBoxplotData)
hill_q1_welchAOV_gh

hill_q2_welchAOV_gh <- get_welch_table_with_gh('hill_q2', diversityBoxplotData)
hill_q2_welchAOV_gh


diversity_anova_results <- rbind(richness_welchAOV_gh, evenness_welchAOV_gh, simpson_welchAOV_gh, shannon_welchAOV_gh)
write.csv(diversity_anova_results, '../results/diversity_anova_results.csv', row.names = F)

hill_anova_results <- rbind(evenness_welchAOV_gh,
                            hill_q0_welchAOV_gh,
                            hill_q1_welchAOV_gh,
                            hill_q2_welchAOV_gh)
write.csv(hill_anova_results, '../results/hill_anova_results.csv', row.names = F)


#### Quick Summary Statistics Table ####

diversity_summary_stats <- diversityBoxplotData %>%
  group_by(group) %>%
  summarise(
    across(
      .cols = c(richness, shannon, simpson, evenness, hill_q0, hill_q1, hill_q2),
      .fns = list(mean = ~mean(.x, na.rm = TRUE),
                  sd = ~sd(.x, na.rm = TRUE),
                  min = ~min(.x, na.rm = TRUE),
                  max = ~max(.x, na.rm = TRUE)),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )
write_csv(diversity_summary_stats, '../results/diversity_summary_stats.csv')

env_summary_stats <- diversityBoxplotData %>%
  group_by(group) %>%
  summarise(
    across(
      .cols = c(
        lat,
        lon,
        depth, 
        chla_ug_l,
        phaeo_ug_l,
        temp,
        sal_psu,
        oxy_ml_l,
        par_uein_m2_s,
        phosphate_umol,
        silicate_umol,
        nitrate_umol,
        nitrite_umol,
        nh4_umol,
        din_umol),
      .fns = list(mean = ~mean(.x, na.rm = TRUE),
                  sd = ~sd(.x, na.rm = TRUE),
                  min = ~min(.x, na.rm = TRUE),
                  max = ~max(.x, na.rm = TRUE)),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )
write_csv(env_summary_stats, '../results/env_summary_stats.csv')

#### Run Stats for Env Variables by Grouping Variables ####
env_data_forStats <- env_data_withDiversity_long %>%
  filter(sampling_depth %in% c('Ice Core', 'Surface', 'Subsurface'))%>%
  mutate(group = groupVar)%>%
  select(group, env_variable, value)%>%
  drop_na(value) #%>%
  # mutate(log_value = log(value))

env_varnames <- unique(env_data_forStats$env_variable)

# Check Skew
for(test_variable in env_varnames){
  plot <- env_data_forStats |> 
    filter(
      env_variable == test_variable
    ) |> 
    # drop_na(log_value) |> 
    ggplot(aes(sample = value)) +
    stat_qq() +                      # Draws the points
    stat_qq_line(col = "red") +       # Adds the reference line
    labs(
      title = paste("Normal Q-Q Plot", test_variable),
      x = "Theoretical",
      y = "Sample") +
    facet_wrap(~group)+
    theme_minimal()
  
  print(plot)
}

env_anova_tables <- lapply(env_varnames, function(variable) {
  df <- env_data_forStats %>%
    filter(env_variable == variable)
  tukey <- get_welch_table_with_gh('value', df, group = "group")
  tukey$metric <- variable
  return(tukey)
})

write.csv(bind_rows(env_anova_tables), '../results/environmental_welch_anova_results.csv', row.names = F)

#### Bunch of GGsaves ####

## Diversity Metrics by Env Vars
ggsave('../plots/diversity_by_env/richness.png', richness_plot, height = 7, width = 10, dpi = 300)
ggsave('../plots/diversity_by_env/evenness.png', evenness_plot, height = 7, width = 10, dpi = 300)
ggsave('../plots/diversity_by_env/shannon.png', shannon_plot, height = 7, width = 10, dpi = 300)
ggsave('../plots/diversity_by_env/simpson.png', simpson_plot, height = 7, width = 10, dpi = 300)

## Env Vars by grouping
ggsave('../plots/env_vars_boxplot.png', envVars_boxplot)

## Diversity metrics by grouping
ggsave('../plots/diversity_by_env/richness_box.png', richness_boxplot)
ggsave('../plots/diversity_by_env/evenness_box.png', evenness_boxplot)
ggsave('../plots/diversity_by_env/shannon_box.png', shannon_boxplot)
ggsave('../plots/diversity_by_env/simpson_box.png', simpson_boxplot)

## Hill Numbers by grouping
ggsave('../plots/diversity_by_env/hill_q0_box.png', height = 5.5, width = 5, hill_q0_boxplot)
ggsave('../plots/diversity_by_env/hill_q1_box.png', height = 5.5, width = 5, hill_q1_boxplot)
ggsave('../plots/diversity_by_env/hill_q2_box.png', height = 5.5, width = 5, hill_q2_boxplot)


#### Env Boxplots with Significance Annotation ####


vars <- c("lat",
          "lon",
          "depth",
          "chla_ug_l",
          "phaeo_ug_l",
          "temp",
          "sal_psu",
          "oxy_ml_l",
          "par_uein_m2_s",
          "phosphate_umol",
          "silicate_umol",
          "nitrate_umol",
          "nitrite_umol",
          "nh4_umol",
          "din_umol")


# titles <- c("Latitude",
#             "Longitude",
#             "Sample Depth",
#             "Chlorophyll a",
#             "Phaeophytin",
#             "Temperature (°C)",
#             "Salinity",
#             "Dissolved Oxygen (mL/L)",
#             "PAR (uein m^-2 s^-1)",
#             "Phosphate (uM)",
#             "Silicate (uM)",
#             "Nitrate (uM)",
#             "Nitrite (uM)",
#             "Ammonium (uM)",
#             "Total DIN (uM)")

# Titles as expressions we will pass to bquote in function
titles <- expression(
  "Latitude",
  "Longitude",
  "Sample Depth (m)",
  "Chlorophyll" ~ italic(a) ~ "(" * mu * "g L"^-1 * ")",
  "Phaeophytin (" * mu * "g L"^-1 * ")",
  "Temperature (" * degree * "C)",
  "Salinity",
  "Dissolved Oxygen (mL L"^-1 * ")",
  "PAR (" * mu * "mol photons m"^-2 ~ "s"^-1 * ")",
  "Phosphate (" * mu * "M)",
  "Silicate (" * mu * "M)",
  "Nitrate (" * mu * "M)",
  "Nitrite (" * mu * "M)",
  "Ammonium (" * mu * "M)",
  "Total DIN (" * mu * "M)"
)

boxplot_with_significance_brackets <- function(df, var, includedDepths, group, title){
  filename <- paste('../plots/env_boxplots_with_stats/', includedDepths, '/', var, '.png', sep = '')
  print(filename)
  
  # Make Directory for plots
  dir.create(paste0('../plots/env_boxplots_with_stats/', includedDepths),
             recursive = TRUE, showWarnings = FALSE)
  
  ## Drop NA values in variable of interest and filter to include specific depths
  if (includedDepths == 'all') {
    df <- drop_na(df, !!sym(var))
  } else if (includedDepths == 'Surface') {
    df <- drop_na(df, !!sym(var))%>%
      filter(sampling_depth == 'Surface')
  } else if (includedDepths == 'Subsurface') {
    df <- drop_na(df, !!sym(var))%>%
      filter(sampling_depth == 'Subsurface')
  } else if (includedDepths == 'Surface_IceCore') {
    df <- drop_na(df, !!sym(var))%>%
      filter(sampling_depth %in% c('Surface', 'Ice Core'))
  }
  
  # Welch ANOVA with Post-Hoc Game Howell
  stats_test = "Welch\'s ANOVA with Post-Hoc Games-Howell"
  
  formula <- as.formula(paste(var, "~", group))
  
  welchAOV <- welch_anova_test(formula, data = df)
  welch_p <- welchAOV$p
  
  # Prints
  print(stats_test)
  print(paste("p =", welch_p))
  
  
  games_howell <- games_howell_test(formula, data = df) %>%
    mutate(metric = `.y.`, 
           p_adj = `p.adj`,
           welch_p = welch_p,
           .keep = 'unused')%>%
    # If the Welch ANOVA is significant, pass the Games Howell to the vector,
    # else pass the Welch ANOVA insignificant P
    mutate(final_p = ifelse(welch_p <= 0.05, p_adj, welch_p))
  
  print(games_howell)
  
  # P value vector for multicompview
  p_vector <- setNames(games_howell$final_p,
                       paste(games_howell$group1, games_howell$group2, sep = "-"))
    
  
  # multicompView Letters with letters at top of plot
  letters_df <- multcompLetters(p_vector, threshold = 0.05)
  letters_df <- data.frame(
    group = names(letters_df$Letters),
    letter = letters_df$Letters,
    stringsAsFactors = FALSE
  )%>%
    left_join(., unique(select(df, group, axisLabel, sampling_depth)))
  print(letters_df)
  
  # Put letters at the top of each boxplot
  y_positions <- df %>%
    group_by(!!sym(group)) %>%
    summarise(
      y_pos = max(.data[[var]], na.rm = TRUE),
      .groups = 'drop'
    ) %>%
    rename(group = !!sym(group))

  letters_df <- left_join(letters_df, y_positions, by = "group")
  
  # Extend plot y limits to account for letters
  y_range <- df %>%
    summarize(y_min = min(.[[var]], na.rm = T),
              y_max = max(.[[var]], na.rm = T))%>%
    mutate(y_max = y_max + 0.1 * abs(y_max - y_min))
  
  # New line for Inside/Outside Box to prevent long labels from extending the plot
  line_breaks <- c(
    "OW Inside Box"   = "OW Inside\nBox",
    "OW Outside Box"   = "OW Outside\nBox"
  )
  
  # Plot with Letters (multicompView)
  plot <- ggplot(df, 
                 aes(
                   # x = .data[[group]],
                   x = axisLabel,
                   y = .data[[var]])) +
    geom_boxplot(alpha = 0, outlier.shape = NA) +
    geom_jitter(alpha = 0.5, width = 0.2, height = 0) +
    geom_text(data = letters_df, 
              aes(
                # x = group,
                x = axisLabel,
                y = y_pos,
                label = letter),
              vjust = -0.5, 
              size = 5, 
              fontface = "bold") +
    coord_cartesian(ylim = c(y_range$y_min[[1]],
                             y_range$y_max[[1]]))+
    facet_wrap(~sampling_depth, scales = 'free_x')+
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = NULL, y = title)+
    # Get rid of the surface/subsurface grouping in the x label, already covered by facet
    # scale_x_discrete(labels = function(x) sub(" (Surface|Subsurface)$", "", x))+
    scale_x_discrete(labels = function(x) {
      x <- sub(" (Surface|Subsurface)$", "", x)   # strip grouping
      ifelse(x %in% names(line_breaks), line_breaks[x], x)  # swap in line breaks
    })+
    theme(text = element_text(size = 11),
          panel.background = element_rect(fill = "transparent", color = NA),
          plot.background = element_rect(fill = "transparent", color = NA),
          legend.background = element_rect(fill = "transparent", color = NA),
          legend.box.background = element_rect(fill = "transparent", color = NA))

  # plot(plot)
  ggsave(filename, plot)

  return(plot)
}


## Run for All Depths
allDepths_list <- list()
for(j in seq_along(vars)){
  allDepths_list[[j]] <- boxplot_with_significance_brackets(diversityBoxplotData,
                                     vars[[j]],
                                     'all',
                                     'group',
                                     bquote(.(titles[[j]])))
}

## Run for Surface+IceCore Depth
for(j in seq_along(vars)){
  boxplot_with_significance_brackets(diversityBoxplotData, vars[[j]], 'Surface_IceCore', 'group', paste(titles[[j]], 'Environmental Groupings', sep = ' '))
}

## Run for Surface Depths
for(j in seq_along(vars)){
  boxplot_with_significance_brackets(diversityBoxplotData, vars[[j]], 'Surface', 'group', paste(titles[[j]], 'Environmental Groupings', sep = ' '))
}

## Run for Subsurface Depths
for(j in seq_along(vars)){
  boxplot_with_significance_brackets(diversityBoxplotData, vars[[j]], 'Subsurface', 'group', paste(titles[[j]], 'Environmental Groupings', sep = ' '))
}


#### Final Figures ####
# Figure 2 TS vertically oriented
box_temp <- allDepths_list[[6]]
box_sal <- allDepths_list[[7]]

box_temp_sal <- box_temp/box_sal +
  plot_annotation(tag_levels = 'A')
box_temp_sal

ggsave('../plots/final_figs/environmental_temp_sal_boxplot.png',
       box_temp_sal,
       width = 6,
       height = 6,
       dpi = 600)
  
# Figure 3 Nutrients (N03, NH4, SiO4, PO4)
box_no3 <- allDepths_list[[12]]
box_nh4 <- allDepths_list[[14]]
box_sio4 <- allDepths_list[[11]]
box_po4 <- allDepths_list[[10]]

box_nuts <- (box_no3 + box_nh4) / (box_po4 + box_sio4) +
  plot_annotation(tag_levels = 'A')
box_nuts

ggsave('../plots/final_figs/environmental_nutrients_boxplot.png',
       box_nuts,
       width = 8,
       height = 6,
       dpi = 600)


#### Diversity Annotated Boxplots ####

diversity_vars <- c("richness",
                    "evenness",
                    "simpson",
                    "shannon",
                    "hill_q0",
                    "hill_q1",
                    "hill_q2")

diversity_titles <- c("Genus Richness",
                      "Evenness",
                      "Simpson Diversity",
                      "Shannon Diversity",
                      "Hill Q0",
                      "Hill Q1",
                      "Hill Q2")
## Run for All Depths
for(j in seq_along(diversity_vars)){
  boxplot_with_significance_brackets(diversityBoxplotData, diversity_vars[[j]], 'all', 'group', paste(diversity_titles[[j]], 'Environmental Groupings', sep = ' '))
}

## Run for Surface+IceCore Depths
for(j in seq_along(diversity_vars)){
  boxplot_with_significance_brackets(diversityBoxplotData, diversity_vars[[j]], 'Surface_IceCore', 'group', paste(diversity_titles[[j]], 'Environmental Groupings', sep = ' '))
}

## Run for Surface Depths
for(j in seq_along(diversity_vars)){
  boxplot_with_significance_brackets(diversityBoxplotData, diversity_vars[[j]], 'Surface', 'group', paste(diversity_titles[[j]], 'Environmental Groupings', sep = ' '))
}

## Run for Subsurface Depths
for(j in seq_along(diversity_vars)){
  boxplot_with_significance_brackets(diversityBoxplotData, diversity_vars[[j]], 'Subsurface', 'group', paste(diversity_titles[[j]], 'Environmental Groupings', sep = ' '))
}

