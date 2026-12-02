library(tidyverse)

set.seed(42)

## TAKE OUT DETRITUS, CILLIATES TINTINIDS, ANYTHING NOT PHYTO - done in ecotaxa_analysis_from_biovolume

#### Read in Taxonomic and Environmental Data ####
data <- read.csv('../results/ecotaxa_streamlined_for_pcoa.csv')%>%
  # filter(tax_name != 'Detritus')%>%
  mutate(in_box = factor(station >= 9 & station <= 252,
                         levels = c(TRUE, FALSE),
                         labels = c("Inside Box", "Outside Box")),
         # nmds_group = paste(ifelse(in_box == T, 'box', 'outside'), ice_class, sample_type, sep = '_'),
         nmds_group = paste(ice_class, sample_type, sep = '_'),
         depth = as.numeric(ifelse(sample_type == 'ctd', str_extract(unique_id, '(?<=depth_)[^_]+'), NA)),
         depthCat = factor(ifelse(is.na(depth) & sample_type == 'ice_core', 'Ice Core',
                                  ifelse(depth <= 5, '1-5',
                                         ifelse(depth <= 10, '5-10',
                                                '10+'))),
                           levels = c('Ice Core', '1-5', '5-10', '10+'),
                           ordered = T))%>%
  filter(low_count_flag != T)

sample_id_key <- data%>%
  select(sample_id, unique_id, station, in_box, ice_class, sample_type, nmds_group, depth, depthCat)%>%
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
      sample_id %in% setdiff(sample_id, sample_id_key$sample_id) ~ as.numeric(sample_id) + 1,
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

env_data_merged <- full_join(env_data_bottle_file, env_data_ali, by = 'sample_id', suffix = c('.ctd', '.ali'))

for (v in setdiff(intersect(colnames(env_data_bottle_file), colnames(env_data_ali)), 'sample_id')) {
  env_data_merged[[v]] <- coalesce(env_data_merged[[paste0(v, ".ctd")]], env_data_merged[[paste0(v, ".ali")]])
}

env_data_withID <- env_data_merged %>%
  select(-matches("\\.ctd$|\\.ali$"))%>%
  group_by(station, cast)%>%
  mutate(sampling_depth = ifelse(sample_type == 'ice_core', 'Ice Core',
                                 # ifelse(depth == min(depth), 'Surface', 'Deep')),
                                 ifelse(depth <= 10, "Surface", "Deep")),
         sampling_depth = factor(sampling_depth, levels = c('Ice Core', 'Surface', 'Deep')))%>%
  ungroup()%>%
  select(unique_id, line, section, in_box, ice_class, sample_type, sampling_depth, #char
         lat, lon, date, depth, # numeric meta
         lat, lon, depth, # numeric meta, date is messy unless corrected
         chla_ug_l, phaeo_ug_l, # numeric measured mean
         temp, sal_psu, oxy_ml_l, par_uein_m2_s, # numeric sensor
         phosphate_umol, silicate_umol, # nutrient
         nitrate_umol, nitrite_umol, nh4_umol, din_umol # nutrient
  )%>%
  # select(unique_id, ice_class, sample_type, in_box, depth, chla_ug_l, temp, sal_psu,
  #          oxy_mL_L, PAR, phosphate, nitrate, nitrite, nh4, din)%>%
  unique()

# sampling_categories <- env_data_withID %>%
#   select(unique_id, line, section, in_box, ice_class, sample_type, sampling_depth)

#### Filter data to include only surface samples ####
env_data <- env_data_withID %>%
  select(unique_id, line, section, in_box, ice_class, sample_type,
         sampling_depth, depth, temp, sal_psu, phosphate_umol, silicate_umol,
         nitrate_umol, din_umol)


data_long <- data %>% #left_join(data, sampling_categories)%>%
  left_join(env_data)%>%
  mutate(groupVar = ifelse(in_box == 'Outside Box', 'OW CTD Outside Box',
                           ifelse(sample_type == 'ice_core', 'Ice Core',
                                  ifelse(ice_class == 'ice' & sample_type == 'ctd', 'Ice CTD',
                                         ifelse(ice_class == 'miz' & sample_type == 'ctd', 'MIZ CTD',
                                                'OW CTD Inside Box')))),
         groupVar = ifelse(groupVar == 'Ice Core', groupVar, paste(groupVar, sampling_depth, sep = ' ')))

# data_long <- data_long_all %>%
#   filter(sampling_depth %in% c('Ice Core', 'Surface'))
#   # filter(sampling_depth == 'ice_core' | sampling_depth == 'Surface')

#### General Regression Function ####
run_regressions_general <- function(genus_name,
                                    response_variable,
                                    vars = c("temp", "sal_psu", "phosphate_umol", "silicate_umol", "nitrate_umol", "din_umol", 'depth')){
  
  tax_level_data <- data_long %>% 
    filter(tax_name == genus_name, sample_type != 'ice_core')
  
  # empty dataframe to store results
  results_df <- data.frame(
    genus = character(),
    response = character(),
    variable = character(),
    p_value = numeric(),
    r_squared = numeric(),
    adj_r_squared = numeric(),
    slope = numeric(),
    r = numeric(),
    stringsAsFactors = FALSE
  )
  
  # make dir for genus
  dir.create(file.path('../plots/env_vars_regressions',
                       response_variable,
                       str_to_lower(genus_name)),
             recursive = TRUE, showWarnings = FALSE)
  
  for (variable in vars) {
    cat("\n============ ", variable, " ============\n")
    
    subvar <- tax_level_data[[variable]]
    if (all(is.na(subvar)) || sd(subvar, na.rm = TRUE) == 0) {
      cat("No data or zero variance for", variable, "\n")
      next
    }
    
    model <- lm(as.formula(paste(response_variable, variable, sep = '~')), data = tax_level_data)
    smry <- summary(model)
    
    # stats
    p_value <- coef(smry)[2, 4]
    r2 <- smry$r.squared
    adj_r2 <- smry$adj.r.squared
    slope <- coef(smry)[2, 1]
    r <- cor(tax_level_data[[variable]], 
             tax_level_data[[response_variable]], 
             use = "complete.obs") # Pearson Correlation
    
    # Add to results dataframe
    results_df <- rbind(results_df, data.frame(
      genus = genus_name,
      response = response_variable,
      variable = variable,
      p_value = p_value,
      r_squared = r2,
      adj_r_squared = adj_r2,
      slope = slope,
      r = r
    ))
    
    # Create p-value label
    if (p_value < 0.05) {
      cat(variable, "is significant\n")
      p_value_label <- paste("p =", round(p_value, 3))
      r2_vjust <- 3
    } else {
      p_value_label <- paste("Not Significant\np =", round(p_value, 3))
      r2_vjust <- 5
    }
    
    # Create plot
    plot <- ggplot(tax_level_data, 
                   aes(x = !!sym(variable),
                       y = !!sym(response_variable))) +
      geom_point() +
      geom_smooth(method = "lm", formula = y ~ x, alpha = 0) +
      annotate("text",
               x = max(tax_level_data[[variable]], na.rm = TRUE),
               y = max(tax_level_data[[response_variable]], na.rm = TRUE),
               label = p_value_label,
               hjust = 1, vjust = 1, size = 10) +
      annotate("text",
               x = max(tax_level_data[[variable]], na.rm = TRUE),
               y = max(tax_level_data[[response_variable]], na.rm = TRUE),
               label = paste('R =', round(r, 2)),
               hjust = 1,
               # vjust = 3,
               vjust = r2_vjust,
               size = 10) +
      ggtitle(paste(genus_name, variable)) +
      theme_classic()

    # Save plot
    filename <- file.path('../plots/env_vars_regressions', response_variable, 
                          str_to_lower(genus_name), 
                          paste0(genus_name, '_', variable, "_regression.png"))
    
    cat("Saving to:", filename, "\n")
    
    ggsave(filename, plot, height = 5, width = 5, dpi = 600)
  }
  
  # Return the results dataframe
  return(results_df)
}


all_results_absolute <- data.frame()
for(genus in unique(data_long$tax_name)){
  genus_results <- run_regressions_general(genus, 'absolute_bv')
  if (!is.null(genus_results)) {
    all_results_absolute <- rbind(all_results_absolute, genus_results)
  }
}

all_results_relative <- data.frame()
for(genus in unique(data_long$tax_name)){
  genus_results <- run_regressions_general(genus, 'relative_bv')
  if (!is.null(genus_results)) {
    all_results_relative <- rbind(all_results_relative, genus_results)
  }
}

# Save results dataframes
write.csv(all_results_absolute, 
          '../results/absolute_bv_regressions.csv', 
          row.names = FALSE)
write.csv(all_results_relative, 
          '../results/relative_bv_regressions.csv', 
          row.names = FALSE)

