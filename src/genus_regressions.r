library(tidyverse)

set.seed(42)

# dimensions <- 4

## TAKE OUT DETRITUS, CILLIATES TINTINIDS, ANYTHING NOT PHYTO - done in ecotaxa_analysis_from_biovolume

#### Read in Taxonomic and Environmental Data ####
data <- read.csv('../results/ecotaxa_streamlined_for_NMDS.csv')%>%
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


data_long_all <- data %>% #left_join(data, sampling_categories)%>%
  left_join(env_data)%>%
  # pivot_longer(
  #   cols = c(depth, temp, sal_psu, phosphate_umol, silicate_umol, nitrate_umol, din_umol),
  #   # cols = -c(unique_id, line, section, in_box, ice_class, sample_type, sampling_depth),
  #   names_to = "env_variable", values_to = "value")%>%
  # filter(sample_type == 'ice_core' | sampling_depth == 'Surface')%>%
  mutate(groupVar = ifelse(in_box == 'Outside Box', 'OW CTD Outside Box',
                           ifelse(sample_type == 'ice_core', 'Ice Core',
                                  ifelse(ice_class == 'ice' & sample_type == 'ctd', 'Ice CTD',
                                         ifelse(ice_class == 'miz' & sample_type == 'ctd', 'MIZ CTD',
                                                'OW CTD Inside Box')))),
         # depthCat = ifelse(depth <= 10, 'Surface', '> 10m'),
         # groupVar = ifelse(groupVar == 'Ice Core', groupVar, paste(groupVar, depthCat, sep = ' ')))
         groupVar = ifelse(groupVar == 'Ice Core', groupVar, paste(groupVar, sampling_depth, sep = ' ')))

data_long <- data_long_all %>%
  filter(sampling_depth %in% c('Ice Core', 'Surface'))
  # filter(sampling_depth == 'ice_core' | sampling_depth == 'Surface')

#### Make Stacked Bar Chart (Using All Data) ####
# Identify taxa
# relAbundance <- data_long_all %>%
#   drop_na(sampling_depth)%>%
#   group_by(ice_class, sampling_depth)%>%
#   mutate(total_bv = sum(absolute_bv)) %>%
#   ungroup()%>%
#   group_by(tax_name, ice_class, sample_type, sampling_depth)%>%
#   summarize(relativeAbundance = sum(absolute_bv) / total_bv)%>%
#   unique()%>%
#   group_by(tax_name)%>%
#   mutate(tax_name = ifelse(max(relativeAbundance) <= 0.01, 'Other', as.character(tax_name)))%>%
#   unique()

relAbundance <- data_long_all %>%
  drop_na(sampling_depth)%>%
  group_by(ice_class, sampling_depth, tax_name) %>%
  summarize(category_bv = sum(absolute_bv), .groups = "drop_last") %>%
  mutate(
    total_bv = sum(category_bv),
    relativeAbundance = category_bv / total_bv) %>%
  group_by(tax_name)%>%
  mutate(tax_name = ifelse(max(relativeAbundance) <= 0.01, 'Other', as.character(tax_name)))%>%
  # Recompute totals if you want the pooled "Other" to include all low-abundance taxa
  group_by(ice_class, sampling_depth, tax_name) %>%
  summarize(category_bv = sum(category_bv, na.rm = TRUE),
            relativeAbundance = sum(relativeAbundance, na.rm = TRUE),
            # relativeAbundance_noDetritus = sum(relativeAbundance_noDetritus, na.rm = T),
            .groups = "drop")

other_taxa <- setdiff(unique(relAbundance$tax_name), c("Unclassified", "Other", "Detritus"))

# Define factor levels: Detritus first, other taxa sorted alphabetically, Unclassified last
tax_order <- c("Detritus", "Unclassified", "Other", sort(other_taxa))
genus_relAbundance <- relAbundance %>%
  mutate(tax_name = factor(tax_name, levels = tax_order),
         ice_facet = factor(ice_class,
                            levels = c('ice', 'miz', 'ow'),
                            labels = c('Ice', 'MIZ', 'OW')))

# Create color palette: plasma for other taxa, fixed colors for Detritus/Unclassified
# palette <- viridis::viridis(n = length(other_taxa), option = "plasma")

# palette <- c(
#   "#a6cee3", # light blue
#   "#1f78b4", # dark blue
#   "#b2df8a", # light green
#   "#33a02c", # dark green
#   "#fb9a99", # light red
#   "#e31a1c", # dark red
#   "#cab2d6", # light purple
#   "#6a3d9a", # dark purple
#   "#fdbf6f", # light orange
#   "#ff7f00", # dark orange
#   "#ffff99", # yellow
#   "#b15928", # brown - color #12
#   "#8dd3c7", # teal
#   "#ffed6f", # light yellow
#   "#bc80bd", # medium purple
#   "#ffc6c4", # blush/pale pink
#   "#ccebc5", # very light green
#   "#ffb482", # peach
#   "#999999", # grey
#   "#c4e17f"  # yellow-green
# )
# fill_colors <- c(
#   # "Detritus" = "gray",
#   setNames(palette, other_taxa),
#   "Other" = "darkgray",
#   "Unclassified" = 'green'
# )

palette <- c(
  # pals::polychrome(32)[3:32]
  'gray', 'gray4',
  # pals::polychrome(32)[3:32]
  # pals::kelly(22)[3:22]
  # pals::cols25()[20:2]
  # pals::stepped2(20) #,
  # pals::stepped3(8),
  # '#175E54',
  # pals::stepped(6)
  # pals::glasbey(30)
  rev(pals::tableau20()[-c(15, 16)])
)

# Order: Other and Unidentified first, then alphabetical
tax_order <- c(
  "Other",
  "Unidentified Cell",
  'Unclassified Diatom Centric', "Unclassified Diatom Pennate",
  
  "Unclassified Diatom Chain", "Unclassified Dinoflagellate",
  
  # "Unclassified Diatom Centric Chain", "Unclassified Diatom Pennate Chain",
  # "Unclassified Diatom Pennate Single",
  
  "Asteroplanus", "Ceratoneis", "Chaetoceros", "Cylindrotheca", "Detonula", "Diploneis",
  "Entomoneis", "Fragilaria", "Fragilariopsis", "Gonyaulacales", "Gyrosigma", "Haslea",
  "Lauderia", "Melosira", "Navicula", "Nitzschia", "Odontella",
  "Phaeocystis", "Pinnularia", "Pleurosigma", "Pseudo-nitzschia", "Thalassionema",
  "Thalassiosira")

plotting_abundance <- data %>%
  ungroup()%>%
  group_by(tax_name)%>%
  # group by tax_name and define tail groups as any taxon that has rel abundance < 5% at all stations
  mutate(tailGroupFlag = ifelse(max(relative_bv) < 0.05, T, F),
         .group = 'drop')%>%
  select(unique_id, sample_id, station, tax_name, relative_bv, absolute_bv, tailGroupFlag)%>%
  # set tax name = "Other" if tail group
  mutate(tax_name = case_when(
    tailGroupFlag == T ~ "Other",
    str_detect(tax_name, 'Unclassified Diatom Pennate') ~ 'Unclassified Diatom Pennate',
    str_detect(tax_name, 'Unclassified Diatom Centric') ~ 'Unclassified Diatom Centric',
    TRUE ~ tax_name
  ))%>%
  # within stations sum "Other" tax
  group_by(unique_id, sample_id, station, tax_name)%>%
  summarize(relative_bv = sum(relative_bv),
            absolute_bv = sum(absolute_bv),
            .groups = 'drop')%>%
  mutate(orderFactor = factor(tax_name, levels = tax_order))


tax_order_final <- plotting_abundance %>%
  arrange(orderFactor)%>%
  pull(tax_name)%>%
  unique()


fill_colors <- setNames(palette[1:length(tax_order_final)], tax_order_final)


# Create the plot
genus_plot <- genus_relAbundance %>%
  mutate(tax_name = factor(tax_name, levels = tax_order, ordered = T))%>%
  ggplot(., aes(x = sampling_depth,
                y = relativeAbundance,
                # y = relativeAbundance_noDetritus,
                fill = tax_name)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(~ ice_facet) +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  labs(x = NULL, y = NULL, fill = 'Genus')
genus_plot
ggsave("relAbundance_genus_noDetritus.png", plot = genus_plot, width = 8, height = 5)

genus_plot_shallow <- genus_relAbundance %>%
  filter(sampling_depth != 'Deep')%>%
  ggplot(., aes(x = sampling_depth,
                y = relativeAbundance,
                # y = relativeAbundance_noDetritus,
                fill = tax_name)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(~ ice_class) +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  labs(x = NULL, y = NULL, fill = 'Genus')
genus_plot_shallow
ggsave("relAbundance_genus_shallow_noDetritus.png", plot = genus_plot_shallow, width = 8, height = 5)

# #### General Regression Function ####
# run_regressions_general <- function(genus_name,
#                                     response_variable,
#                                     vars = c("temp", "sal_psu", "phosphate_umol", "silicate_umol", "nitrate_umol", "din_umol", 'depth')){
#   
#   tax_level_data <- data_long %>% filter(tax_name == genus_name)%>%
#     filter(sample_type != 'ice_core')
#   
#   for (variable in vars) {
#     cat("\n============ ", variable, " ============\n")
#     
#     subvar <- tax_level_data[[variable]]
#     if (all(is.na(subvar)) || sd(subvar, na.rm = TRUE) == 0) {
#       cat("No data or zero variance for", variable, "\n")
#       next
#     }
#     
#     model <- lm(as.formula(paste(response_variable, variable, sep = '~')), data=tax_level_data)
#     smry <- summary(model)
#     
#     # The second row, 4th column gives the p-value for the variable's coefficient
#     p_value <- coef(smry)[2, 4]
#     # r2 <- smry$r.squared
#     r2 <- smry$adj.r.squared
#     slope <- coef(smry)[2, 1]
#     r <- sign(slope) * sqrt(r2) ## Pearson Correlation
#     
#     # print(smry)
#     if (p_value < 0.05) {
#       print(paste(variable, "is significant"))
#       p_value_label = paste("p =", round(p_value, 3), sep = " ")
#     } else {
#       p_value_label = paste("Not Significant\np =", round(p_value, 3), sep = " ")
#     }
#     
#     plot <- ggplot(tax_level_data, 
#                    aes(x = !!sym(variable),
#                        y = !!sym(response_variable))) +
#       geom_point() +
#       geom_smooth(method = "lm",
#                   formula = y ~ x,
#                   alpha = 0)+
#       annotate("text",
#                x = max(tax_level_data[[variable]], na.rm = TRUE),
#                y = max(tax_level_data[[response_variable]], na.rm = TRUE),
#                label = p_value_label,
#                # label = paste("p =", round(p_value, 3), sep = " "),
#                hjust = 1, vjust = 1, size = 10) +
#       annotate("text",
#                x = max(tax_level_data[[variable]], na.rm = TRUE),
#                y = max(tax_level_data[[response_variable]], na.rm = TRUE),
#                # label = bquote(R^2 == .(round(r2, 2))),
#                label = paste('R =', round(r, 2), sep = ' '),
#                hjust = 1, vjust = 3, size = 10) +
#       ggtitle(paste(genus_name, variable, sep = ' '))+
#       theme_classic()
#     print(plot)
#     
#     filename <- paste('../plots/env_vars_regressions_', response_variable, '/', str_to_lower(genus_name), '/', paste(genus_name, variable, "regression.png", sep = '_'), sep = '')
#     
#     print(filename)
#     
#     ggsave(filename, plot, height = 5, width = 5, dpi = 600)
#   }
#   
# }

#### General Regression Function ####
run_regressions_general <- function(genus_name,
                                    response_variable,
                                    vars = c("temp", "sal_psu", "phosphate_umol", "silicate_umol", "nitrate_umol", "din_umol", 'depth')){
  
  tax_level_data <- data_long %>% 
    filter(tax_name == genus_name, sample_type != 'ice_core')
  
  # Initialize empty dataframe to store results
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
  
  for (variable in vars) {
    cat("\n============ ", variable, " ============\n")
    
    subvar <- tax_level_data[[variable]]
    if (all(is.na(subvar)) || sd(subvar, na.rm = TRUE) == 0) {
      cat("No data or zero variance for", variable, "\n")
      next
    }
    
    model <- lm(as.formula(paste(response_variable, variable, sep = '~')), data = tax_level_data)
    smry <- summary(model)
    
    # Extract statistics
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
    
    # print(plot)
    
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

# for(genus in unique(data_long$tax_name)){
#   run_regressions_general(genus, 'absolute_bv')
# }
# 
# for(genus in unique(data_long$tax_name)){
#   run_regressions_general(genus, 'relative_bv')
# }

# run_regressions('Fragilaria')

