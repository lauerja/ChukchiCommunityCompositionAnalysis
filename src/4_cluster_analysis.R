library(tidyverse)
library(vegan)
library(pals)
library(dendextend)
library(multcompView)
library(rstatix)
library(ggpattern)
library(patchwork)

set.seed(42)

depth_of_surface_subsurface_split <- 10 #m

low_count_cutoff <- 75 # objects/sample

# Note: final paper always uses "all" samples, but intial analyses filtered in some different ways
samples_to_use <- 'all'
# samples_to_use <- 'subsurface'
# samples_to_use <- 'surface'
# samples_to_use <- 'surface_plusIce'

# PCoA dimensions (2 for easy plotting)
dimensions <- 2

# Optimal K derived from cluster evaluation script that computes gap statistic and silouette method
optimal_k <- 4

#### Create Directories ####
dir.create(paste0('../plots/', samples_to_use, '_samples/cluster_h_env_boxplots'), 
           recursive = TRUE, showWarnings = FALSE)
dir.create(paste0('../plots/', samples_to_use, '_samples/cluster_boxplots_with_stats'), 
           recursive = TRUE, showWarnings = FALSE)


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
             # TRUE ~ "Ice Core"),
             TRUE ~ "Core"),
           # levels = c('Ice Core', 'Surface', 'Subsurface'),
           levels = c('Core', 'Surface', 'Subsurface'),
           ordered = T),
         pcoa_group = case_when(
           ice_class == 'ice' ~ "Ice",
           ice_class == 'miz' ~ "MIZ",
           ice_class == 'ow' & in_box == "Inside Box" ~ "OW Inside Box",
           ice_class == 'ow' & in_box == "Outside Box" ~ "OW Outside Box",
           TRUE ~ 'ERROR: Group Not Found'
         ),
         low_count_flag = ifelse(total_objects_in_sample <= low_count_cutoff,
                                 T, F))%>%
  filter(low_count_flag ==F)%>%
  filter(station != 217) # Station removed - entirely Phaeocystis, clusters separately from all other stations


## Uncomment to save low count flagged samples
# low_count_flags <- data |> 
#   filter(low_count_flag == T) |> 
#   dplyr::select(unique_id, station, in_box, ice_class, total_objects_in_sample) |> 
#   unique() |> 
#   arrange(desc(total_objects_in_sample))
# 
# write_csv(low_count_flags, '../results/low_count_samples.csv')

sample_id_key <- data%>%
  select(sample_id, unique_id, station, in_box, ice_class, sample_type, pcoa_group, depth)%>% #, depthCat)%>%
  mutate(across(where(is.numeric), ~na_if(., -999)),
         cast = ifelse(sample_type == 'ice_core', 1,
                       str_extract(unique_id, '(?<=ctdCast_)\\d')),
         cast = as.integer(cast))%>%
  unique()%>%
  drop_na(sample_id)

env_data_bottle_file_all <- read.csv('../data/final_qc_bottle_file_cleanFlags.csv')

## Workaround to get lat, lon, line for ice core samples by station
## Ice Core sample numbers are not in bottle file, so add lat, lon, line, section by station cast first
## Then join expanded sample key to env_data_bottle file
sample_id_key_with_LatLonLineStation <- env_data_bottle_file_all%>%
  # filter(cast == 1)%>%
  select(station, cast, lat, lon, line, section)%>%
  unique()%>%
  right_join(., sample_id_key)

env_data_bottle_file <- env_data_bottle_file_all %>%
  right_join(., sample_id_key_with_LatLonLineStation)



# Read in environmental data initially compiled by Ali Palm and reformat to work with larger bottle file dataset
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

# Merge Ali's dataset with larger bottle file dataset
env_data_merged <- full_join(env_data_bottle_file, env_data_ali, by = 'sample_id', suffix = c('.ctd', '.ali'))%>%
  drop_na(station)

# Coalesce so overlapping data is merged properly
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

# Filter based on what you'd like to cluster - final paper always uses "all"
if(samples_to_use == 'all'){
  env_data_filtered <- env_data_rownamed
  
  data <- left_join(data, sampling_categories)
  
}else if(samples_to_use == 'subsurface'){
  env_data_filtered <- env_data_rownamed %>%
    filter(sampling_depth == 'Subsurface')
  
  data <- left_join(data, sampling_categories)%>%
    filter(sampling_depth == 'Subsurface')
  
}else if(samples_to_use == 'surface'){
  env_data_filtered <- env_data_rownamed %>%
    filter(sampling_depth == 'Surface')
  
  data <- left_join(data, sampling_categories) %>%
    filter(sampling_depth == 'Surface')
  
}else if(samples_to_use == 'surface_plusIce'){
  env_data_filtered <- env_data_rownamed %>%
    filter(sampling_depth == 'Ice Core' | sampling_depth == 'Surface')
  
  data <- left_join(data, sampling_categories) %>%
    filter(sampling_depth == 'Ice Core' | sampling_depth == 'Surface')
  
}else{
  errorCondition(paste('samples_to_use =', samples_to_use, 'is not recognized', sep = ' '))
}

env_data <- env_data_filtered %>%
  select(station,
         line,
         section,
         in_box,
         ice_class,
         sample_type,
         depth,
         temp,
         sal_psu,
         phosphate_umol,
         silicate_umol,
         nitrate_umol,
         din_umol
         )

#### All Data shared DFs ####
grouping_vars <- data %>%
  select(unique_id, sample_type, ice_class, sampling_depth, in_box, pcoa_group)%>%
  distinct()

pcoa_groups <- data %>%
  select(unique_id, pcoa_group, ice_class, sampling_depth)%>%
  distinct() %>%
  column_to_rownames(var = "unique_id") %>%
  pull(pcoa_group) %>%
  factor()

biovolume <- data %>%
  mutate(pcoa_group = paste(pcoa_group, in_box, sep = '_'))%>%
  select(unique_id, tax_name, relative_bv)%>%
  pivot_wider(names_from = tax_name,
              values_from = relative_bv,
              values_fill = list(relative_bv = 0))%>%
  column_to_rownames(var = "unique_id")%>%
  as.matrix()

#### All Data PCoA Run ####
# Bray–Curtis distance
dist_mat <- vegdist(biovolume, method = "bray")

## write out distance matrix for cluster evaluation without rerunning entire script
write.csv(as.matrix(dist_mat), '../results/bray_curtis_distance_matrix.csv')


# PCoA
pcoa_res <- cmdscale(dist_mat, k = dimensions, eig = TRUE)  # k = # axes

pcoa_df <- as.data.frame(pcoa_res$points) %>%
  rownames_to_column("unique_id") %>%
  left_join(grouping_vars, by = "unique_id")%>%
  mutate(group_extended = paste(pcoa_group, sampling_depth),
         group_extended = factor(group_extended,
                                 levels = c('Ice Core', 'Ice Surface', 'Ice Subsurface',
                                            'MIZ Surface', 'MIZ Subsurface',
                                            'OW Inside Box Surface', 'OW Inside Box Subsurface',
                                            'OW Outside Box Surface', 'OW Outside Box Subsurface'),
                                 ordered = T))

ef <- envfit(pcoa_res, env_data, perm = 999, na.rm = T)
ef_vectors <- as.data.frame(scores(ef, "vectors")) %>%
  rownames_to_column("variable")%>%
  rename(V1 = Dim1, V2 = Dim2)%>%
  filter(!variable %in% c('station',
                          'din_umol',
                          'silicate_umol'))

pcoa_plot <- ggplot(pcoa_df, 
                    aes(
                      V1,
                      V2,
                      color = pcoa_group)) +
  geom_point(size = 5, aes(shape = group_extended,)) +
  stat_ellipse(aes(color = pcoa_group, group = pcoa_group),
               geom = "polygon", type = "t", alpha = 0) +
  scale_shape_manual(values = c('Ice Core' = 10,
                                'Ice Surface' = 16,
                                'Ice Subsurface' = 1,
                                'MIZ Surface' = 17,
                                'MIZ Subsurface' = 2,
                                'OW Inside Box Surface' = 15,
                                'OW Inside Box Subsurface' = 0,
                                'OW Outside Box Surface' = 18,
                                'OW Outside Box Subsurface' = 5))+
  scale_color_manual(values = c('red2', 'goldenrod', 'dodgerblue', 'darkorchid'))+
  theme_minimal() +
  geom_segment(data = ef_vectors,
               aes(x = 0, y = 0, xend = V1, yend = V2),
               arrow = arrow(length = unit(0.2, "cm")),
               inherit.aes = FALSE) +
  geom_text(data = ef_vectors,
            aes(x = V1, y = V2, label = variable),
            color = "black", vjust = -0.5)+
  labs(x = paste0("PCoA1 (", round(pcoa_res$eig[1] / sum(pcoa_res$eig) * 100, 1), "%)"),
       y = paste0("PCoA2 (", round(pcoa_res$eig[2] / sum(pcoa_res$eig) * 100, 1), "%)"))
pcoa_plot

ggsave(paste('../plots/', samples_to_use, '_samples/pcoa.png', sep = ''),
       pcoa_plot,
       width = 8,
       height = 6,
       dpi = 600)


### Same PCOA as above but with filled circles (not distinct shapes)
# ggplot(pcoa_df, aes(V1, V2, color = pcoa_group)) +
#   geom_point(size = 3) +
#   stat_ellipse(aes(fill = pcoa_group, group = pcoa_group),
#                geom = "polygon", type = "t", alpha = 0.2, color = NA) +
#   geom_segment(data = ef_vectors,
#                aes(x = 0, y = 0, xend = V1, yend = V2),
#                arrow = arrow(length = unit(0.2, "cm")),
#                inherit.aes = FALSE) +
#   geom_text(data = ef_vectors,
#             aes(x = V1, y = V2, label = variable),
#             color = "black", vjust = -0.5)+
#   theme_minimal() +
#   labs(x = paste0("PCoA1 (", round(pcoa_res$eig[1] / sum(pcoa_res$eig) * 100, 1), "%)"),
#        y = paste0("PCoA2 (", round(pcoa_res$eig[2] / sum(pcoa_res$eig) * 100, 1), "%)"))

#### HCLUST (Average Linkages Method) ####
# Cluster dist_mat created above
hc <- hclust(dist_mat, method = "average")

# Create dendrogram
dend <- as.dendrogram(hc)

# Cut tree into clusters
k <- optimal_k
clustering <- cutree(hc, k = k)

# reorder dendrogram to ensure clusters are in order
dend <- reorder(dend, wts = clustering, agglo.FUN = mean)

dend_colored <- color_branches(dend, k = k, col = scales::hue_pal()(k)) %>%
  set("branches_lwd", 0.5) %>%
  set("labels_cex", 0.7)

# Convert to ggdend object for plotting and saving
dend_data <- as.ggdend(dend_colored)

label_df <- dend_data$labels%>%
  mutate(label = str_extract(label, "(?<=station_)\\d{2,3}"))
y_max    <- max(dend_data$segments$yend, na.rm = TRUE)
label_space <- 0.15 * y_max             

dend_plot <- ggplot(dend_data, labels = FALSE) +
  geom_text(data = label_df,
            aes(x = x, y = -0.01 * y_max, label = label),
            angle = 90,
            # angle = 45,
            hjust = 1,
            # vjust = 1, 
            size = 2.5, color = "black",
            inherit.aes = FALSE) +
  # scale_y_continuous(limits = c(-label_space, NA),
  #                    breaks = scales::pretty_breaks(),
  #                    expand = expansion(mult = c(0, 0.02))) +
  labs(y = "Height (Bray-Curtis Distance)", x = NULL) +
  theme_classic() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x = element_blank(),
        text = element_text(size = 12),
        panel.background = element_rect(fill = "transparent", color = NA),
        plot.background = element_rect(fill = "transparent", color = NA),
        legend.background = element_rect(fill = "transparent", color = NA),
        legend.box.background = element_rect(fill = "transparent", color = NA))

dend_plot

ggsave(paste0('../plots/', samples_to_use, '_samples/dendrogram.png'),
       dend_plot, width = 24, height = 6, dpi = 600)

# # Plot
# plot(dend_colored,
#      ylab = "Height (Bray-Curtis Distance)")
# 
# dev.off()

# Add clusters to df
pcoa_df$cluster <- factor(clustering[pcoa_df$unique_id])

# Plot clusters
hclust_pcoa_plot <- ggplot(pcoa_df,
                           aes(V1,
                               V2,
                               shape = group_extended,
                               # shape = pcoa_group,
                               # shape = sampling_depth,
                               color=cluster)) +
  geom_point(size=5, aes(shape = group_extended)) +
  stat_ellipse(aes(group=cluster, color=cluster), alpha=0.75) +
  scale_shape_manual(values = c('Ice Core' = 10,
                                'Ice Surface' = 16,
                                'Ice Subsurface' = 1,
                                'MIZ Surface' = 17,
                                'MIZ Subsurface' = 2,
                                'OW Inside Box Surface' = 15,
                                'OW Inside Box Subsurface' = 0,
                                'OW Outside Box Surface' = 18,
                                'OW Outside Box Subsurface' = 5))+
  theme_minimal() +
  labs(
    # title = paste("PCoA: Hierarchical Clusters k =", k),
       x = paste0("PCoA1 (", round(pcoa_res$eig[1] / sum(pcoa_res$eig) * 100, 1), "%)"),
       y = paste0("PCoA2 (", round(pcoa_res$eig[2] / sum(pcoa_res$eig) * 100, 1), "%)"))

hclust_pcoa_plot

ggsave(paste('../plots/', samples_to_use, '_samples/pcoa_clusters.png', sep = ''),
       hclust_pcoa_plot,
       width = 8,
       height = 6,
       dpi = 600)

#### Cluster PCOA Faceted by Cluster ####
faceted_pcoa_plot <- ggplot(pcoa_df, 
                            aes(
                              V1,
                              V2,
                              color = pcoa_group)) +
  geom_point(size = 3, aes(shape = group_extended))+
  stat_ellipse(aes(group=cluster), alpha=0.75, color = 'black') +
  scale_shape_manual(values = c('Ice Core' = 10,
                                'Ice Surface' = 16,
                                'Ice Subsurface' = 1,
                                'MIZ Surface' = 17,
                                'MIZ Subsurface' = 2,
                                'OW Inside Box Surface' = 15,
                                'OW Inside Box Subsurface' = 0,
                                'OW Outside Box Surface' = 18,
                                'OW Outside Box Subsurface' = 5))+
  scale_color_manual(values = c('red2', 'goldenrod', 'dodgerblue', 'darkorchid'))+
  theme_minimal() +
  labs(x = paste0("PCoA1 (", round(pcoa_res$eig[1] / sum(pcoa_res$eig) * 100, 1), "%)"),
       y = paste0("PCoA2 (", round(pcoa_res$eig[2] / sum(pcoa_res$eig) * 100, 1), "%)"))+
  facet_wrap(~cluster)
faceted_pcoa_plot

ggsave(paste('../plots/', samples_to_use, '_samples/pcoa_clusters_faceted.png', sep = ''),
       faceted_pcoa_plot,
       width = 12,
       height = 8,
       dpi = 600)

#### Sample Type Bar Chart ####
cluster_env <- left_join(pcoa_df, env_data_withID)%>%
  mutate(`Sample Type` = case_when(
    group_extended == 'Ice Core' ~ 'Ice Core',
    pcoa_group == 'Ice' & group_extended != 'Ice Core' ~ 'Under Ice',
    TRUE ~ pcoa_group
  ),
  `Sample Type` = factor(`Sample Type`, levels = c('Ice Core', 'Under Ice', 'MIZ', 'OW Inside Box', 'OW Outside Box')))

hclust_sample_types_bar <- ggplot(cluster_env,
                                  aes(
                                    x = cluster,
                                    fill = `Sample Type`
                                    ))+
  geom_bar(position = 'dodge')+
  scale_fill_manual(values = c('pink', 'red2', 'goldenrod', 'dodgerblue', 'darkorchid'))+
  theme_classic()+
  ggtitle('Hierarchical Clustering, Average Linkages Method')+
  ylab('Number of Samples')+
  xlab('Cluster')
hclust_sample_types_bar

ggsave(paste('../plots/', samples_to_use, '_samples/cluster_sample_types.png', sep = ''),
       hclust_sample_types_bar,
       width = 8,
       height = 6,
       dpi = 600)

## Bar Chart with patterns for Depth ##

# Using ggpattern package here for bar patterns
hclust_sample_types_bar_patterned <- cluster_env %>%
  mutate(sampling_depth = fct_recode(sampling_depth, "Surface" = "Core"))%>%
  ggplot(.,
         aes(
           x = cluster,
           fill = `Sample Type`,
           color = `Sample Type`,
           pattern = sampling_depth
         )) +
  geom_bar_pattern(
    # position = 'dodge',
    position = position_dodge2(preserve = "single"),
    pattern_fill = 'white',
    pattern_colour = 'white',
    pattern_density = 0.1,
    pattern_spacing = 0.025,
    # colour = 'black'          # bar outlines help patterns read cleanly
  ) +
  scale_fill_manual(values = c('pink', 'red2', 'goldenrod', 'dodgerblue', 'darkorchid')) +
  scale_color_manual(values = c('pink', 'red2', 'goldenrod', 'dodgerblue', 'darkorchid')) +
  # scale_pattern_manual(values = c('none', 'stripe', 'crosshatch', 'circle')) +
  scale_pattern_manual(values = c('none', 'stripe')) +
  theme_classic() +
  labs(x = "Cluster",
       y = "Number of Samples",
       fill = "Sample Type",
       pattern = 'Sample Depth') +
  guides(fill = guide_legend(override.aes = list(pattern = "none")))+
  theme(text = element_text(size = 14),
        panel.background = element_rect(fill = "transparent", color = NA),
        plot.background = element_rect(fill = "transparent", color = NA),
        legend.background = element_rect(fill = "transparent", color = NA),
        legend.box.background = element_rect(fill = "transparent", color = NA))

hclust_sample_types_bar_patterned

ggsave(paste('../plots/', samples_to_use, '_samples/cluster_sample_types_pattern.png', sep = ''),
       hclust_sample_types_bar_patterned,
       width = 8,
       height = 6,
       dpi = 600)

#### Save Barchart as Final Figure ####


ggsave('../plots/final_figs/cluster_analysis_barchart.png',
       hclust_sample_types_bar_patterned,
       width = 8,
       height = 6,
       dpi = 600)

#### Boxplots of EnvVars by Cluster - NO STATS ####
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

hclust_boxplot <- function(df, var, title){
  # filename <- paste('../plots/cluster_h_env_boxplots/', var, '.png', sep = '')
  filename <- paste('../plots/', samples_to_use, '_samples/cluster_h_env_boxplots/', var, '.png', sep = '')
  print(filename)
  
  plot <- ggplot(df,
                 aes(
                   x = cluster,
                   y = .data[[var]]))+
    geom_boxplot()+
    geom_jitter()+
    theme_classic()+
    ggtitle(title)
  
  ggsave(filename, plot)
  
  return(plot)
}

for(i in seq_along(vars)){
  hclust_boxplot(cluster_env, vars[i], bquote(.(titles[i])))
}

#### Statistics Functions ####
get_welch_table_with_gh <- function(metric, data, group = "group"){
  data <- drop_na(data, metric) ## drop na values in metric evaluated
  
  formula <- as.formula(paste(metric, '~', group))
  
  welch_p_value <- welch_anova_test(data, formula)$p
  
  games_howell <- games_howell_test(data, formula) %>%
    mutate(metric = `.y.`, 
           p_adj = `p.adj`,
           welch_p = welch_p_value,
           .keep = 'unused')
  
  return(games_howell)
}

#### Boxplots with Statistical Annotation ####
set.seed(42)

boxplot_with_significance_annotation <- function(df, var, title, group = 'cluster'){
  filename <- paste('../plots/', samples_to_use,'_samples/cluster_boxplots_with_stats/cluster_', var, '.png', sep = '')
  print(filename)
  
  # df <- drop_na(df, !!sym(var))
  
  
  ## Anova, Shapiro, and Levene Tests
  
  formula <- as.formula(paste(var, '~', group))
  
  aov_res <- aov(formula, data = df)
  
  # Get ANOVA p-value (first row, last column)
  aov_p <- summary(aov_res)[[1]][["Pr(>F)"]][1]
  
  # # Get Shapiro-Wilk p-value to test normality
  shapiro_p <- shapiro.test(residuals(aov_res))$p.value
  print(paste('Shapiro P = ', round(shapiro_p, 5), sep = ''))
  
  # Levene Test for Heteroskedacity
  levene_p <- levene_test(df, formula)$p
  print(paste('Levene P = ', round(levene_p, 5), sep = ''))
  
  stats_table <- get_welch_table_with_gh(var, df, group)
  
  p_vector <- setNames(stats_table$p_adj, 
                       paste(stats_table$group1, stats_table$group2, sep = "-"))
  
  stats_test = "Welch\'s ANOVA with Post-Hoc Games-Howell Test"
  p_value = round(unique(stats_table$welch_p), 4)
  message(paste("Using", stats_test))
  message(paste("Welch\'s ANOVA p-value:", p_value))
  
  ## Y positions for annotation
  y_positions <- df %>%
    group_by(cluster) %>%
    summarise(
      y_pos = max(.data[[var]], na.rm = TRUE),
      .groups = 'drop'
    )
  
  ## Actual letter annotations
  letters_df <- multcompLetters(p_vector, threshold = 0.05)
  letters_df <- data.frame(
    cluster = names(letters_df$Letters),
    letter = letters_df$Letters,
    stringsAsFactors = FALSE
  )%>%
    left_join(., y_positions)
  
  print(letters_df)
  
  y_range <- df %>%
    summarise(
      y_max = max(.data[[var]], na.rm = TRUE),
      y_min = min(.data[[var]], na.rm = TRUE)
    )%>%
    # Have to make the range increase ± ambivalent because longitude is in negative deg east
    mutate(y_max = y_max + 0.05 * abs(y_max - y_min))
  
  plot <- ggplot(df,
                 aes(
                   x = cluster,
                   y = .data[[var]]
                   ))+
    geom_boxplot(alpha = 0)+
    geom_jitter(aes(
      color = `Sample Type`,
      shape = sampling_depth),
      alpha = 0.5)+
    # geom_violin(alpha = 0)+
    scale_color_manual(values = c('pink', 'red2', 'goldenrod', 'dodgerblue', 'darkorchid'))+
    geom_text(data = letters_df, 
              aes(x = cluster, y = y_pos, label = letter),
              vjust = -0.5, 
              size = 5, 
              fontface = "bold") +
    coord_cartesian(ylim = c(y_range$y_min[[1]],
                             y_range$y_max[[1]]))+
    labs(x = 'Cluster',
         y = title,
         color = 'Sample Type',
         shape = 'Sample Depth')+
    theme_classic() +
    theme(text = element_text(size = 11),
          panel.background = element_rect(fill = "transparent", color = NA),
          plot.background = element_rect(fill = "transparent", color = NA),
          legend.background = element_rect(fill = "transparent", color = NA),
          legend.box.background = element_rect(fill = "transparent", color = NA)
    )
  
  # plot(plot) # Turn on to plot all
  ggsave(filename, plot)
  
  return(plot)
}

# Test Plots
# boxplot_with_significance_annotation(cluster_env, vars[[1]], paste(bquote(.(titles[[1]])), 'Hierarchical Clusters TEST'))
# boxplot_with_significance_annotation(cluster_env, "sal_psu", paste("Salinity", 'Hierarchical Clusters TEST'))

## Run for all variables
boxplots_list <- list()
for(j in seq_along(vars)){
  boxplots_list[[j]] <- boxplot_with_significance_annotation(cluster_env,
                                                             vars[[j]],
                                                             bquote(.(titles[[j]])))
}

#### Finalized Boxplots for Figs using Patchwork ####

# Figure 15 lat/lon boxplot 2 panel
box_lat <- boxplots_list[[1]]+
  theme(legend.position = 'none')
box_lon <- boxplots_list[[2]] 

box_lat_lon <- box_lat + box_lon +
  plot_annotation(tag_levels = 'A')
box_lat_lon

ggsave('../plots/final_figs/cluster_lat_lon_boxplot.png',
       box_lat_lon,
       width = 7.5,
       height = 5,
       dpi = 600)

# Figure 16 TS boxplot 2 panel
box_temp <- boxplots_list[[6]]+
  theme(legend.position = 'none')
box_sal <- boxplots_list[[7]] 

box_temp_sal <- box_temp + box_sal +
  plot_annotation(tag_levels = 'A')
box_lat_lon

ggsave('../plots/final_figs/cluster_temp_sal_boxplot.png',
       box_temp_sal,
       width = 7.5,
       height = 5,
       dpi = 600)

# Figure 17 DIN, PO4, SiO4
box_din <- boxplots_list[[15]]+
  theme(legend.position = 'none')
box_sio4 <- boxplots_list[[10]]+
  theme(legend.position = 'none')
box_po4 <- boxplots_list[[11]]

box_nuts <- box_din + box_sio4 + box_po4 +
  plot_annotation(tag_levels = 'A')
box_nuts

ggsave('../plots/final_figs/cluster_nutrients_boxplot.png',
       box_nuts,
       width = 10,
       height = 5,
       dpi = 600)

# Figure S2 Chlorophyll

box_chl <- boxplots_list[[4]]
ggsave('../plots/final_figs/cluster_chla_boxplot.png',
       box_chl,
       width = 5,
       height = 5,
       dpi = 600)


#### Community Composition Barcharts by Cluster ####

palette <- c(
  'gray', 'gray4',
  rev(pals::tableau20()[-15])#[-c(15, 16)])
)

clustering_data <- cluster_env %>%
  select(unique_id, cluster)

# Order: Other and Unidentified first, then alphabetical
tax_order <- c(
  "Other",
  "Unidentified Cell",
  'Unclassified Diatom Centric', "Unclassified Diatom Pennate",
  
  "Unclassified Diatom Chain", "Alexandrium", #"Unclassified Dinoflagellate",
  
  # "Unclassified Diatom Centric Chain", "Unclassified Diatom Pennate Chain",
  # "Unclassified Diatom Pennate Single",
  
  "Asteroplanus", "Ceratiaceae", "Ceratoneis", "Chaetoceros", "Cylindrotheca", "Detonula",
  "Diploneis", "Entomoneis", "Fragilaria", "Fragilariopsis", "Gyrosigma", "Haslea",
  "Lauderia", "Melosira", "Navicula", "Nitzschia", "Odontella",
  "Phaeocystis", "Pinnularia", "Pleurosigma", "Pseudo-nitzschia", "Thalassionema",
  "Thalassiosira")

plotting_abundance <- data %>%
  ungroup() %>%
  group_by(tax_name) %>%
  # group by tax_name and define tail groups as any taxon that has rel abundance < 5% at all stations
  mutate(tailGroupFlag = ifelse(max(relative_bv) < 0.05, TRUE, FALSE)) %>%
  ungroup() %>%
  select(unique_id, sample_id, station, sampling_depth, ice_class, tax_name, relative_bv, absolute_bv, tailGroupFlag) %>%
  # set tax name = "Other" if tail group
  mutate(tax_name = case_when(
    tailGroupFlag == TRUE ~ "Other",
    str_detect(tax_name, 'Unclassified Diatom Pennate') ~ 'Unclassified Diatom Pennate',
    str_detect(tax_name, 'Unclassified Diatom Centric') ~ 'Unclassified Diatom Centric',
    TRUE ~ tax_name
  )) %>%
  # within stations sum "Other" tax
  group_by(unique_id, sample_id, station, sampling_depth, ice_class, tax_name) %>%
  summarize(
    relative_bv = sum(relative_bv),
    absolute_bv = sum(absolute_bv),
    .groups = 'drop'
  ) %>%
  mutate(orderFactor = factor(tax_name, levels = tax_order))

tax_order_final <- plotting_abundance %>%
  arrange(orderFactor) %>%
  pull(tax_name) %>%
  unique() %>%
  union("Diploneis")

tax_order_final <- tax_order_final[order(match(tax_order_final, tax_order))]

fill_colors <- setNames(palette[1:length(tax_order_final)], tax_order_final)

# barchart <- data %>%
barchart_data <- plotting_abundance%>%
  mutate(tax_name = factor(tax_name, levels = tax_order_final, ordered = T))%>%
  right_join(clustering_data)%>%
  group_by(station, cluster)%>%
  mutate(modifier = sample_id - min(sample_id),
         station_mod = station + 0.1 * modifier)%>%
  ungroup()%>%
  arrange(as.numeric(sample_id), desc(tax_name))%>%
  filter(
    station_mod - round(station_mod) ==0 ## get rid of 0.1-0.3 station numbers - these clutter the plots
  ) %>%
  mutate(cluster_name = paste('Cluster', cluster, sep = ' '))

barchart <- barchart_data %>%
  ggplot(.,
         aes(
           x = factor(station_mod), #factor(sample_id),
           y = relative_bv,
           group = sample_id,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  # facet_wrap(~cluster, scales = 'free_x') +
  # facet_wrap(~cluster, scales = 'free_x', ncol=1)+
  facet_wrap(~cluster_name, scales = 'free_x', ncol=1)+
  scale_fill_manual(values = fill_colors) +
  # scale_x_discrete(guide = guide_axis(n.dodge = 2))+
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(text = element_text(size = 12), legend.position = 'bottom',
        panel.background = element_rect(fill = "transparent", color = NA),
        plot.background = element_rect(fill = "transparent", color = NA),
        legend.background = element_rect(fill = "transparent", color = NA),
        legend.box.background = element_rect(fill = "transparent", color = NA)
  )+
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = NULL)
barchart

ggsave(paste('../plots/', samples_to_use, '_samples/cluster_analysis_hierarchicalAverage.png', sep = ''),
       barchart,
       width = 8.5,
       height = 11,
       dpi = 600)

#### Patchwork Plot combining individual barcharts panel letters ####
generic_bar <- function (dataframe){
  bar <- ggplot(dataframe,
               aes(
                 x = factor(station_mod), #factor(sample_id),
                 y = relative_bv,
                 group = sample_id,
                 fill = tax_name
               )) +
    geom_bar(stat = "identity", position = "stack") +
    facet_wrap(~cluster_name, scales = 'free_x', ncol=1)+
    scale_fill_manual(values = fill_colors) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    theme(text = element_text(size = 11), legend.position = 'none',
          panel.background = element_rect(fill = "transparent", color = NA),
          plot.background = element_rect(fill = "transparent", color = NA),
          legend.background = element_rect(fill = "transparent", color = NA),
          legend.box.background = element_rect(fill = "transparent", color = NA)
    )+
    labs(x = NULL, y = NULL, fill = NULL)
  return(bar)
}

clus1_bar <- barchart_data %>%
  filter(cluster == 1)%>%
  generic_bar(.)
clus1_bar

clus2_bar <- barchart_data %>%
  filter(cluster == 2)%>%
  generic_bar(.) #+
  # scale_x_discrete(guide = guide_axis(n.dodge = 2)) #+
  # theme(legend.position = 'bottom')
clus2_bar

clus3_bar <- barchart_data %>%
  filter(cluster == 3)%>%
  generic_bar(.)
clus3_bar

clus4_bar <- barchart_data %>%
  filter(cluster == 4)%>%
  generic_bar(.)
clus4_bar

bar_patchwork <- (clus1_bar + labs(tag = "A") + clus3_bar + labs(tag = "C") + clus4_bar + labs(tag = "D")) /
  (clus2_bar + labs(tag = "B"))+
  # plot_annotation(tag_levels = 'A')+ 
  theme(legend.position = 'bottom')
bar_patchwork

ggsave('../plots/final_figs/cluster_analysis_panelsLabelled.png',
       bar_patchwork,
       width = 11,
       height = 8.5,
       dpi = 600)
