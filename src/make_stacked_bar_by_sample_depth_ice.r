library(tidyverse)
# library(RColorBrewer)
library(pals)

minimum_count <- 75 #50

surf_sample_depth <- 10 #m

data_raw <- read_csv('../results/ecotaxa_streamlined_for_NMDS.csv')%>%
  # filter(tax_name != 'Detritus')%>%
  mutate(in_box = factor(station >= 9 & station <= 252,
                         levels = c(TRUE, FALSE),
                         labels = c("Inside Box", "Outside Box")),
         # nmds_group = paste(ifelse(in_box == T, 'box', 'outside'), ice_class, sample_type, sep = '_'),
         nmds_group = paste(ice_class, sample_type, sep = '_'),
         depth = as.numeric(ifelse(sample_type == 'ctd', str_extract(unique_id, '(?<=depth_)[^_]+'), NA)),
         depthBin = factor(ifelse(is.na(depth), 'Ice Core',
                                  ifelse(depth <= 5, '1-5',
                                         ifelse(depth <= 10, '5-10',
                                                '10+'))),
                           levels = c('Ice Core', '1-5', '5-10', '10+'),
                           ordered = T))%>%
  filter(low_count_flag != T)%>%
  filter(station != 217) # Really wacky phaeocystis only station

#### Objects in Each Sample ####
sample_object_counts <- data_raw %>%
  group_by(sample_id, station, ice_class, sample_type, in_box)%>%
  summarize(total_objects = sum(count, na.rm=T),
            total_bv = sum(absolute_bv, na.rm=T))%>%
  mutate(mean_bv_per_object = total_bv / total_objects)

## Total BV in Sample by Number of Objects in Sample
sample_object_counts %>%
  ggplot(aes(x = total_objects,
             y = total_bv,
             color = ice_class,
             shape = in_box))+
  geom_point()+
  geom_vline(xintercept = minimum_count)+
  theme_classic()

## Mean BV per object by number of objects - no relationship(?) especially after 100 objects
ggplot(sample_object_counts,
       aes(x = total_objects,
           y = mean_bv_per_object,
           color = ice_class,
           shape = in_box))+
  geom_point()+
  geom_vline(xintercept = minimum_count)+ # formerly 100
  theme_classic()

## Mean BV per object histogram
ggplot(sample_object_counts,
       aes(x = mean_bv_per_object,
           fill = ice_class))+
  geom_histogram(bins = 100)+
  facet_wrap(in_box~ice_class, scale = 'free_y')+
  theme_classic()

## Total BV per Sample histogram
sample_object_counts%>%
  mutate(flag = ifelse(total_objects < minimum_count, T, F))%>%
  ggplot(.,
       aes(x = total_bv,
           fill = flag))+
  xlim(-0.01, .01)+
  geom_histogram(bins = 50)+
  facet_wrap(in_box~ice_class, scale = 'free_y')+
  theme_classic()

## Histogram of Object Counts per Sample
sample_object_counts%>%
  mutate(flag = ifelse(total_objects < minimum_count, T, F))%>%
  ggplot(aes(x = total_objects))+
  geom_histogram(aes(fill = flag), bins = 100)+
  geom_vline(xintercept = minimum_count)+
  theme_classic()+
  facet_wrap(in_box~ice_class, scale = 'free_y')

#### Continue on to make bar chart ####

lauderia <- data_raw %>%
  filter(tax_name == 'Lauderia')

genera_in_other <- data_raw%>%
  group_by(tax_name)%>%
  mutate(max_bv = max(relative_bv),
         otherFlag = ifelse(max(relative_bv) <= 0.1, T, F))%>%
  # filter(otherFlag == T)%>%
  select(tax_name, otherFlag, max_bv)%>%
  unique()
  
  
data <- data_raw%>%
  group_by(station)%>%
  mutate(
    #surf_sample_depth = min(depth, na.rm = T),
    depthCat = case_when(
           is.na(depth) ~ 'Ice Core',
           depth <= surf_sample_depth ~ 'Surface',
           depth > surf_sample_depth ~ 'DCM',
           TRUE ~ 'DEPTH ERROR FLAG'
           ))%>%
  ungroup()%>%
  group_by(station, depthCat)%>%
  mutate(station = case_when(
    n_distinct(sample_id) == 1 ~ as.numeric(station),
    n_distinct(sample_id) > 1 & sample_id == max(sample_id) ~ as.numeric(station) + 0.1,
    sample_id == 40 ~ 15.2,
    sample_id == 41 ~ 15.3,
    TRUE ~ as.numeric(station)))%>%
  ungroup()%>%
  group_by(tax_name)%>%
  mutate(tax_name = case_when(
    ## Other Category Generated Here
    # max(relative_bv) <= 0.1 ~ 'Other',
    max(relative_bv) <= 0.05 ~ 'Other',
    str_detect(tax_name, 'Unclassified Diatom Pennate') ~ 'Unclassified Diatom Pennate',
    str_detect(tax_name, 'Unclassified Diatom Centric') ~ 'Unclassified Diatom Centric',
    TRUE ~ tax_name
  ))%>%
  ungroup()%>%
  # mutate(tax_name = factor(tax_name, levels = tax_order))%>%
  group_by(sample_id, station, ice_class, in_box, sample_type, depthCat, tax_name) %>%
  summarize(absolute_bv = sum(absolute_bv, na.rm = TRUE),
            relative_bv = sum(relative_bv, na.rm = TRUE),
            relative_bv_noDetritus = sum(relative_bv_noDetritus, na.rm = T),
            object_count = sum(count),
            .groups = "drop")%>%
  mutate(
    ice_facet = case_when(
      ice_class == 'ice' ~ 'Consolidated Ice',
      ice_class == 'miz' ~ 'Marginal Ice Zone',
      ice_class == 'ow' ~ 'Open Water'),
    depth_facet = fct_recode(sample_type,
                             "Ice Core" = "ice_core",
                             'Water Column' = 'ctd'))%>%
  arrange(station)%>%
  filter(
    station - round(station) ==0 ## get rid of 0.1-0.3 station numbers - these clutter the plots
    )

#### Original Method for Colobar ####
# top_of_plot <- c('Other', 'Unclassified Dinoflagellate', 'Unclassified Diatom Centric',
#                  'Unclassified Diatom Pennate', 'Unclassified Diatom Chain')
# tax_order <- data %>%
#   group_by(tax_name)%>%
#   summarize(relbv = sum(relative_bv))%>%
#   ungroup()%>%
#   arrange(relbv)%>%
#   mutate(tax_name = factor(tax_name,
#                            levels = c(top_of_plot,
#                                       unique(tax_name[!tax_name %in% top_of_plot]))))%>%
#   arrange(tax_name)%>%
#   pull(tax_name)
# 
# 
# 
# 
# library(RColorBrewer)
# palette <- c('gray',
#              # brewer.pal(5, 'Pastel1'),
#              brewer.pal(6, 'Pastel1'),
#              brewer.pal(12, 'Paired')) #,
#              # brewer.pal(6, 'Dark2')) #,
# #              brewer.pal(4, 'Pastel2'),
# #              'gray') #'navy', 'goldenrod', 'gray')#
# # # palette <- rainbow(26)
# 
# # palette <- c(brewer.pal(12, 'Paired'),
# #              brewer.pal(6, 'Dark2'),
# #              brewer.pal(4, 'Pastel2'),
# #              'gray') #'navy', 'goldenrod', 'gray')#
# # # palette <- rainbow(26)
# 
# 
# fill_colors <- c(
#   setNames(palette, tax_order)
# )

#### New Colorbar Method ####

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
  rev(pals::tableau20()[-15])#[-c(15, 16)])
)


# Order: Other and Unidentified first, then alphabetical
tax_order <- c(
  "Other",
  "Unidentified Cell",
  'Unclassified Diatom Centric', "Unclassified Diatom Pennate",
  
  "Unclassified Diatom Chain", "Unclassified Dinoflagellate",
  
  # "Unclassified Diatom Centric Chain", "Unclassified Diatom Pennate Chain",
  # "Unclassified Diatom Pennate Single",
  
  "Asteroplanus", "Ceratiaceae", "Chaetoceros", "Cylindrotheca", "Detonula", "Diploneis",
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
  # select(unique_id, sample_id, station, tax_name, relative_bv, absolute_bv, tailGroupFlag)%>%
  select(sample_id, station, tax_name, relative_bv, absolute_bv, tailGroupFlag)%>%
  # set tax name = "Other" if tail group
  mutate(tax_name = case_when(
    tailGroupFlag == T ~ "Other",
    str_detect(tax_name, 'Unclassified Diatom Pennate') ~ 'Unclassified Diatom Pennate',
    str_detect(tax_name, 'Unclassified Diatom Centric') ~ 'Unclassified Diatom Centric',
    TRUE ~ tax_name
  ))%>%
  # within stations sum "Other" tax
  group_by(sample_id, station, tax_name)%>%
  summarize(relative_bv = sum(relative_bv),
            absolute_bv = sum(absolute_bv),
            .groups = 'drop')%>%
  mutate(orderFactor = factor(tax_name, levels = tax_order))


tax_order_final <- plotting_abundance %>%
  arrange(orderFactor)%>%
  pull(tax_name)%>%
  unique()

tax_order_final <- tax_order_final[order(match(tax_order_final, tax_order))]

# tax_order_final <- c("Other",
#                      "Unidentified Cell", "Unclassified Diatom Centric", "Unclassified Diatom Pennate", "Unclassified Diatom Chain",
#                      "Unclassified Dinoflagellate", "Ceratiaceae",
#                      "Chaetoceros", "Detonula", "Entomoneis", "Fragilaria", "Fragilariopsis",
#                      "Haslea", "Navicula", "Nitzschia", "Phaeocystis", "Pleurosigma", "Pseudo-nitzschia", "Thalassionema", "Thalassiosira", "Diploneis")


fill_colors <- setNames(palette[1:length(tax_order_final)], tax_order_final)

#### Surface Samples ####
surface_data <- data %>%
  filter(depthCat %in% c('Ice Core', 'Surface'),
         station != 300
         )%>%
  group_by(sample_id)%>%
  mutate(total_sample_object_count = sum(object_count, na.rm = T),
         ### FILTER BASED ON OBJECT COUNT
         relative_bv = ifelse(total_sample_object_count <= minimum_count,
                              0,
                              relative_bv))%>%
  ungroup()%>%
  mutate(ice_facet = ifelse(
    station %in% c(274, 275, 276),
    'OW Extreme BV',
    ice_facet
  ))

tax_NA <- surface_data%>%
  filter(!tax_name %in% tax_order_final)

# Create the plot
genus_relBV_bySample_plot <- surface_data%>%
  # group_by(tax_name)%>%
  # # group by tax_name and define tail groups as any taxon that has rel abundance < 5% at all stations
  # mutate(tailGroupFlag = ifelse(max(relative_bv) < 0.05, T, F),
  #        .group = 'drop')%>%
  # select(sample_id, station, tax_name, relative_bv, absolute_bv, tailGroupFlag, ice_facet, depth_facet)%>%
  # # set tax name = "Other" if tail group
  # mutate(tax_name = case_when(
  #   tailGroupFlag == T ~ "Other",
  #   str_detect(tax_name, 'Unclassified Diatom Pennate') ~ 'Unclassified Diatom Pennate',
  #   str_detect(tax_name, 'Unclassified Diatom Centric') ~ 'Unclassified Diatom Centric',
  #   TRUE ~ tax_name
  # ))%>%
  # # within stations sum "Other" tax
  # group_by(sample_id, station, tax_name, ice_facet, depth_facet)%>%
  # summarize(relative_bv = sum(relative_bv),
  #           absolute_bv = sum(absolute_bv),
  #           .groups = 'drop')%>%
  # # mutate(orderFactor = factor(tax_name, levels = tax_order))%>%
  mutate(tax_name = factor(tax_name, levels = tax_order_final))%>%
  arrange(as.numeric(station))%>%
  ggplot(.,
                                    aes(
                                      x = factor(station),
                                      y = relative_bv,
                                      fill = tax_name
                                    )) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(depth_facet ~ ice_facet, scales = 'free_x') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus')
genus_relBV_bySample_plot

ggsave('../plots/surface_bySample_all.png',
       genus_relBV_bySample_plot,
       width = 16, height = 10, dpi = 300)


# Absolute Biovolume Plot
genus_absBV_bySample_plot <- surface_data%>%
  filter(depth_facet != 'Ice Core')%>%
  # group_by(tax_name)%>%
  # # group by tax_name and define tail groups as any taxon that has rel abundance < 5% at all stations
  # mutate(tailGroupFlag = ifelse(max(relative_bv) < 0.05, T, F),
  #        .group = 'drop')%>%
  # select(sample_id, station, tax_name, relative_bv, absolute_bv, tailGroupFlag, ice_facet, depth_facet)%>%
  # # set tax name = "Other" if tail group
  # mutate(tax_name = case_when(
  #   tailGroupFlag == T ~ "Other",
  #   str_detect(tax_name, 'Unclassified Diatom Pennate') ~ 'Unclassified Diatom Pennate',
  #   str_detect(tax_name, 'Unclassified Diatom Centric') ~ 'Unclassified Diatom Centric',
  #   TRUE ~ tax_name
  # ))%>%
  # # within stations sum "Other" tax
  # group_by(sample_id, station, tax_name, ice_facet, depth_facet)%>%
  # summarize(relative_bv = sum(relative_bv),
  #           absolute_bv = sum(absolute_bv),
  #           .groups = 'drop')%>%
  # # mutate(orderFactor = factor(tax_name, levels = tax_order))%>%
  mutate(tax_name = factor(tax_name, levels = tax_order_final))%>%
  arrange(as.numeric(station))%>%
  ggplot(.,
         aes(
           x = factor(station),
           # y = relative_bv,
           y = absolute_bv,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(depth_facet ~ ice_facet, scales = 'free') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus')
genus_absBV_bySample_plot

ggsave('../plots/surface_bySample_absolute_bv.png',
       genus_absBV_bySample_plot,
       width = 16, height = 10, dpi = 300)

# Image Counts Plot
genus_images_bySample_plot <- surface_data%>%
  filter(depth_facet != 'Ice Core')%>%
  mutate(tax_name = factor(tax_name, levels = tax_order_final))%>%
  arrange(as.numeric(station))%>%
  ggplot(.,
         aes(
           x = factor(station),
           # y = absolute_bv,
           y = object_count,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(depth_facet ~ ice_facet, scales = 'free') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus')
genus_images_bySample_plot

ggsave('../plots/surface_bySample_images.png',
       genus_images_bySample_plot,
       width = 16, height = 10, dpi = 300)


#### Surface OW - inside box only
genus_relBV_bySample_OW_plot_insideBox <- surface_data%>%
  mutate(tax_name = factor(tax_name, levels = tax_order_final))%>%
  filter(ice_facet == 'Open Water',
         in_box == 'Inside Box')%>%
  ggplot(.,
         aes(
           x = factor(station),
           y = relative_bv,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  # facet_wrap(depth_facet ~ ice_facet, scales = 'free_x') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus', title = 'Open Water - Inside Box')
genus_relBV_bySample_OW_plot_insideBox

ggsave('../plots/surface_bySample_OW_insideBox.png',
       genus_relBV_bySample_OW_plot_insideBox,
       width = 16, height = 8, dpi = 300)

#### Surface OW - outside box only
genus_relBV_bySample_OW_plot_insideBox <- surface_data%>%
  mutate(tax_name = factor(tax_name, levels = tax_order_final))%>%
  filter(ice_facet == 'Open Water',
         in_box == 'Outside Box')%>%
  ggplot(.,
         aes(
           x = factor(station),
           y = relative_bv,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  # facet_wrap(depth_facet ~ ice_facet, scales = 'free_x') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus', title = 'Open Water - Outside Box')
genus_relBV_bySample_OW_plot_insideBox

ggsave('../plots/surface_bySample_OW_outsideBox.png',
       genus_relBV_bySample_OW_plot_insideBox,
       width = 16, height = 8, dpi = 300)

#### Surface OW All
genus_relBV_bySample_OW_plot <- surface_data%>%
  mutate(tax_name = factor(tax_name, levels = tax_order_final))%>%
  filter(ice_facet == 'Open Water')%>%
  ggplot(.,
         aes(
           x = factor(station),
           y = relative_bv,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  # facet_wrap(depth_facet ~ ice_facet, scales = 'free_x') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus', title = 'Open Water')
genus_relBV_bySample_OW_plot

ggsave('../plots/surface_bySample_OW.png',
       genus_relBV_bySample_OW_plot,
       width = 16, height = 8, dpi = 300)

## Surface Under Ice
genus_relBV_bySample_UI_plot <- surface_data%>%
  mutate(tax_name = factor(tax_name, levels = tax_order_final))%>%
  filter(ice_facet == 'Consolidated Ice',
         depth_facet == 'Water Column')%>%
  ggplot(.,
         aes(
           x = factor(station),
           y = relative_bv,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  # facet_wrap(depth_facet ~ ice_facet, scales = 'free_x') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus', title = 'Consolidated Ice')
genus_relBV_bySample_UI_plot

ggsave('../plots/surface_bySample_UI.png',
       genus_relBV_bySample_UI_plot,
       width = 16, height = 8, dpi = 300)

## Surface MIZ
genus_relBV_bySample_MIZ_plot <- surface_data%>%
  mutate(tax_name = factor(tax_name, levels = tax_order_final))%>%
  filter(ice_facet == 'Marginal Ice Zone',
         depth_facet == 'Water Column')%>%
  ggplot(.,
         aes(
           x = factor(station),
           y = relative_bv,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  # facet_wrap(depth_facet ~ ice_facet, scales = 'free_x') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus', title = 'Marginal Ice Zone')
genus_relBV_bySample_MIZ_plot

ggsave('../plots/surface_bySample_MIZ.png',
       genus_relBV_bySample_MIZ_plot,
       width = 16, height = 8, dpi = 300)

## Ice Core
# genus_relBV_bySample_IceCore_plot <- surface_data%>%
genus_relBV_bySample_IceCore_plot <-  data %>%
  filter(depth_facet == 'Ice Core')%>%
  group_by(tax_name)%>%
  ## if biovolume is less than 1% abundance 
  mutate(original_tax_name = tax_name,
         tax_name = ifelse(relative_bv <= 0.01, 'Other', tax_name))%>%
  ungroup()%>%
  mutate(tax_name = factor(tax_name, levels = tax_order))%>%
  group_by(sample_id, station, ice_class, ice_facet, depth_facet, in_box, sample_type, tax_name) %>%
  summarize(absolute_bv = sum(absolute_bv, na.rm = TRUE),
            relative_bv = sum(relative_bv, na.rm = TRUE),
            relative_bv_noDetritus = sum(relative_bv_noDetritus, na.rm = T),
            .groups = "drop")%>%
  arrange(station)%>%
  ggplot(.,
         aes(
           x = factor(station),
           y = relative_bv,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  # facet_wrap(depth_facet ~ ice_facet, scales = 'free_x') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus', title = 'Ice Core')
genus_relBV_bySample_IceCore_plot

ggsave('../plots/iceCore_bySample_IceCore.png',
       genus_relBV_bySample_IceCore_plot,
       width = 16, height = 8, dpi = 300)



#### DCM Samples ####
dcm_data <- data %>%
  filter(depthCat %in% c('Ice Core', 'DCM')) %>%
  group_by(tax_name)%>%
  mutate(original_tax_name = tax_name,
         tax_name = ifelse(relative_bv <= 0.01, 'Other', tax_name))%>%
  ungroup()%>%
  mutate(tax_name = factor(tax_name, levels = tax_order))%>%
  group_by(sample_id, station, ice_class, ice_facet, depth_facet, in_box, sample_type, tax_name) %>%
  summarize(absolute_bv = sum(absolute_bv, na.rm = TRUE),
            relative_bv = sum(relative_bv, na.rm = TRUE),
            relative_bv_noDetritus = sum(relative_bv_noDetritus, na.rm = T),
            object_count = sum(object_count, na.rm = T),
            .groups = "drop")%>%
  arrange(station)%>%
  group_by(sample_id)%>%
  mutate(total_sample_object_count = sum(object_count, na.rm = T),
         object_count_flag = ifelse(total_sample_object_count <= minimum_count,
                                    T, F),
         relative_bv = ifelse(total_sample_object_count <= minimum_count,
                              0,
                              relative_bv))%>%
  ungroup()

# Absolute Biovolume Plot
genus_absBV_bySample_plot <- dcm_data%>%
  filter(depth_facet != 'Ice Core')%>%
  mutate(tax_name = factor(tax_name, levels = tax_order))%>%
  arrange(as.numeric(station))%>%
  ggplot(.,
         aes(
           x = factor(station),
           # y = relative_bv,
           y = absolute_bv,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(depth_facet ~ ice_facet, scales = 'free') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus')
genus_absBV_bySample_plot

ggsave('../plots/dcm_bySample_absolute_bv.png',
       genus_absBV_bySample_plot,
       width = 16, height = 10, dpi = 300)


##Split out ice Facets ##
make_abs_bv_plot <- function(df) {
  filename <- paste('../plots/abs_bv_individual/',
                    df$sample_depth[1],
                    '_',
                    # df$ice_class[1],
                    df$ice_facet[1],
                    '_',
                    'abs_bv.png',
                    sep = '')
  
  plot <- ggplot(df, aes(
    x = factor(station),
    y = absolute_bv,
    fill = tax_name
  )) +
    geom_bar(stat = "identity", position = "stack") +
    # facet_wrap(depth_facet ~ ice_facet, scales = 'free') +
    facet_wrap(str_to_upper(sample_depth) ~ ice_facet)+
    scale_fill_manual(values = fill_colors) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = 'null') +
    labs(x = 'Station', y = 'Total Biovolume', fill = 'Genus')
  
  ggsave(filename,
         plot,
         width = 12, height = 5, dpi = 300)
  
  return(plot)
}

make_images_plot <- function(df) {
  filename <- paste('../plots/images_individual/',
                    df$sample_depth[1],
                    '_',
                    # df$ice_class[1],
                    df$ice_facet[1],
                    '_',
                    'number_of_images.png',
                    sep = '')
  
  plot <- ggplot(df, aes(
    x = factor(station),
    y = object_count,
    fill = tax_name
  )) +
    geom_bar(stat = "identity", position = "stack") +
    # facet_wrap(depth_facet ~ ice_facet, scales = 'free') +
    facet_wrap(str_to_upper(sample_depth) ~ ice_facet)+
    scale_fill_manual(values = fill_colors) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = 'null') +
    labs(x = 'Station', y = 'Total Images', fill = 'Genus')
  
  ggsave(filename,
         plot,
         width = 12, height = 5, dpi = 300)
  
  return(plot)
}

dcm_abs_bv_individual_plots <- dcm_data %>%
  filter(depth_facet != 'Ice Core')%>%
  mutate(tax_name = factor(tax_name, levels = tax_order),
         sample_depth = 'dcm')%>%
  arrange(as.numeric(station)) %>%
  group_by(ice_facet)%>%
  group_split()%>%
  lapply(make_abs_bv_plot)

dcm_images_individual_plots <- dcm_data %>%
  filter(depth_facet != 'Ice Core')%>%
  mutate(tax_name = factor(tax_name, levels = tax_order),
         sample_depth = 'dcm')%>%
  arrange(as.numeric(station)) %>%
  group_by(ice_facet)%>%
  group_split()%>%
  lapply(make_images_plot)

surf_abs_bv_individual_plots <- surface_data %>%
  filter(depth_facet != 'Ice Core')%>%
  mutate(tax_name = factor(tax_name, levels = tax_order),
         sample_depth = 'surface')%>%
  arrange(as.numeric(station)) %>%
  group_by(ice_facet)%>%
  group_split()%>%
  lapply(make_abs_bv_plot)

surf_images_individual_plots <- surface_data %>%
  filter(depth_facet != 'Ice Core')%>%
  mutate(tax_name = factor(tax_name, levels = tax_order),
         sample_depth = 'surface')%>%
  arrange(as.numeric(station)) %>%
  group_by(ice_facet)%>%
  group_split()%>%
  lapply(make_images_plot)


#### make wide dataframe for potential problem samples
lowCounts <- data %>%
  group_by(tax_name)%>%
  mutate(original_tax_name = tax_name,
         tax_name = ifelse(relative_bv <= 0.01, 'Other', tax_name))%>%
  ungroup()%>%
  mutate(tax_name = factor(tax_name, levels = tax_order))%>%
  group_by(sample_id, station, ice_class, ice_facet, depth_facet, depthCat, in_box, sample_type, tax_name) %>%
  summarize(absolute_bv = sum(absolute_bv, na.rm = TRUE),
            relative_bv = sum(relative_bv, na.rm = TRUE),
            relative_bv_noDetritus = sum(relative_bv_noDetritus, na.rm = T),
            object_count = sum(object_count, na.rm = T),
            .groups = "drop")%>%
  arrange(station)%>%
  group_by(sample_id)%>%
  mutate(total_sample_object_count = sum(object_count, na.rm = T),
         total_sample_bv = sum(absolute_bv, na.rm = T),
         object_count_flag = ifelse(total_sample_object_count <= minimum_count,
                                    T, F),
         relative_bv = ifelse(total_sample_object_count <= minimum_count,
                              0,
                              relative_bv))%>%
  ungroup()%>%
  filter(object_count_flag == T)

lowCounts_images_wide <- lowCounts %>%
  select(-absolute_bv, -relative_bv, -relative_bv_noDetritus, -object_count_flag)%>%
  pivot_wider(names_from = tax_name,
              values_from = object_count)

lowCounts_biovolume_wide <- lowCounts %>%
  select(-object_count, -relative_bv, -relative_bv_noDetritus, -object_count_flag)%>%
  pivot_wider(names_from = tax_name,
              values_from = absolute_bv)

lowCounts_meanBiovolume <- lowCounts %>%
  mutate(mean_object_biovolume = absolute_bv / object_count)

write_csv(lowCounts_images_wide, '../low_image_count_samples/image_counts_wide.csv')
write_csv(lowCounts_biovolume_wide, '../low_image_count_samples/absolute_bv_wide.csv')
write_csv(lowCounts_meanBiovolume, '../low_image_count_samples/all_data_tidy.csv')


# Image Counts Plot
genus_images_bySample_plot <- dcm_data%>%
  filter(depth_facet != 'Ice Core')%>%
  mutate(tax_name = factor(tax_name, levels = tax_order))%>%
  arrange(as.numeric(station))%>%
  ggplot(.,
         aes(
           x = factor(station),
           # y = absolute_bv,
           y = object_count,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(depth_facet ~ ice_facet, scales = 'free') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus')
genus_images_bySample_plot

ggsave('../plots/dcm_bySample_images.png',
       genus_images_bySample_plot,
       width = 16, height = 10, dpi = 300)



#### DCM OW - inside box only
dcm_OW_plot_insideBox <- dcm_data %>%
  mutate(tax_name = factor(tax_name, levels = tax_order))%>%
  filter(ice_facet == 'Open Water',
         in_box == 'Inside Box')%>%
  ggplot(.,
         aes(
           x = factor(station),
           y = relative_bv,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  # facet_wrap(depth_facet ~ ice_facet, scales = 'free_x') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus', title = 'Open Water - Inside Box')
dcm_OW_plot_insideBox

ggsave('../plots/dcm_bySample_OW_insideBox.png',
       dcm_OW_plot_insideBox,
       width = 16, height = 8, dpi = 300)

## DCM OW All
dcm_OW_plot <- dcm_data %>%
  mutate(tax_name = factor(tax_name, levels = tax_order))%>%
  filter(ice_facet == 'Open Water')%>%
  ggplot(.,
         aes(
           x = factor(station),
           y = relative_bv,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  # facet_wrap(depth_facet ~ ice_facet, scales = 'free_x') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus', title = 'Open Water')
dcm_OW_plot


ggsave('../plots/dcm_bySample_OW.png',
       dcm_OW_plot,
       width = 16, height = 8, dpi = 300)

#### DCM OW - outside box only
dcm_OW_plot_outsideBox <- dcm_data %>%
  mutate(tax_name = factor(tax_name, levels = tax_order))%>%
  filter(ice_facet == 'Open Water',
         in_box == 'Outside Box')%>%
  ggplot(.,
         aes(
           x = factor(station),
           y = relative_bv,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  # facet_wrap(depth_facet ~ ice_facet, scales = 'free_x') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus', title = 'Open Water - Outside Box')
dcm_OW_plot_outsideBox

ggsave('../plots/dcm_bySample_OW_outsideBox.png',
       dcm_OW_plot_outsideBox,
       width = 16, height = 8, dpi = 300)

## DCM Under Ice
dcm_bySample_UI_plot <- dcm_data%>%
  mutate(tax_name = factor(tax_name, levels = tax_order))%>%
  filter(ice_facet == 'Consolidated Ice',
         depth_facet == 'Water Column')%>%
  ggplot(.,
         aes(
           x = factor(station),
           y = relative_bv,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  # facet_wrap(depth_facet ~ ice_facet, scales = 'free_x') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus', title = 'Consolidated Ice')
dcm_bySample_UI_plot

ggsave('../plots/dcm_bySample_UI.png',
       dcm_bySample_UI_plot,
       width = 16, height = 8, dpi = 300)

## DCM MIZ
dcm_bySample_MIZ_plot <- dcm_data%>%
  mutate(tax_name = factor(tax_name, levels = tax_order))%>%
  filter(ice_facet == 'Marginal Ice Zone',
         depth_facet == 'Water Column')%>%
  ggplot(.,
         aes(
           x = factor(station),
           y = relative_bv,
           fill = tax_name
         )) +
  geom_bar(stat = "identity", position = "stack") +
  # facet_wrap(depth_facet ~ ice_facet, scales = 'free_x') +
  scale_fill_manual(values = fill_colors) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  # ggtitle(paste("Relative Abundance at", level, "level"))+
  labs(x = NULL, y = NULL, fill = 'Genus', title = 'Marginal Ice Zone')
dcm_bySample_MIZ_plot

ggsave('../plots/dcm_bySample_MIZ.png',
       dcm_bySample_MIZ_plot,
       width = 16, height = 8, dpi = 300)

