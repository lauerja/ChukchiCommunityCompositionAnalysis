library(tidyverse)
library(pals)
library(patchwork)

minimum_count <- 75 #50

surf_sample_depth <- 10 #m

dir.create('../plots/stacked_bar_plots', recursive = TRUE, showWarnings = FALSE)
dir.create('../plots/final_figs', recursive = TRUE, showWarnings = FALSE)

#### Read in Data ####
data_raw <- read_csv('../results/ecotaxa_streamlined_for_pcoa.csv')%>%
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
  
data <- data_raw%>%
  group_by(station)%>%
  mutate(
    depthCat = case_when(
           is.na(depth) ~ 'Ice Core',
           depth <= surf_sample_depth ~ 'Surface',
           depth > surf_sample_depth ~ 'Subsurface',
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
      ice_class == 'ice' ~ 'Under Ice',
      ice_class == 'miz' ~ 'MIZ',
      ice_class == 'ow' ~ 'Open Water'),
    depth_facet = fct_recode(sample_type,
                             "Ice Core" = "ice_core",
                             'Water Column' = 'ctd'))%>%
  arrange(station)%>%
  filter(
    station - round(station) ==0 ## get rid of 0.1-0.3 station numbers - these clutter the plots
    )

#### Set Color Palette and Order Genera for Colorbar ####
palette <- c(
  'gray', 'gray4',
  rev(pals::tableau20()[-15])#[-c(15, 16)])
)

# Order: Other and Unidentified first, then alphabetical
tax_order <- c(
  "Other",
  "Unidentified Cell",
  'Unclassified Diatom Centric', "Unclassified Diatom Pennate",
  
  "Unclassified Diatom Chain", "Alexandrium", #"Unclassified Dinoflagellate",
  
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

fill_colors <- setNames(palette[1:length(tax_order_final)], tax_order_final)

#### Generic Plotting Function for a Single Ice/Depth Category ####
make_stacked_bar_plot <- function(df, ice, depth, box_status){
  title <- case_when(
    depth == 'Ice Core' ~ 'Ice Core',
    ice == 'Under Ice' ~ paste(ice, depth),
    ice == 'MIZ' ~ paste(ice, depth),
    ice == 'Open Water' ~ paste(ice, box_status, depth)
  )
  
  filename <- case_when(
    depth == 'Ice Core' ~ 'iceCore_stackedBar.png',
    depth == 'Surface' & ice == 'Under Ice' ~ 'iceSurface_stackedBar.png',
    depth == 'Subsurface' & ice == 'Under Ice' ~ 'iceSubsurface_stackedBar.png',
    depth == 'Surface' & ice == 'MIZ' ~ 'mizSurface_stackedBar.png',
    depth == 'Subsurface' & ice == 'MIZ' ~ 'mizSubsurface_stackedBar.png',
    depth == 'Surface' & ice == 'Open Water' & box_status == 'Inside Box' ~ 'owSurface_insideBox_stackedBar.png',
    depth == 'Surface' & ice == 'Open Water'& box_status == 'Outside Box' ~ 'owSurface_outsideBox_stackedBar.png',
    depth == 'Subsurface' & ice == 'Open Water' & box_status == 'Inside Box' ~ 'owSubsurface_insideBox_stackedBar.png',
    depth == 'Subsurface' & ice == 'Open Water'& box_status == 'Outside Box' ~ 'owSubsurface_outsideBox_stackedBar.png'
  )
  
  plot <- df %>%
    mutate(tax_name = factor(tax_name, levels = tax_order_final))%>%
    filter(ice_facet == ice, 
           depthCat == depth,
           in_box == box_status,
           # Filter here drops any empty stations (usually caused by detritus being the only object present)
           relative_bv > 0)%>%
    # Add back in dropped genera so the legend fills properly
    complete(station, tax_name, fill = list(relative_bv = 0)) %>%
    ggplot(.,
           aes(
             x = factor(station),
             y = relative_bv,
             fill = tax_name
           )) +
    geom_bar(stat = "identity", position = "stack") +
    # Every plot gets the full legend
    scale_fill_manual(values = fill_colors, limits = tax_order_final, drop = FALSE)+
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = NULL, y = NULL, fill = NULL,
         title = title)+
    theme(text = element_text(size = 12),
          panel.background = element_rect(fill = "transparent", color = NA),
          plot.background = element_rect(fill = "transparent", color = NA),
          legend.background = element_rect(fill = "transparent", color = NA),
          legend.box.background = element_rect(fill = "transparent", color = NA))
  
  ggsave(paste("../plots/stacked_bar_plots/", filename, sep = ''),
         plot,
         height = 5,
         width = 11,
         dpi = 600)
  
  return(plot)
}

#### Ice Core ####
iceCore <- make_stacked_bar_plot(data, 'Under Ice', 'Ice Core', 'Inside Box')
iceCore

#### Surface ####
surf_ice <- make_stacked_bar_plot(data, 'Under Ice', 'Surface', "Inside Box")
surf_miz <- make_stacked_bar_plot(data, 'MIZ', 'Surface', "Inside Box")
surf_owBox <- make_stacked_bar_plot(data, 'Open Water', 'Surface', 'Inside Box')
surf_owNot <- make_stacked_bar_plot(data, 'Open Water', 'Surface', 'Outside Box')

#### Subsurface ####
dcm_ice <- make_stacked_bar_plot(data, 'Under Ice', 'Subsurface', "Inside Box")
dcm_miz <- make_stacked_bar_plot(data, 'MIZ', 'Subsurface', "Inside Box")
dcm_owBox <- make_stacked_bar_plot(data, 'Open Water', 'Subsurface', 'Inside Box')
dcm_owNot <- make_stacked_bar_plot(data, 'Open Water', 'Subsurface', 'Outside Box')


#### Final Figures ####

# Fig 6 Ice Core
iceCore_bottomLegend <- iceCore + theme(legend.position = "bottom")
ggsave("../plots/final_figs/stackedBar_iceCore.png",
       iceCore_bottomLegend,
       height = 5,
       width = 8,
       dpi = 600)

# Fig 7 Under Ice
iceCombo_plot <- surf_ice / dcm_ice +
  plot_annotation(tag_levels = 'A') +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
iceCombo_plot

ggsave("../plots/final_figs/stackedBar_iceMultipanel.png",
       iceCombo_plot,
       height = 10,
       width = 8,
       dpi = 600)

# Fig 8 Marginal Ice Zone
mizCombo_plot <- surf_miz / dcm_miz +
  plot_annotation(tag_levels = 'A') +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
mizCombo_plot

ggsave("../plots/final_figs/stackedBar_mizMultipanel.png",
       mizCombo_plot,
       height = 10,
       width = 8,
       dpi = 600)

# Fig 9 Open Water Inside Box
owBoxCombo_plot <- surf_owBox / dcm_owBox +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = 'A') &
  theme(legend.position = "bottom")
owBoxCombo_plot

ggsave("../plots/final_figs/stackedBar_owBoxMultipanel.png",
       owBoxCombo_plot,
       height = 10,
       width = 8,
       dpi = 600)

# Fig 10 Open Water Outside Box
owNotCombo_plot <- surf_owNot / dcm_owNot +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = 'A') &
  theme(legend.position = "bottom")
owNotCombo_plot

ggsave("../plots/final_figs/stackedBar_owNoBoxMultipanel.png",
       owNotCombo_plot,
       height = 10,
       width = 8,
       dpi = 600)

