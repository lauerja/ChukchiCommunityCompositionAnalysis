library(cluster)
library(ggplot2)
library(dendextend)
library(patchwork)

set.seed(42)

dir.create('../plots/cluster_evaluation', recursive = TRUE, showWarnings = FALSE)
dir.create('../plots/final_figs', recursive = TRUE, showWarnings = FALSE)

## Read in Distance Matrix from 4_cluster_analysis.R, then run average linkages heirarchical clustering
dist_mat <- as.dist(as.matrix(read.csv('../results/bray_curtis_distance_matrix.csv', row.names = 1, check.names = FALSE)))
hc <- hclust(dist_mat, method = "average")

#### Gap Statistic ####
gap_stat <- clusGap(as.matrix(dist_mat), 
                    FUN = function(x, k) list(cluster = cutree(hclust(as.dist(x), method = "average"), k = k)),
                    K.max = 10, 
                    B = 500)  # 500 bootstrap replicates

plot(gap_stat)
optimal_k <- maxSE(gap_stat$Tab[, "gap"], gap_stat$Tab[, "SE.sim"])

## Gap Statistic as ggplot object for easier plotting and combination
gap_df <- as.data.frame(gap_stat$Tab)
gap_df$k <- seq_len(nrow(gap_df))

gap_plot <- ggplot(gap_df, aes(x = k, y = gap)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = gap - SE.sim, ymax = gap + SE.sim), width = 0.2) +
  geom_vline(xintercept = optimal_k, linetype = "dashed", color = "red") +
  theme_classic() +
  labs(x = "Number of Clusters (k)",
       y = "Gap Statistic") +
  scale_x_continuous(breaks = 1:10)+
  theme(text = element_text(size = 12),
        panel.background = element_rect(fill = "transparent", color = NA),
        plot.background = element_rect(fill = "transparent", color = NA),
        legend.background = element_rect(fill = "transparent", color = NA),
        legend.box.background = element_rect(fill = "transparent", color = NA))

gap_plot

ggsave(paste0('../plots/cluster_evaluation/optimal_k_gap.png'),
       gap_plot, width = 6, height = 6, dpi = 600)


#### Silhouette Analysis ####

# Calculate silhouette width for each k
sil_widths <- data.frame(k = 2:10, avg_sil_width = NA)

for(k in 2:10){
  clusters <- cutree(hc, k = k)
  sil <- silhouette(clusters, dist_mat)
  sil_widths$avg_sil_width[sil_widths$k == k] <- mean(sil[, 3])
}

# Find optimal k
optimal_k_sil <- sil_widths$k[which.max(sil_widths$avg_sil_width)]

# Plot
sil_plot <- ggplot(sil_widths,
                   aes(x = k,
                       y = avg_sil_width)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_vline(xintercept = optimal_k_sil,
             linetype = "dashed",
             color = "red") +
  labs(x = "Number of Clusters (k)",
       y = "Average Silhouette Width") +
  scale_x_continuous(breaks = 2:10) +
  ylim(c(min(sil_widths$avg_sil_width, na.rm = TRUE) * 0.95, 
         max(sil_widths$avg_sil_width, na.rm = TRUE) * 1.1))+
  theme_classic() +
  theme(text = element_text(size = 12),
        panel.background = element_rect(fill = "transparent", color = NA),
        plot.background = element_rect(fill = "transparent", color = NA),
        legend.background = element_rect(fill = "transparent", color = NA),
        legend.box.background = element_rect(fill = "transparent", color = NA))

sil_plot

ggsave(paste0('../plots/cluster_evaluation/optimal_k_silhouette.png'), 
       sil_plot, width = 6, height = 6, dpi = 600)


#### Print Results from both Methods ####
cat("\nCluster Evaluation Results\n")
cat("\nOptimal k based on gap statistic:", optimal_k, "\n")
cat("\nOptimal k based on silhouette:", optimal_k_sil, "\n")
cat("Average silhouette width:", 
    round(sil_widths$avg_sil_width[sil_widths$k == optimal_k_sil], 3), "\n\n")


#### Dendrogram with Optimal k ####
dend <- as.dendrogram(hc)

# Cut tree into clusters
k <- optimal_k
clustering <- cutree(hc, k = k)

# reorder dendrogram to ensure clusters are in order
dend <- reorder(dend, wts = clustering, agglo.FUN = mean)

dend_colored <- color_branches(dend, k = k, col = scales::hue_pal()(k)) %>%
  set("branches_lwd", 0.5) %>%
  set("labels_cex", 0.7)

station_labs <- sub(".*station_(\\d+).*", "\\1", labels(dend_colored))
label_df <- data.frame(x = seq_along(station_labs), label = station_labs)

# Convert to ggdend object for plotting and saving
dend_plot <- ggplot(dend_colored, labels = FALSE) +
  geom_text(data = label_df,
            aes(x = x, y = 0, label = label),
            angle = 90, hjust = 1, size = 2.5, color = "black",
            inherit.aes = FALSE) +
  labs(y = "Height (Bray-Curtis Distance)", x = NULL)+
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

ggsave(paste0('../plots/cluster_evaluation/dendrogram.png'),
       dend_plot, width = 12, height = 6, dpi = 600)

#### Combine Evaluation Plots ####

eval_plot <- (gap_plot + sil_plot) / dend_plot +
  plot_annotation(tag_levels = "A")
eval_plot

ggsave(paste0("../plots/final_figs/cluster_evaluation.png"),
       eval_plot,
       height = 8, width = 11,
       dpi = 600)

