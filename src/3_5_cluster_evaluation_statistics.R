library(cluster)
library(ggplot2)

#### Gap Statistic ####
gap_stat <- clusGap(as.matrix(dist_mat), 
                    FUN = function(x, k) list(cluster = cutree(hclust(as.dist(x), method = "average"), k = k)),
                    K.max = 10, 
                    B = 500)  # 500 bootstrap replicates

plot(gap_stat)
optimal_k <- maxSE(gap_stat$Tab[, "gap"], gap_stat$Tab[, "SE.sim"])



#### Silhouette Analysis ####

# Calculate silhouette width for each k
sil_widths <- data.frame(k = 2:10, avg_sil_width = NA)

for(k in 2:10){
  clusters <- cutree(hc, k = k)  # Use your existing hc object
  sil <- silhouette(clusters, dist_mat)  # Use your existing dist_mat
  sil_widths$avg_sil_width[sil_widths$k == k] <- mean(sil[, 3])
}

# Find optimal k
optimal_k_sil <- sil_widths$k[which.max(sil_widths$avg_sil_width)]

# Plot
sil_plot <- ggplot(sil_widths, aes(x = k, y = avg_sil_width)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_vline(xintercept = optimal_k_sil, linetype = "dashed", color = "red") +
  # annotate("text", x = optimal_k_sil + 0.5, 
  #          y = min(sil_widths$avg_sil_width, na.rm = TRUE),
  #          label = paste("Optimal k =", optimal_k_sil),
  #          hjust = 0, color = "red") +
  theme_classic() +
  labs(x = "Number of Clusters (k)",
       y = "Average Silhouette Width",
       title = "Silhouette Method") +
  scale_x_continuous(breaks = 2:10) +
  ylim(c(min(sil_widths$avg_sil_width, na.rm = TRUE) * 0.95, 
         max(sil_widths$avg_sil_width, na.rm = TRUE) * 1.1))

sil_plot

ggsave(paste0('../plots/', samples_to_use, '_samples/optimal_k_silhouette.png'), 
       sil_plot, width = 6, height = 6, dpi = 600)

cat("\n=== Silhouette Analysis Results ===\n")
print(sil_widths, row.names = FALSE)
cat("\nOptimal k based on silhouette:", optimal_k_sil, "\n")
cat("Average silhouette width:", 
    round(sil_widths$avg_sil_width[sil_widths$k == optimal_k_sil], 3), "\n\n")
