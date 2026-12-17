library(Seurat)
library(dplyr)
library(ggplot2)

cat("--- Step 1: Loading Processed Seurat Object ---\n")
seurat_obj <- readRDS("seurat_gse138852.rds")

cat("--- Step 2: Identifying Cluster Marker Genes ---\n")
# Find positive markers for all clusters
markers <- FindAllMarkers(
  seurat_obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  verbose = FALSE
)

# Extract top 5 marker genes per cluster by fold-change
top5 <- markers %>%
  group_by(cluster) %>%
  slice_max(n = 5, order_by = avg_log2FC)

cat("\n--- Top 5 Marker Genes Per Cluster ---\n")
print(top5[, c("cluster", "gene", "avg_log2FC", "p_val_adj")])

# Save complete marker list to CSV
write.csv(markers, "cluster_markers.csv", row.names = FALSE)
cat("\nSaved full marker table to 'cluster_markers.csv'.\n")

cat("--- Step 3: Generating Marker Heatmap ---\n")
png("marker_heatmap.png", width = 1000, height = 800, res = 120)
print(DoHeatmap(seurat_obj, features = top5$gene) + ggtitle("Top Marker Genes per Cluster"))
dev.off()

cat("Saved marker heatmap to 'marker_heatmap.png'.\n")
