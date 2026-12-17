library(Seurat)
library(data.table)
library(Matrix)
library(ggplot2)

cat("--- Step 1: Subsampling & Fixing Duplicate Gene Names ---\n")
metadata <- read.csv("GSE138852_covariates.csv.gz", row.names = 1)

# Sample 4,000 cells for low RAM usage
set.seed(42)
cell_sample <- sample(rownames(metadata), min(4000, nrow(metadata)))
metadata_sub <- metadata[cell_sample, , drop = FALSE]

cat(sprintf("Selected %d cells. Reading CSV...\n", length(cell_sample)))
counts_dt <- fread("GSE138852_counts.csv.gz", select = c(1, cell_sample))

# Extract gene names and make duplicates unique
gene_names <- counts_dt[[1]]
counts_dt[, 1 := NULL]

counts_mat <- as.matrix(counts_dt)
rownames(counts_mat) <- make.unique(as.character(gene_names))

sparse_counts <- as(counts_mat, "dgCMatrix")

rm(counts_dt, counts_mat)
gc()

cat("--- Step 2: Creating Seurat Object ---\n")
seurat_obj <- CreateSeuratObject(
  counts = sparse_counts,
  meta.data = metadata_sub,
  project = "GSE138852",
  min.cells = 3,
  min.features = 200
)

rm(sparse_counts)
gc()

cat("--- Step 3: Normalization & UMAP Clustering ---\n")
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-|^mt-")
seurat_obj <- NormalizeData(seurat_obj, verbose = FALSE)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
seurat_obj <- ScaleData(seurat_obj, verbose = FALSE)
seurat_obj <- RunPCA(seurat_obj, verbose = FALSE)

seurat_obj <- RunUMAP(seurat_obj, dims = 1:20, verbose = FALSE)
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:20, verbose = FALSE)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5, verbose = FALSE)

cat("--- Step 4: Saving Deliverables & Cleaning Disk ---\n")
png("umap_gse138852.png", width = 900, height = 700, res = 120)
print(DimPlot(seurat_obj, reduction = "umap", label = TRUE) + ggtitle("GSE138852 Single-Cell Clusters"))
dev.off()

saveRDS(seurat_obj, "seurat_gse138852.rds")
cat("Saved 'seurat_gse138852.rds' and 'umap_gse138852.png'.\n")

# Auto-remove heavy raw CSV files to free space
file.remove(c("GSE138852_counts.csv.gz", "GSE138852_covariates.csv.gz"))
cat("Removed raw CSV files to free disk space.\n")
