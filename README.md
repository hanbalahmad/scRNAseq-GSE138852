# Single-Cell RNA-Sequencing (scRNA-seq) Pipeline: NCBI GEO GSE138852

An end-to-end, memory-optimized single-cell RNA sequencing (scRNA-seq) processing, clustering, and differential expression analysis pipeline tailored for NCBI GEO accession **GSE138852** using **Seurat** in R.

## 📌 Executive Summary
- **Memory-Efficient Ingestion**: Utilizes `data.table::fread` column selection and sparse matrix conversion (`dgCMatrix`).
- **Gene Deduplication**: Applies `make.unique()` to handle duplicated gene symbols.
- **Dimensionality Reduction & Clustering**: PCA across top 20 PCs, Louvain clustering, and 2D UMAP embedding.
- **Marker Discovery**: Identifies cluster-specific marker genes via Wilcoxon rank-sum testing (`FindAllMarkers`).

## 📂 Repository Layout
```text
scRNAseq-GSE138852/
├── README.md                 # Project documentation
├── .gitignore                # Excludes binary objects (.rds, .csv.gz)
├── scripts/
│   ├── 01_process_gse138852.R # Ingestion, QC, PCA, UMAP, & clustering
│   └── 02_find_markers.R      # Marker gene identification & heatmap
└── results/
    ├── umap_gse138852.png     # 2D UMAP plot
    ├── marker_heatmap.png    # Top marker genes heatmap
    └── cluster_markers.csv    # Full differential gene expression output
```

## 🚀 Quick Start
```bash
# Run clustering pipeline
Rscript scripts/01_process_gse138852.R

# Run marker gene identification
Rscript scripts/02_find_markers.R
```
