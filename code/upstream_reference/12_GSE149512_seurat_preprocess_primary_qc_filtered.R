# scripts/12_GSE149512_seurat_preprocess_primary_qc_filtered.R
# Purpose: create Seurat object, normalize, run PCA/UMAP/clustering for QC-filtered primary GSE149512 cells

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(Matrix)
library(readr)
library(dplyr)
library(tibble)
library(Seurat)
library(ggplot2)

matrix_file <- "data/processed/GSE149512_primary_qc_filtered/GSE149512_primary_qc_filtered_sparse_matrix.rds"
metadata_file <- "data/processed/GSE149512_primary_qc_filtered/GSE149512_primary_qc_filtered_cell_metadata.tsv"

out_dir <- "data/processed/GSE149512_seurat"
qc_dir <- "results/qc/GSE149512"
fig_dir <- "results/figures/GSE149512"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(149512)

message("Reading filtered matrix...")
mat <- readRDS(matrix_file)

message("Reading filtered metadata...")
meta <- read_tsv(metadata_file, show_col_types = FALSE)

if (!identical(colnames(mat), meta$cell_id)) {
  stop("Matrix column names do not match metadata cell_id order.")
}

meta_df <- as.data.frame(meta)
rownames(meta_df) <- meta_df$cell_id

message("Creating Seurat object...")
obj <- CreateSeuratObject(
  counts = mat,
  meta.data = meta_df,
  project = "GSE149512_NOA_primary_QC_filtered",
  min.cells = 0,
  min.features = 0
)

message("Normalizing...")
obj <- NormalizeData(
  obj,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = TRUE
)

message("Finding variable features...")
obj <- FindVariableFeatures(
  obj,
  selection.method = "vst",
  nfeatures = 3000,
  verbose = TRUE
)

variable_features <- VariableFeatures(obj)

write_tsv(
  tibble(variable_feature = variable_features),
  file.path(qc_dir, "GSE149512_seurat_variable_features_3000.tsv")
)

message("Scaling variable features...")
obj <- ScaleData(
  obj,
  features = variable_features,
  verbose = TRUE
)

message("Running PCA...")
obj <- RunPCA(
  obj,
  features = variable_features,
  npcs = 50,
  verbose = TRUE
)

message("Finding neighbors and clusters...")
obj <- FindNeighbors(
  obj,
  dims = 1:30,
  verbose = TRUE
)

obj <- FindClusters(
  obj,
  resolution = c(0.2, 0.4, 0.6, 0.8),
  verbose = TRUE
)

message("Running UMAP...")
obj <- RunUMAP(
  obj,
  dims = 1:30,
  verbose = TRUE
)

message("Creating QC summaries...")

cluster_summary <- obj@meta.data %>%
  as_tibble(rownames = "seurat_cell_barcode") %>%
  count(seurat_clusters, disease_group_curated, name = "n_cells") %>%
  arrange(seurat_clusters, disease_group_curated)

sample_cluster_summary <- obj@meta.data %>%
  as_tibble(rownames = "seurat_cell_barcode") %>%
  count(sample_id, sample_title, disease_group_curated, seurat_clusters, name = "n_cells") %>%
  arrange(sample_id, seurat_clusters)

group_counts <- obj@meta.data %>%
  as_tibble(rownames = "seurat_cell_barcode") %>%
  count(disease_group_curated, name = "n_cells") %>%
  arrange(disease_group_curated)

write_tsv(
  cluster_summary,
  file.path(qc_dir, "GSE149512_seurat_cluster_by_group_counts.tsv")
)

write_tsv(
  sample_cluster_summary,
  file.path(qc_dir, "GSE149512_seurat_cluster_by_sample_counts.tsv")
)

write_tsv(
  group_counts,
  file.path(qc_dir, "GSE149512_seurat_group_cell_counts.tsv")
)

message("Saving plots...")

p1 <- DimPlot(
  obj,
  reduction = "umap",
  group.by = "disease_group_curated",
  raster = TRUE
) +
  ggtitle("GSE149512 primary QC-filtered cells by disease group")

ggsave(
  file.path(fig_dir, "GSE149512_umap_by_disease_group.png"),
  p1,
  width = 8,
  height = 6,
  dpi = 300
)

p2 <- DimPlot(
  obj,
  reduction = "umap",
  group.by = "sample_id",
  raster = TRUE
) +
  ggtitle("GSE149512 primary QC-filtered cells by sample")

ggsave(
  file.path(fig_dir, "GSE149512_umap_by_sample.png"),
  p2,
  width = 8,
  height = 6,
  dpi = 300
)

p3 <- DimPlot(
  obj,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  raster = TRUE
) +
  ggtitle("GSE149512 primary QC-filtered Seurat clusters")

ggsave(
  file.path(fig_dir, "GSE149512_umap_by_seurat_clusters.png"),
  p3,
  width = 8,
  height = 6,
  dpi = 300
)

message("Saving Seurat object...")
saveRDS(
  obj,
  file.path(out_dir, "GSE149512_primary_qc_filtered_seurat_preprocessed.rds")
)

summary_table <- tibble(
  object = "GSE149512_primary_qc_filtered_seurat_preprocessed",
  n_genes = nrow(obj),
  n_cells = ncol(obj),
  n_variable_features = length(variable_features),
  n_pcs = 50,
  neighbors_dims = "1:30",
  clustering_resolutions = "0.2,0.4,0.6,0.8",
  umap_dims = "1:30"
)

write_tsv(
  summary_table,
  file.path(qc_dir, "GSE149512_seurat_preprocessing_summary.tsv")
)

print(summary_table)
print(group_counts)

message("Done.")
message("Seurat object written to: ", file.path(out_dir, "GSE149512_primary_qc_filtered_seurat_preprocessed.rds"))
