# scripts/13_GSE149512_cluster_composition_summary.R
# Purpose: summarize Seurat cluster composition by disease group and sample

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(Seurat)
library(dplyr)
library(readr)
library(tibble)

obj_file <- "data/processed/GSE149512_seurat/GSE149512_primary_qc_filtered_seurat_preprocessed.rds"
qc_dir <- "results/qc/GSE149512"

dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

message("Reading Seurat object...")
obj <- readRDS(obj_file)

meta <- obj@meta.data %>%
  as_tibble(rownames = "seurat_cell_barcode")

cluster_sizes <- meta %>%
  count(seurat_clusters, name = "cluster_n_cells") %>%
  arrange(as.integer(as.character(seurat_clusters)))

cluster_by_group <- meta %>%
  count(seurat_clusters, disease_group_curated, name = "n_cells") %>%
  group_by(seurat_clusters) %>%
  mutate(
    cluster_total = sum(n_cells),
    percent_of_cluster = 100 * n_cells / cluster_total
  ) %>%
  ungroup() %>%
  arrange(as.integer(as.character(seurat_clusters)), desc(percent_of_cluster))

cluster_dominant_group <- cluster_by_group %>%
  group_by(seurat_clusters) %>%
  slice_max(percent_of_cluster, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(
    seurat_clusters,
    dominant_disease_group = disease_group_curated,
    cluster_total,
    dominant_group_cells = n_cells,
    dominant_group_percent = percent_of_cluster
  ) %>%
  arrange(as.integer(as.character(seurat_clusters)))

cluster_by_sample <- meta %>%
  count(seurat_clusters, sample_id, sample_title, disease_group_curated, name = "n_cells") %>%
  group_by(seurat_clusters) %>%
  mutate(
    cluster_total = sum(n_cells),
    percent_of_cluster = 100 * n_cells / cluster_total
  ) %>%
  ungroup() %>%
  arrange(as.integer(as.character(seurat_clusters)), desc(percent_of_cluster))

cluster_dominant_sample <- cluster_by_sample %>%
  group_by(seurat_clusters) %>%
  slice_max(percent_of_cluster, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(
    seurat_clusters,
    dominant_sample_id = sample_id,
    dominant_sample_title = sample_title,
    dominant_sample_group = disease_group_curated,
    cluster_total,
    dominant_sample_cells = n_cells,
    dominant_sample_percent = percent_of_cluster
  ) %>%
  arrange(as.integer(as.character(seurat_clusters)))

cluster_summary <- cluster_sizes %>%
  left_join(cluster_dominant_group, by = "seurat_clusters") %>%
  left_join(cluster_dominant_sample, by = "seurat_clusters")

write_tsv(cluster_sizes, file.path(qc_dir, "GSE149512_cluster_sizes.tsv"))
write_tsv(cluster_by_group, file.path(qc_dir, "GSE149512_cluster_by_group_percent.tsv"))
write_tsv(cluster_dominant_group, file.path(qc_dir, "GSE149512_cluster_dominant_group.tsv"))
write_tsv(cluster_by_sample, file.path(qc_dir, "GSE149512_cluster_by_sample_percent.tsv"))
write_tsv(cluster_dominant_sample, file.path(qc_dir, "GSE149512_cluster_dominant_sample.tsv"))
write_tsv(cluster_summary, file.path(qc_dir, "GSE149512_cluster_composition_summary.tsv"))

print(cluster_summary)

message("Done.")
