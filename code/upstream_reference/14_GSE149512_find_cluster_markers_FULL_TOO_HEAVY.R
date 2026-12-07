# scripts/14_GSE149512_find_cluster_markers.R
# Purpose: identify marker genes for GSE149512 Seurat clusters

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

out_dir <- "results/celltype_signatures/GSE149512"
qc_dir <- "results/qc/GSE149512"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

message("Reading Seurat object...")
obj <- readRDS(obj_file)

Idents(obj) <- "seurat_clusters"

message("Finding cluster markers...")
markers <- FindAllMarkers(
  obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox",
  verbose = TRUE
)

markers <- markers %>%
  arrange(cluster, desc(avg_log2FC))

top10_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 10, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(as.integer(as.character(cluster)), desc(avg_log2FC))

top30_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 30, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(as.integer(as.character(cluster)), desc(avg_log2FC))

write_tsv(markers, file.path(out_dir, "GSE149512_all_cluster_markers.tsv"))
write_tsv(top10_markers, file.path(out_dir, "GSE149512_top10_cluster_markers.tsv"))
write_tsv(top30_markers, file.path(out_dir, "GSE149512_top30_cluster_markers.tsv"))

marker_summary <- tibble(
  n_clusters = length(unique(markers$cluster)),
  n_marker_rows = nrow(markers),
  min_pct_threshold = 0.25,
  logfc_threshold = 0.25,
  test = "wilcox"
)

write_tsv(marker_summary, file.path(qc_dir, "GSE149512_cluster_marker_summary.tsv"))

print(marker_summary)
print(top10_markers)

message("Done.")
