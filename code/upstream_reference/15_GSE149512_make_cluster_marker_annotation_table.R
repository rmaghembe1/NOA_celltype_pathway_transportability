# scripts/15_GSE149512_make_cluster_marker_annotation_table.R
# Purpose: create compact marker table for manual biological cell-type annotation

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)
library(stringr)

marker_file <- "results/celltype_signatures/GSE149512/GSE149512_top30_cluster_markers_light.tsv"
composition_file <- "results/qc/GSE149512/GSE149512_cluster_composition_summary.tsv"

out_dir <- "results/celltype_signatures/GSE149512"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

markers <- read_tsv(marker_file, show_col_types = FALSE)
composition <- read_tsv(composition_file, show_col_types = FALSE)

marker_compact <- markers %>%
  group_by(cluster) %>%
  summarise(
    top10_genes = paste(head(gene, 10), collapse = ", "),
    top20_genes = paste(head(gene, 20), collapse = ", "),
    top30_genes = paste(head(gene, 30), collapse = ", "),
    .groups = "drop"
  ) %>%
  mutate(seurat_clusters = as.character(cluster)) %>%
  select(seurat_clusters, top10_genes, top20_genes, top30_genes)

annotation_table <- composition %>%
  mutate(seurat_clusters = as.character(seurat_clusters)) %>%
  left_join(marker_compact, by = "seurat_clusters") %>%
  arrange(as.integer(seurat_clusters)) %>%
  mutate(
    provisional_cell_type = "",
    annotation_confidence = "",
    annotation_notes = ""
  )

write_tsv(
  annotation_table,
  file.path(out_dir, "GSE149512_cluster_annotation_working_table.tsv")
)

print(annotation_table)

message("Done.")
