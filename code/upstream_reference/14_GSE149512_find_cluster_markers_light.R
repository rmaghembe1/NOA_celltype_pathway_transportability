# scripts/14_GSE149512_find_cluster_markers_light.R
# Purpose: memory-safer cluster marker detection for GSE149512
# Strategy: cluster-by-cluster FindMarkers with downsampling and incremental saving

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(Seurat)
library(dplyr)
library(readr)
library(tibble)

set.seed(149512)

obj_file <- "data/processed/GSE149512_seurat/GSE149512_primary_qc_filtered_seurat_preprocessed.rds"

out_dir <- "results/celltype_signatures/GSE149512"
qc_dir <- "results/qc/GSE149512"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

message("Reading Seurat object...")
obj <- readRDS(obj_file)

Idents(obj) <- "seurat_clusters"

clusters <- levels(Idents(obj))

message("Number of clusters: ", length(clusters))
message("Clusters: ", paste(clusters, collapse = ", "))

marker_files <- character()

for (cl in clusters) {
  message("Finding markers for cluster ", cl)

  out_file <- file.path(out_dir, paste0("GSE149512_cluster_", cl, "_markers_light.tsv"))

  if (file.exists(out_file) && file.info(out_file)$size > 0) {
    message("Existing marker file found for cluster ", cl, "; skipping.")
    marker_files <- c(marker_files, out_file)
    next
  }

  markers_cl <- tryCatch(
    {
      FindMarkers(
        obj,
        ident.1 = cl,
        only.pos = TRUE,
        min.pct = 0.25,
        logfc.threshold = 0.25,
        test.use = "wilcox",
        max.cells.per.ident = 1000,
        densify = FALSE,
        verbose = FALSE
      )
    },
    error = function(e) {
      message("Marker detection failed for cluster ", cl, ": ", conditionMessage(e))
      NULL
    }
  )

  if (is.null(markers_cl) || nrow(markers_cl) == 0) {
    warning("No markers returned for cluster ", cl)
    next
  }

  markers_cl <- markers_cl %>%
    as.data.frame() %>%
    rownames_to_column("gene") %>%
    as_tibble() %>%
    mutate(cluster = cl, .before = 1) %>%
    arrange(desc(avg_log2FC))

  write_tsv(markers_cl, out_file)

  marker_files <- c(marker_files, out_file)

  rm(markers_cl)
  gc()
}

message("Combining marker files...")

all_markers <- bind_rows(
  lapply(marker_files, read_tsv, show_col_types = FALSE)
)

all_markers <- all_markers %>%
  arrange(as.integer(as.character(cluster)), desc(avg_log2FC))

top10_markers <- all_markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 10, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(as.integer(as.character(cluster)), desc(avg_log2FC))

top30_markers <- all_markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 30, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(as.integer(as.character(cluster)), desc(avg_log2FC))

write_tsv(all_markers, file.path(out_dir, "GSE149512_all_cluster_markers_light.tsv"))
write_tsv(top10_markers, file.path(out_dir, "GSE149512_top10_cluster_markers_light.tsv"))
write_tsv(top30_markers, file.path(out_dir, "GSE149512_top30_cluster_markers_light.tsv"))

marker_summary <- tibble(
  strategy = "FindMarkers cluster-by-cluster; max.cells.per.ident=1000; only.pos=TRUE",
  n_clusters_total = length(clusters),
  n_clusters_with_markers = n_distinct(all_markers$cluster),
  n_marker_rows = nrow(all_markers),
  min_pct_threshold = 0.25,
  logfc_threshold = 0.25,
  test = "wilcox",
  max_cells_per_ident = 1000
)

write_tsv(marker_summary, file.path(qc_dir, "GSE149512_cluster_marker_summary_light.tsv"))

print(marker_summary)
print(top10_markers)

message("Done.")
