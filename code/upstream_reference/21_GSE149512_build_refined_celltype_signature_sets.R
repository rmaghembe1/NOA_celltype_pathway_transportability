# scripts/21_GSE149512_build_refined_celltype_signature_sets.R
# Purpose: build refined cell-type and major-compartment signature gene sets from GSE149512 markers

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(dplyr)
library(readr)
library(tibble)
library(stringr)

marker_file <- "results/celltype_signatures/GSE149512/GSE149512_all_cluster_markers_light.tsv"
annotation_file <- "results/celltype_signatures/GSE149512/GSE149512_refined_cluster_annotation_map.tsv"

out_dir <- "results/celltype_signatures/GSE149512"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

markers <- read_tsv(marker_file, show_col_types = FALSE) %>%
  mutate(cluster = as.character(cluster))

annotation <- read_tsv(annotation_file, show_col_types = FALSE) %>%
  mutate(seurat_clusters = as.character(seurat_clusters))

markers_annotated <- markers %>%
  left_join(annotation, by = c("cluster" = "seurat_clusters")) %>%
  filter(!is.na(refined_cell_type))

# Conservative signature candidates:
# - positive markers only already
# - adjusted P < 0.05
# - avg_log2FC >= 0.5
# - pct.1 >= 0.25
# - pct.1 - pct.2 >= 0.15
signature_candidates <- markers_annotated %>%
  filter(
    p_val_adj < 0.05,
    avg_log2FC >= 0.5,
    pct.1 >= 0.25,
    (pct.1 - pct.2) >= 0.15
  )

celltype_signatures <- signature_candidates %>%
  group_by(refined_cell_type, major_compartment, gene) %>%
  summarise(
    max_avg_log2FC = max(avg_log2FC, na.rm = TRUE),
    max_pct1 = max(pct.1, na.rm = TRUE),
    min_pct2 = min(pct.2, na.rm = TRUE),
    n_supporting_clusters = n_distinct(cluster),
    supporting_clusters = paste(sort(unique(cluster)), collapse = ","),
    .groups = "drop"
  ) %>%
  arrange(refined_cell_type, desc(max_avg_log2FC))

celltype_top50 <- celltype_signatures %>%
  group_by(refined_cell_type) %>%
  slice_max(order_by = max_avg_log2FC, n = 50, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(refined_cell_type, desc(max_avg_log2FC))

celltype_top30 <- celltype_signatures %>%
  group_by(refined_cell_type) %>%
  slice_max(order_by = max_avg_log2FC, n = 30, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(refined_cell_type, desc(max_avg_log2FC))

major_signatures <- signature_candidates %>%
  group_by(major_compartment, gene) %>%
  summarise(
    max_avg_log2FC = max(avg_log2FC, na.rm = TRUE),
    max_pct1 = max(pct.1, na.rm = TRUE),
    min_pct2 = min(pct.2, na.rm = TRUE),
    n_supporting_celltypes = n_distinct(refined_cell_type),
    supporting_celltypes = paste(sort(unique(refined_cell_type)), collapse = ";"),
    supporting_clusters = paste(sort(unique(cluster)), collapse = ","),
    .groups = "drop"
  ) %>%
  arrange(major_compartment, desc(max_avg_log2FC))

major_top100 <- major_signatures %>%
  group_by(major_compartment) %>%
  slice_max(order_by = max_avg_log2FC, n = 100, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(major_compartment, desc(max_avg_log2FC))

signature_summary <- bind_rows(
  celltype_top50 %>%
    count(refined_cell_type, name = "n_signature_genes") %>%
    mutate(signature_level = "refined_cell_type", signature_name = refined_cell_type) %>%
    select(signature_level, signature_name, n_signature_genes),
  major_top100 %>%
    count(major_compartment, name = "n_signature_genes") %>%
    mutate(signature_level = "major_compartment", signature_name = major_compartment) %>%
    select(signature_level, signature_name, n_signature_genes)
)

write_tsv(
  markers_annotated,
  file.path(out_dir, "GSE149512_all_cluster_markers_light_with_refined_annotations.tsv")
)

write_tsv(
  signature_candidates,
  file.path(out_dir, "GSE149512_signature_candidate_markers.tsv")
)

write_tsv(
  celltype_top30,
  file.path(out_dir, "GSE149512_refined_celltype_signature_top30.tsv")
)

write_tsv(
  celltype_top50,
  file.path(out_dir, "GSE149512_refined_celltype_signature_top50.tsv")
)

write_tsv(
  major_top100,
  file.path(out_dir, "GSE149512_major_compartment_signature_top100.tsv")
)

write_tsv(
  signature_summary,
  file.path(out_dir, "GSE149512_signature_gene_set_summary.tsv")
)

# GMT files for downstream ssGSEA/GSVA/singscore-style workflows
write_gmt <- function(df, set_col, gene_col, file) {
  sets <- split(df[[gene_col]], df[[set_col]])
  con <- file(file, open = "wt")
  on.exit(close(con), add = TRUE)

  for (nm in names(sets)) {
    genes <- unique(sets[[nm]])
    line <- paste(c(nm, "GSE149512_refined_signature", genes), collapse = "\t")
    writeLines(line, con)
  }
}

write_gmt(
  celltype_top50 %>% mutate(signature_name = refined_cell_type),
  set_col = "signature_name",
  gene_col = "gene",
  file = file.path(out_dir, "GSE149512_refined_celltype_signature_top50.gmt")
)

write_gmt(
  major_top100 %>% mutate(signature_name = major_compartment),
  set_col = "signature_name",
  gene_col = "gene",
  file = file.path(out_dir, "GSE149512_major_compartment_signature_top100.gmt")
)

print(signature_summary)

message("Done.")
