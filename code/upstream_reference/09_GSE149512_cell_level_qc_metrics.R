# scripts/09_GSE149512_cell_level_qc_metrics.R
# Purpose: compute cell-level QC metrics for merged primary GSE149512 single-cell matrix

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(Matrix)
library(readr)
library(dplyr)
library(tibble)
library(stringr)

matrix_file <- "data/processed/GSE149512_primary_merged/GSE149512_primary_merged_sparse_matrix.rds"
metadata_file <- "data/processed/GSE149512_primary_merged/GSE149512_primary_cell_metadata.tsv"

out_dir <- "data/processed/GSE149512_primary_merged"
qc_dir <- "results/qc/GSE149512"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

message("Reading merged matrix...")
mat <- readRDS(matrix_file)

message("Reading cell metadata...")
cell_metadata <- read_tsv(metadata_file, show_col_types = FALSE)

if (!identical(colnames(mat), cell_metadata$cell_id)) {
  stop("Matrix columns do not match cell metadata order.")
}

gene_names <- rownames(mat)
mito_genes <- grep("^MT-", gene_names, value = TRUE)

message("Number of mitochondrial genes detected: ", length(mito_genes))

message("Computing nCount_RNA...")
nCount_RNA <- Matrix::colSums(mat)

message("Computing nFeature_RNA...")
nFeature_RNA <- Matrix::colSums(mat > 0)

if (length(mito_genes) > 0) {
  message("Computing percent mitochondrial...")
  percent_mito <- Matrix::colSums(mat[mito_genes, , drop = FALSE]) / nCount_RNA * 100
} else {
  percent_mito <- rep(NA_real_, ncol(mat))
}

qc_metadata <- cell_metadata %>%
  mutate(
    nCount_RNA = as.numeric(nCount_RNA),
    nFeature_RNA = as.numeric(nFeature_RNA),
    percent_mito = as.numeric(percent_mito)
  )

cell_qc_summary_by_sample <- qc_metadata %>%
  group_by(sample_id, sample_title, disease_group_curated) %>%
  summarise(
    n_cells = n(),
    median_nCount_RNA = median(nCount_RNA, na.rm = TRUE),
    q05_nCount_RNA = quantile(nCount_RNA, 0.05, na.rm = TRUE),
    q95_nCount_RNA = quantile(nCount_RNA, 0.95, na.rm = TRUE),
    median_nFeature_RNA = median(nFeature_RNA, na.rm = TRUE),
    q05_nFeature_RNA = quantile(nFeature_RNA, 0.05, na.rm = TRUE),
    q95_nFeature_RNA = quantile(nFeature_RNA, 0.95, na.rm = TRUE),
    median_percent_mito = median(percent_mito, na.rm = TRUE),
    q95_percent_mito = quantile(percent_mito, 0.95, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(sample_id)

cell_qc_summary_by_group <- qc_metadata %>%
  group_by(disease_group_curated) %>%
  summarise(
    n_samples = n_distinct(sample_id),
    n_cells = n(),
    median_nCount_RNA = median(nCount_RNA, na.rm = TRUE),
    median_nFeature_RNA = median(nFeature_RNA, na.rm = TRUE),
    median_percent_mito = median(percent_mito, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(disease_group_curated)

global_qc_summary <- tibble(
  n_genes = nrow(mat),
  n_cells = ncol(mat),
  n_mito_genes = length(mito_genes),
  median_nCount_RNA = median(qc_metadata$nCount_RNA, na.rm = TRUE),
  median_nFeature_RNA = median(qc_metadata$nFeature_RNA, na.rm = TRUE),
  median_percent_mito = median(qc_metadata$percent_mito, na.rm = TRUE),
  q01_nFeature_RNA = quantile(qc_metadata$nFeature_RNA, 0.01, na.rm = TRUE),
  q05_nFeature_RNA = quantile(qc_metadata$nFeature_RNA, 0.05, na.rm = TRUE),
  q95_nFeature_RNA = quantile(qc_metadata$nFeature_RNA, 0.95, na.rm = TRUE),
  q99_nFeature_RNA = quantile(qc_metadata$nFeature_RNA, 0.99, na.rm = TRUE),
  q95_percent_mito = quantile(qc_metadata$percent_mito, 0.95, na.rm = TRUE),
  q99_percent_mito = quantile(qc_metadata$percent_mito, 0.99, na.rm = TRUE)
)

write_tsv(
  qc_metadata,
  file.path(out_dir, "GSE149512_primary_cell_metadata_with_qc.tsv")
)

write_tsv(
  cell_qc_summary_by_sample,
  file.path(qc_dir, "GSE149512_cell_qc_summary_by_sample.tsv")
)

write_tsv(
  cell_qc_summary_by_group,
  file.path(qc_dir, "GSE149512_cell_qc_summary_by_group.tsv")
)

write_tsv(
  global_qc_summary,
  file.path(qc_dir, "GSE149512_cell_qc_global_summary.tsv")
)

write_tsv(
  tibble(mito_gene = mito_genes),
  file.path(qc_dir, "GSE149512_detected_mitochondrial_genes.tsv")
)

print(global_qc_summary)
print(cell_qc_summary_by_sample)
print(cell_qc_summary_by_group)

message("Done.")
message("Cell metadata with QC written to: ", file.path(out_dir, "GSE149512_primary_cell_metadata_with_qc.tsv"))
