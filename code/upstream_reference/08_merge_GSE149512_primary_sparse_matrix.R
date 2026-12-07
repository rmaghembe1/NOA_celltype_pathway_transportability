# scripts/08_merge_GSE149512_primary_sparse_matrix.R
# Purpose: merge primary-analysis GSE149512 sparse matrices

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

sparse_dir <- "data/processed/GSE149512_sparse_matrices"
out_dir <- "data/processed/GSE149512_primary_merged"
qc_dir <- "results/qc/GSE149512"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

metadata <- read_tsv(
  "data/metadata/metadata_curated.tsv",
  show_col_types = FALSE
) %>%
  filter(
    accession == "GSE149512",
    include_primary_analysis == TRUE
  ) %>%
  arrange(sample_id)

primary_ids <- metadata$sample_id

message("Primary samples to merge:")
print(metadata %>% select(sample_id, sample_title, disease_group_curated))

matrix_files <- file.path(
  sparse_dir,
  paste0(primary_ids, "_sparse_matrix.rds")
)

metadata_files <- file.path(
  sparse_dir,
  paste0(primary_ids, "_cell_metadata.tsv")
)

if (!all(file.exists(matrix_files))) {
  stop("Some primary matrix files are missing.")
}

if (!all(file.exists(metadata_files))) {
  stop("Some primary cell metadata files are missing.")
}

message("Reading matrices...")

mat_list <- lapply(matrix_files, readRDS)
names(mat_list) <- primary_ids

gene_reference <- rownames(mat_list[[1]])

gene_check <- vapply(
  mat_list,
  function(x) identical(rownames(x), gene_reference),
  logical(1)
)

if (!all(gene_check)) {
  stop("Gene rows are not identical across all primary matrices.")
}

message("Merging matrices by columns...")
merged_mat <- do.call(cbind, mat_list)

message("Reading cell metadata...")
cell_metadata <- bind_rows(
  lapply(metadata_files, read_tsv, show_col_types = FALSE)
)

if (!identical(colnames(merged_mat), cell_metadata$cell_id)) {
  stop("Merged matrix column names do not match cell metadata cell_id order.")
}

qc <- tibble(
  object = "GSE149512_primary_merged_sparse_matrix",
  n_samples = length(primary_ids),
  n_genes = nrow(merged_mat),
  n_cells = ncol(merged_mat),
  n_nonzero = length(merged_mat@x),
  sparsity = 1 - (as.numeric(length(merged_mat@x)) / (as.numeric(nrow(merged_mat)) * as.numeric(ncol(merged_mat)))),
  duplicated_gene_names = sum(duplicated(rownames(merged_mat))),
  duplicated_cell_names = sum(duplicated(colnames(merged_mat))),
  missing_gene_names = sum(is.na(rownames(merged_mat)) | rownames(merged_mat) == ""),
  all_nonnegative = all(merged_mat@x >= 0)
)

sample_cell_counts <- cell_metadata %>%
  count(sample_id, sample_title, disease_group_curated, name = "n_cells") %>%
  arrange(sample_id)

write_tsv(
  cell_metadata,
  file.path(out_dir, "GSE149512_primary_cell_metadata.tsv")
)

write_tsv(
  qc,
  file.path(qc_dir, "GSE149512_primary_merged_qc.tsv")
)

write_tsv(
  sample_cell_counts,
  file.path(qc_dir, "GSE149512_primary_sample_cell_counts.tsv")
)

saveRDS(
  merged_mat,
  file.path(out_dir, "GSE149512_primary_merged_sparse_matrix.rds")
)

print(qc)
print(sample_cell_counts)

message("Done.")
message("Merged matrix written to: ", file.path(out_dir, "GSE149512_primary_merged_sparse_matrix.rds"))
message("Cell metadata written to: ", file.path(out_dir, "GSE149512_primary_cell_metadata.tsv"))
