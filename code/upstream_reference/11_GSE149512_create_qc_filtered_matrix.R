# scripts/11_GSE149512_create_qc_filtered_matrix.R
# Purpose: create QC-filtered primary GSE149512 matrix using recommended cell-level QC flags

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(Matrix)
library(readr)
library(dplyr)
library(tibble)

matrix_file <- "data/processed/GSE149512_primary_merged/GSE149512_primary_merged_sparse_matrix.rds"
metadata_flags_file <- "data/processed/GSE149512_primary_merged/GSE149512_primary_cell_metadata_with_qc_flags.tsv"

out_dir <- "data/processed/GSE149512_primary_qc_filtered"
qc_dir <- "results/qc/GSE149512"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

message("Reading merged matrix...")
mat <- readRDS(matrix_file)

message("Reading QC-flagged metadata...")
meta <- read_tsv(metadata_flags_file, show_col_types = FALSE)

if (!identical(colnames(mat), meta$cell_id)) {
  stop("Matrix column names do not match metadata cell_id order.")
}

keep_cells <- meta$pass_qc_recommended

message("Cells before filtering: ", ncol(mat))
message("Cells passing recommended QC: ", sum(keep_cells))
message("Cells removed: ", sum(!keep_cells))

filtered_mat <- mat[, keep_cells, drop = FALSE]
filtered_meta <- meta[keep_cells, ]

if (!identical(colnames(filtered_mat), filtered_meta$cell_id)) {
  stop("Filtered matrix column names do not match filtered metadata cell_id order.")
}

filtered_qc <- tibble(
  object = "GSE149512_primary_qc_filtered_sparse_matrix",
  n_genes = nrow(filtered_mat),
  n_cells = ncol(filtered_mat),
  n_nonzero = length(filtered_mat@x),
  sparsity = 1 - (as.numeric(length(filtered_mat@x)) /
                    (as.numeric(nrow(filtered_mat)) * as.numeric(ncol(filtered_mat)))),
  duplicated_gene_names = sum(duplicated(rownames(filtered_mat))),
  duplicated_cell_names = sum(duplicated(colnames(filtered_mat))),
  missing_gene_names = sum(is.na(rownames(filtered_mat)) | rownames(filtered_mat) == ""),
  all_nonnegative = all(filtered_mat@x >= 0)
)

filtered_counts_by_sample <- filtered_meta %>%
  count(sample_id, sample_title, disease_group_curated, name = "n_cells_after_qc") %>%
  arrange(sample_id)

filtered_counts_by_group <- filtered_meta %>%
  count(disease_group_curated, name = "n_cells_after_qc") %>%
  arrange(disease_group_curated)

saveRDS(
  filtered_mat,
  file.path(out_dir, "GSE149512_primary_qc_filtered_sparse_matrix.rds")
)

write_tsv(
  filtered_meta,
  file.path(out_dir, "GSE149512_primary_qc_filtered_cell_metadata.tsv")
)

write_tsv(
  filtered_qc,
  file.path(qc_dir, "GSE149512_primary_qc_filtered_matrix_qc.tsv")
)

write_tsv(
  filtered_counts_by_sample,
  file.path(qc_dir, "GSE149512_primary_qc_filtered_counts_by_sample.tsv")
)

write_tsv(
  filtered_counts_by_group,
  file.path(qc_dir, "GSE149512_primary_qc_filtered_counts_by_group.tsv")
)

print(filtered_qc)
print(filtered_counts_by_sample)
print(filtered_counts_by_group)

message("Done.")
message("Filtered matrix written to: ", file.path(out_dir, "GSE149512_primary_qc_filtered_sparse_matrix.rds"))
message("Filtered metadata written to: ", file.path(out_dir, "GSE149512_primary_qc_filtered_cell_metadata.tsv"))
