# scripts/07_validate_GSE149512_sparse_matrices.R
# Purpose: validate per-sample sparse matrices before merging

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
qc_dir <- "results/qc/GSE149512"

dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(
  sparse_dir,
  pattern = "GSM[0-9]+_sparse_matrix\\.rds$",
  full.names = TRUE
)

if (length(files) == 0) {
  stop("No sparse matrix RDS files found.")
}

validate_one <- function(path) {
  sample_id <- str_extract(basename(path), "GSM[0-9]+")

  message("Validating ", sample_id)

  mat <- readRDS(path)

  gene_names <- rownames(mat)
  cell_names <- colnames(mat)

  tibble(
    sample_id = sample_id,
    file = basename(path),
    class = paste(class(mat), collapse = ";"),
    n_genes = nrow(mat),
    n_cells = ncol(mat),
    n_nonzero = length(mat@x),
    sparsity = 1 - (length(mat@x) / (nrow(mat) * ncol(mat))),
    duplicated_gene_names = sum(duplicated(gene_names)),
    missing_gene_names = sum(is.na(gene_names) | gene_names == ""),
    duplicated_cell_names = sum(duplicated(cell_names)),
    min_count_value = min(mat@x),
    max_count_value = max(mat@x),
    all_nonnegative = all(mat@x >= 0)
  )
}

validation <- bind_rows(lapply(files, validate_one)) %>%
  arrange(sample_id)

write_tsv(
  validation,
  file.path(qc_dir, "GSE149512_sparse_matrix_validation.tsv")
)

print(validation)

message("Done.")
message("Validation written to: ", file.path(qc_dir, "GSE149512_sparse_matrix_validation.tsv"))
