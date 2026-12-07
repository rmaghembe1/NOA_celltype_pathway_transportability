# scripts/06_prepare_GSE149512_sparse_objects.R
# Project: NOA cell-type pathway transportability
# Purpose: Convert GSE149512 per-sample CSV matrices into sparse RDS matrices and attach curated metadata

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(data.table)
library(Matrix)
library(readr)
library(dplyr)
library(stringr)
library(tibble)

raw_dir <- "data/raw/GSE149512/extracted"
out_dir <- "data/processed/GSE149512_sparse_matrices"
qc_dir <- "results/qc/GSE149512"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

metadata <- read_tsv(
  "data/metadata/metadata_curated.tsv",
  show_col_types = FALSE
) %>%
  filter(accession == "GSE149512") %>%
  select(
    accession,
    sample_id,
    sample_title,
    disease_group_curated,
    broad_group_curated,
    analysis_role_curated,
    include_primary_analysis,
    notes_curated
  )

files <- list.files(
  raw_dir,
  pattern = "GSM.*matrix\\.csv\\.gz$",
  full.names = TRUE
)

if (length(files) == 0) {
  stop("No GSE149512 matrix files found in: ", raw_dir)
}

extract_sample_id <- function(path) {
  str_extract(basename(path), "GSM[0-9]+")
}

prepare_one_matrix <- function(path) {
  sample_id <- extract_sample_id(path)

  message("Reading: ", basename(path))

  sample_meta <- metadata %>%
    filter(sample_id == !!sample_id)

  if (nrow(sample_meta) != 1) {
    stop("Metadata match problem for sample: ", sample_id)
  }

  dt <- fread(
    path,
    data.table = FALSE,
    check.names = FALSE
  )

  gene_names <- dt[[1]]
  gene_names <- gsub('"', "", gene_names)

  expr_df <- dt[, -1, drop = FALSE]

  cell_barcodes <- colnames(expr_df)
  cell_barcodes <- gsub('"', "", cell_barcodes)

  # Ensure globally unique cell IDs
  colnames(expr_df) <- paste(sample_id, cell_barcodes, sep = "_")

  mat_dense <- as.matrix(expr_df)
  storage.mode(mat_dense) <- "numeric"

  rownames(mat_dense) <- gene_names

  # Convert to sparse matrix
  mat_sparse <- Matrix(mat_dense, sparse = TRUE)

  rm(dt, expr_df, mat_dense)
  gc()

  cell_metadata <- tibble(
    cell_id = colnames(mat_sparse),
    sample_id = sample_id,
    sample_title = sample_meta$sample_title,
    disease_group_curated = sample_meta$disease_group_curated,
    broad_group_curated = sample_meta$broad_group_curated,
    analysis_role_curated = sample_meta$analysis_role_curated,
    include_primary_analysis = sample_meta$include_primary_analysis,
    notes_curated = sample_meta$notes_curated
  )

  out_file <- file.path(out_dir, paste0(sample_id, "_sparse_matrix.rds"))
  meta_file <- file.path(out_dir, paste0(sample_id, "_cell_metadata.tsv"))

  saveRDS(mat_sparse, out_file)
  write_tsv(cell_metadata, meta_file)

  qc <- tibble(
    sample_id = sample_id,
    file = basename(path),
    sample_title = sample_meta$sample_title,
    disease_group_curated = sample_meta$disease_group_curated,
    include_primary_analysis = sample_meta$include_primary_analysis,
    n_genes = nrow(mat_sparse),
    n_cells = ncol(mat_sparse),
    n_nonzero = length(mat_sparse@x),
    sparsity = 1 - (length(mat_sparse@x) / (nrow(mat_sparse) * ncol(mat_sparse))),
    output_rds = out_file,
    output_metadata = meta_file
  )

  rm(mat_sparse)
  gc()

  qc
}

qc_list <- lapply(files, prepare_one_matrix)

qc_table <- bind_rows(qc_list) %>%
  arrange(sample_id)

write_tsv(
  qc_table,
  file.path(qc_dir, "GSE149512_sparse_matrix_qc.tsv")
)

print(qc_table)

message("Done.")
message("Sparse matrices written to: ", out_dir)
message("QC table written to: ", file.path(qc_dir, "GSE149512_sparse_matrix_qc.tsv"))
