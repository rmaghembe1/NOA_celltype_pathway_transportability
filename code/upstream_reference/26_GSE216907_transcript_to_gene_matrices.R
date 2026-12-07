# scripts/26_GSE216907_transcript_to_gene_matrices.R
# Purpose: map ENST transcript IDs to gene symbols and aggregate GSE216907 transcript matrices to gene level

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)
library(stringr)
library(AnnotationDbi)
library(org.Hs.eg.db)

in_dir <- "data/processed/GSE216907"
qc_dir <- "results/qc/GSE216907"
sig_dir <- "results/celltype_signatures/GSE149512"

dir.create(in_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

counts_file <- file.path(in_dir, "GSE216907_transcript_est_counts_matrix.tsv")
tpm_file <- file.path(in_dir, "GSE216907_transcript_tpm_matrix.tsv")

message("Reading transcript matrices...")
counts_tx <- readr::read_tsv(counts_file, show_col_types = FALSE)
tpm_tx <- readr::read_tsv(tpm_file, show_col_types = FALSE)

if (!identical(counts_tx$target_id, tpm_tx$target_id)) {
  stop("Transcript IDs do not match between count and TPM matrices.")
}

tx_ids_versioned <- counts_tx$target_id
tx_ids <- stringr::str_remove(tx_ids_versioned, "\\.[0-9]+$")

message("Mapping ENST IDs to gene symbols using org.Hs.eg.db...")

tx_map_raw <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(tx_ids),
  keytype = "ENSEMBLTRANS",
  columns = c("ENSEMBLTRANS", "SYMBOL", "ENSEMBL")
)

tx_map <- as.data.frame(tx_map_raw, stringsAsFactors = FALSE) %>%
  tibble::as_tibble() %>%
  dplyr::filter(!is.na(ENSEMBLTRANS), !is.na(SYMBOL), SYMBOL != "") %>%
  dplyr::arrange(ENSEMBLTRANS, SYMBOL, ENSEMBL) %>%
  dplyr::distinct(ENSEMBLTRANS, .keep_all = TRUE)

map_tbl <- tibble::tibble(
  target_id = tx_ids_versioned,
  ENSEMBLTRANS = tx_ids
) %>%
  dplyr::left_join(tx_map, by = "ENSEMBLTRANS")

readr::write_tsv(
  map_tbl,
  file.path(qc_dir, "GSE216907_transcript_to_gene_symbol_mapping.tsv")
)

message("Aggregating counts and TPM to gene symbols...")

aggregate_to_gene <- function(mat_tbl, map_tbl) {
  sample_cols <- setdiff(colnames(mat_tbl), "target_id")

  mapped <- mat_tbl %>%
    dplyr::left_join(
      map_tbl %>% dplyr::select(target_id, SYMBOL, ENSEMBL),
      by = "target_id"
    ) %>%
    dplyr::filter(!is.na(SYMBOL), SYMBOL != "")

  gene_tbl <- mapped %>%
    dplyr::select(SYMBOL, dplyr::all_of(sample_cols)) %>%
    dplyr::group_by(SYMBOL) %>%
    dplyr::summarise(
      dplyr::across(dplyr::all_of(sample_cols), ~ sum(.x, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    dplyr::arrange(SYMBOL)

  gene_tbl
}

counts_gene <- aggregate_to_gene(counts_tx, map_tbl)
tpm_gene <- aggregate_to_gene(tpm_tx, map_tbl)

readr::write_tsv(
  counts_gene,
  file.path(in_dir, "GSE216907_gene_symbol_est_counts_matrix.tsv")
)

readr::write_tsv(
  tpm_gene,
  file.path(in_dir, "GSE216907_gene_symbol_tpm_matrix.tsv")
)

message("Auditing signature overlap...")

celltype_sig <- readr::read_tsv(
  file.path(sig_dir, "GSE149512_refined_celltype_signature_top50.tsv"),
  show_col_types = FALSE
)

major_sig <- readr::read_tsv(
  file.path(sig_dir, "GSE149512_major_compartment_signature_top100.tsv"),
  show_col_types = FALSE
)

gene_symbols_present <- counts_gene$SYMBOL

celltype_overlap <- celltype_sig %>%
  dplyr::group_by(refined_cell_type) %>%
  dplyr::summarise(
    n_signature_genes = dplyr::n_distinct(gene),
    n_present_in_GSE216907 = dplyr::n_distinct(gene[gene %in% gene_symbols_present]),
    percent_present = 100 * n_present_in_GSE216907 / n_signature_genes,
    missing_genes = paste(sort(setdiff(unique(gene), gene_symbols_present)), collapse = ", "),
    .groups = "drop"
  ) %>%
  dplyr::arrange(percent_present)

major_overlap <- major_sig %>%
  dplyr::group_by(major_compartment) %>%
  dplyr::summarise(
    n_signature_genes = dplyr::n_distinct(gene),
    n_present_in_GSE216907 = dplyr::n_distinct(gene[gene %in% gene_symbols_present]),
    percent_present = 100 * n_present_in_GSE216907 / n_signature_genes,
    missing_genes = paste(sort(setdiff(unique(gene), gene_symbols_present)), collapse = ", "),
    .groups = "drop"
  ) %>%
  dplyr::arrange(percent_present)

count_mat <- as.matrix(counts_gene[, -1])
tpm_mat <- as.matrix(tpm_gene[, -1])

mapping_qc <- tibble::tibble(
  metric = c(
    "n_transcripts_total",
    "n_transcripts_mapped_to_symbol",
    "percent_transcripts_mapped_to_symbol",
    "n_gene_symbols_after_aggregation",
    "n_samples"
  ),
  value = c(
    length(tx_ids_versioned),
    sum(!is.na(map_tbl$SYMBOL)),
    100 * sum(!is.na(map_tbl$SYMBOL)) / length(tx_ids_versioned),
    nrow(counts_gene),
    ncol(counts_gene) - 1
  )
)

matrix_qc <- tibble::tibble(
  matrix = c("gene_symbol_est_counts", "gene_symbol_tpm"),
  n_genes = c(nrow(counts_gene), nrow(tpm_gene)),
  n_samples = c(ncol(counts_gene) - 1, ncol(tpm_gene) - 1),
  n_missing_values = c(sum(is.na(count_mat)), sum(is.na(tpm_mat))),
  min_value = c(min(count_mat, na.rm = TRUE), min(tpm_mat, na.rm = TRUE)),
  max_value = c(max(count_mat, na.rm = TRUE), max(tpm_mat, na.rm = TRUE)),
  total_sum = c(sum(count_mat, na.rm = TRUE), sum(tpm_mat, na.rm = TRUE))
)

readr::write_tsv(mapping_qc, file.path(qc_dir, "GSE216907_transcript_to_gene_mapping_qc.tsv"))
readr::write_tsv(matrix_qc, file.path(qc_dir, "GSE216907_gene_symbol_matrix_qc.tsv"))
readr::write_tsv(celltype_overlap, file.path(qc_dir, "GSE216907_overlap_with_GSE149512_refined_celltype_signatures.tsv"))
readr::write_tsv(major_overlap, file.path(qc_dir, "GSE216907_overlap_with_GSE149512_major_compartment_signatures.tsv"))

print(mapping_qc)
print(matrix_qc)
print(major_overlap)
print(celltype_overlap)

message("Done.")
