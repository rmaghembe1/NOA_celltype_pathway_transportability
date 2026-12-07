# scripts/27_GSE216907_transcript_to_gene_matrices_gencode.R
# Purpose: map ENST transcript IDs to gene symbols using GENCODE GTF and aggregate GSE216907 transcript matrices to gene level

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)
library(stringr)

in_dir <- "data/processed/GSE216907"
qc_dir <- "results/qc/GSE216907"
sig_dir <- "results/celltype_signatures/GSE149512"
gtf_file <- "data/external_gene_sets/gencode/gencode.v39.annotation.gtf.gz"

dir.create(in_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

counts_file <- file.path(in_dir, "GSE216907_transcript_est_counts_matrix.tsv")
tpm_file <- file.path(in_dir, "GSE216907_transcript_tpm_matrix.tsv")

message("Reading transcript matrices...")
counts_tx <- read_tsv(counts_file, show_col_types = FALSE)
tpm_tx <- read_tsv(tpm_file, show_col_types = FALSE)

if (!identical(counts_tx$target_id, tpm_tx$target_id)) {
  stop("Transcript IDs do not match between count and TPM matrices.")
}

tx_ids_versioned <- counts_tx$target_id
tx_ids_unversioned <- str_remove(tx_ids_versioned, "\\.[0-9]+$")

message("Reading GENCODE transcript annotations...")
gtf <- read_tsv(
  gtf_file,
  comment = "#",
  col_names = c(
    "seqname", "source", "feature", "start", "end", "score",
    "strand", "frame", "attribute"
  ),
  show_col_types = FALSE
)

extract_attr <- function(x, key) {
  str_match(x, paste0(key, " \"([^\"]+)\""))[, 2]
}

tx_annot <- gtf %>%
  filter(feature == "transcript") %>%
  transmute(
    transcript_id_versioned = extract_attr(attribute, "transcript_id"),
    gene_id_versioned = extract_attr(attribute, "gene_id"),
    gene_name = extract_attr(attribute, "gene_name"),
    gene_type = extract_attr(attribute, "gene_type")
  ) %>%
  mutate(
    ENSEMBLTRANS = str_remove(transcript_id_versioned, "\\.[0-9]+$"),
    ENSEMBLGENE = str_remove(gene_id_versioned, "\\.[0-9]+$")
  ) %>%
  filter(!is.na(ENSEMBLTRANS), !is.na(gene_name), gene_name != "") %>%
  arrange(ENSEMBLTRANS, gene_name, gene_type) %>%
  distinct(ENSEMBLTRANS, .keep_all = TRUE)

map_tbl <- tibble(
  target_id = tx_ids_versioned,
  ENSEMBLTRANS = tx_ids_unversioned
) %>%
  left_join(tx_annot, by = "ENSEMBLTRANS")

write_tsv(
  map_tbl,
  file.path(qc_dir, "GSE216907_transcript_to_gene_symbol_mapping_gencode_v39.tsv")
)

message("Aggregating counts and TPM to GENCODE gene symbols...")

aggregate_to_gene <- function(mat_tbl, map_tbl) {
  sample_cols <- setdiff(colnames(mat_tbl), "target_id")

  mapped <- mat_tbl %>%
    left_join(
      map_tbl %>% select(target_id, gene_name, ENSEMBLGENE, gene_type),
      by = "target_id"
    ) %>%
    filter(!is.na(gene_name), gene_name != "")

  mapped %>%
    select(gene_name, all_of(sample_cols)) %>%
    group_by(gene_name) %>%
    summarise(across(all_of(sample_cols), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
    rename(SYMBOL = gene_name) %>%
    arrange(SYMBOL)
}

counts_gene <- aggregate_to_gene(counts_tx, map_tbl)
tpm_gene <- aggregate_to_gene(tpm_tx, map_tbl)

write_tsv(
  counts_gene,
  file.path(in_dir, "GSE216907_gene_symbol_est_counts_matrix_gencode_v39.tsv")
)

write_tsv(
  tpm_gene,
  file.path(in_dir, "GSE216907_gene_symbol_tpm_matrix_gencode_v39.tsv")
)

message("Auditing signature overlap...")

celltype_sig <- read_tsv(
  file.path(sig_dir, "GSE149512_refined_celltype_signature_top50.tsv"),
  show_col_types = FALSE
)

major_sig <- read_tsv(
  file.path(sig_dir, "GSE149512_major_compartment_signature_top100.tsv"),
  show_col_types = FALSE
)

gene_symbols_present <- counts_gene$SYMBOL

celltype_overlap <- celltype_sig %>%
  group_by(refined_cell_type) %>%
  summarise(
    n_signature_genes = n_distinct(gene),
    n_present_in_GSE216907 = n_distinct(gene[gene %in% gene_symbols_present]),
    percent_present = 100 * n_present_in_GSE216907 / n_signature_genes,
    missing_genes = paste(sort(setdiff(unique(gene), gene_symbols_present)), collapse = ", "),
    .groups = "drop"
  ) %>%
  arrange(percent_present)

major_overlap <- major_sig %>%
  group_by(major_compartment) %>%
  summarise(
    n_signature_genes = n_distinct(gene),
    n_present_in_GSE216907 = n_distinct(gene[gene %in% gene_symbols_present]),
    percent_present = 100 * n_present_in_GSE216907 / n_signature_genes,
    missing_genes = paste(sort(setdiff(unique(gene), gene_symbols_present)), collapse = ", "),
    .groups = "drop"
  ) %>%
  arrange(percent_present)

count_mat <- as.matrix(counts_gene[, -1])
tpm_mat <- as.matrix(tpm_gene[, -1])

mapping_qc <- tibble(
  metric = c(
    "n_transcripts_total",
    "n_transcripts_mapped_to_gencode_gene_name",
    "percent_transcripts_mapped_to_gencode_gene_name",
    "n_gene_symbols_after_aggregation",
    "n_samples"
  ),
  value = c(
    length(tx_ids_versioned),
    sum(!is.na(map_tbl$gene_name)),
    100 * sum(!is.na(map_tbl$gene_name)) / length(tx_ids_versioned),
    nrow(counts_gene),
    ncol(counts_gene) - 1
  )
)

matrix_qc <- tibble(
  matrix = c("gene_symbol_est_counts_gencode_v39", "gene_symbol_tpm_gencode_v39"),
  n_genes = c(nrow(counts_gene), nrow(tpm_gene)),
  n_samples = c(ncol(counts_gene) - 1, ncol(tpm_gene) - 1),
  n_missing_values = c(sum(is.na(count_mat)), sum(is.na(tpm_mat))),
  min_value = c(min(count_mat, na.rm = TRUE), min(tpm_mat, na.rm = TRUE)),
  max_value = c(max(count_mat, na.rm = TRUE), max(tpm_mat, na.rm = TRUE)),
  total_sum = c(sum(count_mat, na.rm = TRUE), sum(tpm_mat, na.rm = TRUE))
)

write_tsv(mapping_qc, file.path(qc_dir, "GSE216907_transcript_to_gene_mapping_qc_gencode_v39.tsv"))
write_tsv(matrix_qc, file.path(qc_dir, "GSE216907_gene_symbol_matrix_qc_gencode_v39.tsv"))
write_tsv(celltype_overlap, file.path(qc_dir, "GSE216907_overlap_with_GSE149512_refined_celltype_signatures_gencode_v39.tsv"))
write_tsv(major_overlap, file.path(qc_dir, "GSE216907_overlap_with_GSE149512_major_compartment_signatures_gencode_v39.tsv"))

print(mapping_qc)
print(matrix_qc)
print(major_overlap)
print(celltype_overlap)

message("Done.")
