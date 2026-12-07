# scripts/31_GSE45885_build_gene_symbol_matrix.R
# Purpose: build gene-symbol expression matrix from local GSE45885 Series Matrix using extracted GPL6244 platform table

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(GEOquery)
library(Biobase)
library(readr)
library(dplyr)
library(tibble)
library(stringr)

series_file <- "data/raw/GSE45885/GSE45885_series_matrix.txt.gz"
platform_table_file <- "data/raw/GSE45885/platform/GPL6244_platform_table.tsv"

out_dir <- "data/processed/GSE45885"
qc_dir <- "results/qc/GSE45885"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

message("Loading local GSE45885 Series Matrix...")
gse <- getGEO(filename = series_file, GSEMatrix = TRUE, getGPL = FALSE)

if (inherits(gse, "ExpressionSet")) {
  eset <- gse
} else {
  eset <- gse[[1]]
}

expr <- exprs(eset)
pheno <- pData(eset)

message("Expression dimensions:")
print(dim(expr))

pheno_tbl <- pheno %>%
  as.data.frame() %>%
  rownames_to_column("sample_id") %>%
  as_tibble()

write_tsv(pheno_tbl, file.path(qc_dir, "GSE45885_pheno_raw.tsv"))

message("Reading extracted GPL6244 platform table...")
platform_tbl <- read_tsv(
  platform_table_file,
  show_col_types = FALSE,
  guess_max = 100000
)

write_tsv(platform_tbl, file.path(qc_dir, "GPL6244_platform_table_raw.tsv"))

message("Platform annotation columns:")
print(colnames(platform_tbl))

id_col <- "ID"
symbol_col <- "Gene symbol"

if (!(id_col %in% colnames(platform_tbl))) {
  stop("ID column not found in GPL6244 platform table.")
}
if (!(symbol_col %in% colnames(platform_tbl))) {
  stop("Gene symbol column not found in GPL6244 platform table.")
}

probe_map <- platform_tbl %>%
  transmute(
    probe_id = as.character(.data[[id_col]]),
    raw_symbol = as.character(.data[[symbol_col]])
  ) %>%
  mutate(
    SYMBOL = raw_symbol,
    SYMBOL = str_replace_all(SYMBOL, " /// ", ";"),
    SYMBOL = str_replace_all(SYMBOL, " // ", ";"),
    SYMBOL = str_replace_all(SYMBOL, "///", ";"),
    SYMBOL = str_replace_all(SYMBOL, "//", ";"),
    SYMBOL = str_split(SYMBOL, ";"),
    SYMBOL = sapply(SYMBOL, function(x) {
      x <- trimws(x)
      x <- x[!is.na(x) & x != "" & x != "---" & x != "NA" & x != "na"]
      if (length(x) == 0) NA_character_ else x[1]
    })
  ) %>%
  filter(!is.na(probe_id), probe_id != "", !is.na(SYMBOL), SYMBOL != "") %>%
  arrange(probe_id, SYMBOL) %>%
  distinct(probe_id, .keep_all = TRUE)

expr_tbl <- expr %>%
  as.data.frame() %>%
  rownames_to_column("probe_id") %>%
  as_tibble() %>%
  mutate(probe_id = as.character(probe_id))

expr_mapped <- expr_tbl %>%
  inner_join(probe_map %>% select(probe_id, SYMBOL), by = "probe_id")

sample_cols <- setdiff(colnames(expr_mapped), c("probe_id", "SYMBOL"))

if (nrow(expr_mapped) == 0) {
  write_tsv(
    tibble(series_probe_id = head(expr_tbl$probe_id, 50)),
    file.path(qc_dir, "GSE45885_series_matrix_probe_id_examples.tsv")
  )
  write_tsv(
    tibble(platform_probe_id = head(probe_map$probe_id, 50)),
    file.path(qc_dir, "GPL6244_platform_probe_id_examples.tsv")
  )
  stop("No probes matched between GSE45885 Series Matrix and GPL6244 platform table.")
}

gene_expr <- expr_mapped %>%
  select(SYMBOL, all_of(sample_cols)) %>%
  group_by(SYMBOL) %>%
  summarise(across(all_of(sample_cols), ~ median(.x, na.rm = TRUE)), .groups = "drop") %>%
  arrange(SYMBOL)

write_tsv(probe_map, file.path(qc_dir, "GSE45885_probe_to_gene_symbol_mapping.tsv"))
write_tsv(gene_expr, file.path(out_dir, "GSE45885_gene_symbol_expression_matrix.tsv"))

mapping_qc <- tibble(
  metric = c(
    "n_expression_probes_total",
    "n_platform_annotation_rows",
    "n_platform_probes_mapped_to_symbol",
    "n_expression_probes_matched_to_symbol",
    "percent_expression_probes_matched_to_symbol",
    "n_gene_symbols_after_probe_collapse",
    "n_samples",
    "probe_id_column_used",
    "symbol_column_used",
    "mapping_source"
  ),
  value = c(
    nrow(expr_tbl),
    nrow(platform_tbl),
    nrow(probe_map),
    nrow(expr_mapped),
    100 * nrow(expr_mapped) / nrow(expr_tbl),
    nrow(gene_expr),
    length(sample_cols),
    id_col,
    symbol_col,
    "GPL6244_platform_table.tsv"
  )
)

expr_numeric <- as.matrix(gene_expr[, -1])

matrix_qc <- tibble(
  matrix = "GSE45885_gene_symbol_expression_matrix",
  n_genes = nrow(gene_expr),
  n_samples = length(sample_cols),
  n_missing_values = sum(is.na(expr_numeric)),
  min_value = min(expr_numeric, na.rm = TRUE),
  max_value = max(expr_numeric, na.rm = TRUE)
)

write_tsv(mapping_qc, file.path(qc_dir, "GSE45885_probe_to_gene_mapping_qc.tsv"))
write_tsv(matrix_qc, file.path(qc_dir, "GSE45885_gene_symbol_matrix_qc.tsv"))

print(mapping_qc)
print(matrix_qc)
message("Done.")
