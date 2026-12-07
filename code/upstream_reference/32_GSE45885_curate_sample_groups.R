# scripts/32_GSE45885_curate_sample_groups.R
# Purpose: curate GSE45885 histology/sample groups using existing project metadata and GEO pheno table

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)
library(stringr)

qc_dir <- "results/qc/GSE45885"
out_meta <- "data/metadata/GSE45885_sample_metadata_curated.tsv"
dir.create(dirname(out_meta), recursive = TRUE, showWarnings = FALSE)

pheno_file <- file.path(qc_dir, "GSE45885_pheno_raw.tsv")
curated_file <- "data/metadata/metadata_curated.tsv"

pheno <- read_tsv(pheno_file, show_col_types = FALSE)
curated <- read_tsv(curated_file, show_col_types = FALSE)

message("GSE45885 pheno columns:")
print(colnames(pheno))

message("Project curated metadata columns:")
print(colnames(curated))

message("GSE45885 rows from project curated metadata:")
gse_curated <- curated %>%
  filter(if_any(everything(), ~ str_detect(as.character(.x), "GSE45885|GSM11182"))) 

print(gse_curated)

write_tsv(
  gse_curated,
  file.path(qc_dir, "GSE45885_rows_from_project_metadata_curated.tsv")
)

# Try to identify the sample-accession column in project metadata.
candidate_sample_cols <- c("sample_id", "geo_accession", "sample_accession", "gsm", "GSM", "accession")
sample_col <- candidate_sample_cols[candidate_sample_cols %in% colnames(curated)][1]

if (is.na(sample_col) || length(sample_col) == 0) {
  stop("Could not identify GSM/sample column in data/metadata/metadata_curated.tsv. Inspect printed columns.")
}

# Try to identify curated group columns.
candidate_group_cols <- c(
  "disease_group_curated", "group_curated", "histology_group_curated",
  "diagnosis_curated", "phenotype_curated", "sample_group"
)
group_col <- candidate_group_cols[candidate_group_cols %in% colnames(curated)][1]

if (is.na(group_col) || length(group_col) == 0) {
  stop("Could not identify curated group column in data/metadata/metadata_curated.tsv. Inspect printed columns.")
}

sample_tbl <- curated %>%
  filter(.data[[sample_col]] %in% pheno$sample_id | str_detect(as.character(.data[[sample_col]]), "GSM11182")) %>%
  transmute(
    sample_id = as.character(.data[[sample_col]]),
    histology_group_curated = as.character(.data[[group_col]])
  ) %>%
  filter(sample_id %in% pheno$sample_id) %>%
  distinct(sample_id, .keep_all = TRUE) %>%
  left_join(pheno, by = "sample_id")

if (nrow(sample_tbl) != nrow(pheno)) {
  warning("Curated sample table does not contain all pheno samples. Writing missing sample list.")
  missing <- tibble(sample_id = setdiff(pheno$sample_id, sample_tbl$sample_id))
  write_tsv(missing, file.path(qc_dir, "GSE45885_missing_curated_samples.tsv"))
}

group_counts <- sample_tbl %>%
  count(histology_group_curated, name = "n_samples") %>%
  arrange(histology_group_curated)

write_tsv(sample_tbl, out_meta)
write_tsv(group_counts, file.path(qc_dir, "GSE45885_curated_group_counts.tsv"))

print(sample_tbl %>% select(sample_id, histology_group_curated))
print(group_counts)

message("Done.")
