# scripts/25_build_GSE216907_transcript_matrices.R
# Purpose: build transcript-level estimated-count and TPM matrices from GSE216907 abundance files

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)
library(stringr)
library(purrr)

in_dir <- "data/raw/GSE216907/extracted"
out_dir <- "data/processed/GSE216907"
qc_dir <- "results/qc/GSE216907"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(in_dir, pattern = "_abundance\\.tsv\\.gz$", full.names = TRUE)

sample_table <- tibble(
  file = basename(files),
  path = files
) %>%
  mutate(
    sample_id = str_extract(file, "^GSM[0-9]+"),
    sample_short = str_remove(file, "^GSM[0-9]+_"),
    sample_short = str_remove(sample_short, "_abundance\\.tsv\\.gz$"),
    disease_group_curated = case_when(
      str_detect(sample_short, "^NOA") ~ "non_obstructive_azoospermia",
      str_detect(sample_short, "^OA") ~ "obstructive_azoospermia",
      str_detect(sample_short, "^VA") ~ "varicocele",
      str_detect(sample_short, "^CN|^AN") ~ "commercial_normal_testis",
      TRUE ~ "unknown"
    )
  ) %>%
  arrange(sample_id)

read_one <- function(path, sample_name) {
  read_tsv(path, show_col_types = FALSE) %>%
    select(target_id, est_counts, tpm) %>%
    rename(
      !!paste0(sample_name, "_est_counts") := est_counts,
      !!paste0(sample_name, "_tpm") := tpm
    )
}

message("Reading abundance files...")
abundance_list <- map2(sample_table$path, sample_table$sample_id, read_one)

message("Joining transcript tables...")
merged <- reduce(abundance_list, full_join, by = "target_id")

count_cols <- paste0(sample_table$sample_id, "_est_counts")
tpm_cols <- paste0(sample_table$sample_id, "_tpm")

counts <- merged %>%
  select(target_id, all_of(count_cols)) %>%
  rename_with(~ str_remove(.x, "_est_counts$"), all_of(count_cols))

tpm <- merged %>%
  select(target_id, all_of(tpm_cols)) %>%
  rename_with(~ str_remove(.x, "_tpm$"), all_of(tpm_cols))

write_tsv(sample_table, file.path(qc_dir, "GSE216907_sample_table_from_abundance_files.tsv"))
write_tsv(counts, file.path(out_dir, "GSE216907_transcript_est_counts_matrix.tsv"))
write_tsv(tpm, file.path(out_dir, "GSE216907_transcript_tpm_matrix.tsv"))

count_mat <- as.matrix(counts[, -1])
tpm_mat <- as.matrix(tpm[, -1])

matrix_qc <- tibble(
  matrix = c("transcript_est_counts", "transcript_tpm"),
  n_transcripts = c(nrow(counts), nrow(tpm)),
  n_samples = c(ncol(counts) - 1, ncol(tpm) - 1),
  n_missing_values = c(sum(is.na(count_mat)), sum(is.na(tpm_mat))),
  min_value = c(min(count_mat, na.rm = TRUE), min(tpm_mat, na.rm = TRUE)),
  max_value = c(max(count_mat, na.rm = TRUE), max(tpm_mat, na.rm = TRUE)),
  total_sum = c(sum(count_mat, na.rm = TRUE), sum(tpm_mat, na.rm = TRUE))
)

write_tsv(matrix_qc, file.path(qc_dir, "GSE216907_transcript_matrix_qc.tsv"))

print(sample_table)
print(matrix_qc)

message("Done.")
