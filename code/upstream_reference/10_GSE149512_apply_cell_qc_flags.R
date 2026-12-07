# scripts/10_GSE149512_apply_cell_qc_flags.R
# Purpose: evaluate candidate cell-level QC thresholds and create a filtered primary metadata table

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)

metadata_file <- "data/processed/GSE149512_primary_merged/GSE149512_primary_cell_metadata_with_qc.tsv"
out_dir <- "data/processed/GSE149512_primary_merged"
qc_dir <- "results/qc/GSE149512"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

qc_metadata <- read_tsv(metadata_file, show_col_types = FALSE)

candidate_thresholds <- tibble(
  threshold_name = c(
    "very_lenient_nFeature300_nCount300",
    "lenient_nFeature500_nCount500",
    "moderate_nFeature700_nCount700",
    "upper_only_nFeature8000",
    "recommended_nFeature500_nCount500_nFeature8000"
  ),
  min_nFeature_RNA = c(300, 500, 700, NA, 500),
  min_nCount_RNA = c(300, 500, 700, NA, 500),
  max_nFeature_RNA = c(Inf, Inf, Inf, 8000, 8000)
)

evaluate_threshold <- function(threshold_name, min_nFeature_RNA, min_nCount_RNA, max_nFeature_RNA) {
  keep <- rep(TRUE, nrow(qc_metadata))

  if (!is.na(min_nFeature_RNA)) {
    keep <- keep & qc_metadata$nFeature_RNA >= min_nFeature_RNA
  }

  if (!is.na(min_nCount_RNA)) {
    keep <- keep & qc_metadata$nCount_RNA >= min_nCount_RNA
  }

  if (is.finite(max_nFeature_RNA)) {
    keep <- keep & qc_metadata$nFeature_RNA <= max_nFeature_RNA
  }

  qc_metadata %>%
    mutate(keep = keep) %>%
    group_by(sample_id, sample_title, disease_group_curated) %>%
    summarise(
      threshold_name = threshold_name,
      n_cells_before = n(),
      n_cells_after = sum(keep),
      n_removed = n_cells_before - n_cells_after,
      percent_retained = 100 * n_cells_after / n_cells_before,
      .groups = "drop"
    )
}

threshold_retention_by_sample <- bind_rows(
  lapply(seq_len(nrow(candidate_thresholds)), function(i) {
    evaluate_threshold(
      threshold_name = candidate_thresholds$threshold_name[i],
      min_nFeature_RNA = candidate_thresholds$min_nFeature_RNA[i],
      min_nCount_RNA = candidate_thresholds$min_nCount_RNA[i],
      max_nFeature_RNA = candidate_thresholds$max_nFeature_RNA[i]
    )
  })
)

threshold_retention_global <- threshold_retention_by_sample %>%
  group_by(threshold_name) %>%
  summarise(
    n_cells_before = sum(n_cells_before),
    n_cells_after = sum(n_cells_after),
    n_removed = sum(n_removed),
    percent_retained = 100 * n_cells_after / n_cells_before,
    .groups = "drop"
  )

qc_metadata_flagged <- qc_metadata %>%
  mutate(
    pass_qc_recommended = nFeature_RNA >= 500 &
      nCount_RNA >= 500 &
      nFeature_RNA <= 8000,

    qc_reason = case_when(
      nFeature_RNA < 500 ~ "low_nFeature_RNA",
      nCount_RNA < 500 ~ "low_nCount_RNA",
      nFeature_RNA > 8000 ~ "high_nFeature_RNA_possible_doublet_or_high_complexity",
      TRUE ~ "pass"
    )
  )

recommended_retention_by_sample <- qc_metadata_flagged %>%
  group_by(sample_id, sample_title, disease_group_curated) %>%
  summarise(
    n_cells_before = n(),
    n_cells_after = sum(pass_qc_recommended),
    n_removed = n_cells_before - n_cells_after,
    percent_retained = 100 * n_cells_after / n_cells_before,
    median_nFeature_after = median(nFeature_RNA[pass_qc_recommended], na.rm = TRUE),
    median_nCount_after = median(nCount_RNA[pass_qc_recommended], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(sample_id)

recommended_retention_by_group <- qc_metadata_flagged %>%
  group_by(disease_group_curated) %>%
  summarise(
    n_samples = n_distinct(sample_id),
    n_cells_before = n(),
    n_cells_after = sum(pass_qc_recommended),
    n_removed = n_cells_before - n_cells_after,
    percent_retained = 100 * n_cells_after / n_cells_before,
    .groups = "drop"
  ) %>%
  arrange(disease_group_curated)

write_tsv(
  threshold_retention_global,
  file.path(qc_dir, "GSE149512_candidate_qc_threshold_retention_global.tsv")
)

write_tsv(
  threshold_retention_by_sample,
  file.path(qc_dir, "GSE149512_candidate_qc_threshold_retention_by_sample.tsv")
)

write_tsv(
  qc_metadata_flagged,
  file.path(out_dir, "GSE149512_primary_cell_metadata_with_qc_flags.tsv")
)

write_tsv(
  qc_metadata_flagged %>% filter(pass_qc_recommended),
  file.path(out_dir, "GSE149512_primary_cell_metadata_pass_qc.tsv")
)

write_tsv(
  recommended_retention_by_sample,
  file.path(qc_dir, "GSE149512_recommended_qc_retention_by_sample.tsv")
)

write_tsv(
  recommended_retention_by_group,
  file.path(qc_dir, "GSE149512_recommended_qc_retention_by_group.tsv")
)

print(threshold_retention_global)
print(recommended_retention_by_sample)
print(recommended_retention_by_group)

message("Done.")
message("QC flags written to: ", file.path(out_dir, "GSE149512_primary_cell_metadata_with_qc_flags.tsv"))
