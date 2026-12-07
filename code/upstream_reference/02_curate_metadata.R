# scripts/02_curate_metadata.R
# Project: NOA cell-type pathway transportability
# Purpose: Manually curate phenotype labels after initial GEO metadata audit

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(dplyr)
library(stringr)
library(readr)
library(tibble)

dir.create("results/metadata_audit", recursive = TRUE, showWarnings = FALSE)
dir.create("data/metadata", recursive = TRUE, showWarnings = FALSE)

metadata <- read_tsv(
  "results/metadata_audit/dataset_metadata_audit_initial.tsv",
  show_col_types = FALSE
) %>%
  filter(
    accession %in% c("GSE149512", "GSE216907", "GSE45885", "GSE145467")
  )

metadata_curated <- metadata %>%
  mutate(
    download_status = if_else(is.na(download_status), "success", download_status),

    sample_text = paste(
      accession,
      sample_id,
      sample_title,
      source,
      characteristics_all,
      phenotype_raw,
      sep = " | "
    ),

    sample_text_lower = str_to_lower(sample_text),

    age_raw = str_match(sample_text, "age[: ]+([^|]+)")[, 2],
    diagnosis_raw = str_match(sample_text, "diagnosis[: ]+([^|]+)")[, 2],
    histology_raw = str_match(sample_text, "histopatological description[: ]+([^|]+)")[, 2],
    gse149512_group = str_match(sample_text, "group[: ]+([^|]+)")[, 2],

    disease_group_curated = case_when(
      download_status == "failed" ~ "download_failed",

      accession == "GSE149512" & str_detect(sample_text_lower, "azfa_del|azfa") ~ "AZFa_deletion",
      accession == "GSE149512" & str_detect(sample_text_lower, "ks_1|ks_2|ks_3|klinefelter") ~ "Klinefelter_syndrome",
      accession == "GSE149512" & str_detect(sample_text_lower, "inoa_1|inoa_2|inoa_3|idiopathic") ~ "idiopathic_NOA",
      accession == "GSE149512" & str_detect(sample_text_lower, "adult_1|adult_3|adult_4|adult_5") ~ "adult_normal_spermatogenesis",
      accession == "GSE149512" & str_detect(sample_text_lower, "2 yo|5 yo|8 yo|11 yo|17 yo") ~ "paediatric_or_adolescent_reference",
      accession == "GSE149512" & str_detect(sample_text_lower, "adult_2") ~ "ambiguous_NOA_adult_2",

      accession == "GSE216907" & str_detect(sample_text_lower, "non-obstructive azoospermia") ~ "non_obstructive_azoospermia",
      accession == "GSE216907" & str_detect(sample_text_lower, "obstructive azoospermia") ~ "obstructive_azoospermia",
      accession == "GSE216907" & str_detect(sample_text_lower, "varicocele") ~ "varicocele",
      accession == "GSE216907" & str_detect(sample_text_lower, "diagnosis: normal|normal \\[") ~ "commercial_normal_testis",

      accession == "GSE45885" & str_detect(sample_text_lower, "condition: control|full spermatogenesis") ~ "control_full_spermatogenesis",
      accession == "GSE45885" & str_detect(sample_text_lower, "premeiotic arrest") ~ "NOA_premeiotic_arrest",
      accession == "GSE45885" & str_detect(sample_text_lower, "postmeiotic arrest") ~ "NOA_postmeiotic_arrest",
      accession == "GSE45885" & str_detect(sample_text_lower, "meiotic arrest") ~ "NOA_meiotic_arrest",
      accession == "GSE45885" & str_detect(sample_text_lower, "sertoli cell only|sertoli-cell-only|sertoli cell only-syndrome") ~ "NOA_Sertoli_cell_only_syndrome",

      TRUE ~ disease_group
    ),

    broad_group_curated = case_when(
      disease_group_curated %in% c(
        "adult_normal_spermatogenesis",
        "control_full_spermatogenesis",
        "commercial_normal_testis"
      ) ~ "adult_or_commercial_control",

      disease_group_curated %in% c(
        "AZFa_deletion",
        "Klinefelter_syndrome",
        "idiopathic_NOA",
        "ambiguous_NOA_adult_2",
        "non_obstructive_azoospermia",
        "NOA_postmeiotic_arrest",
        "NOA_meiotic_arrest",
        "NOA_premeiotic_arrest",
        "NOA_Sertoli_cell_only_syndrome"
      ) ~ "NOA_or_spermatogenic_failure",

      disease_group_curated == "obstructive_azoospermia" ~ "obstructive_azoospermia",
      disease_group_curated == "varicocele" ~ "varicocele",
      disease_group_curated == "paediatric_or_adolescent_reference" ~ "paediatric_or_adolescent_reference",
      disease_group_curated == "download_failed" ~ "download_failed",

      TRUE ~ "unclear"
    ),

    analysis_role_curated = case_when(
      accession == "GSE149512" & disease_group_curated == "paediatric_or_adolescent_reference" ~ "developmental_reference_only",
      accession == "GSE149512" & disease_group_curated == "ambiguous_NOA_adult_2" ~ "sensitivity_or_manual_check",
      accession == "GSE149512" ~ "primary_single_cell_reference",

      accession == "GSE216907" ~ "primary_bulk_projection",

      accession == "GSE45885" & str_detect(disease_group_curated, "NOA_|control_full") ~ "histology_resolved_secondary_validation",

      accession == "GSE145467" & download_status == "failed" ~ "retry_later",

      TRUE ~ analysis_role
    ),

    include_primary_analysis = case_when(
      download_status == "failed" ~ FALSE,
      disease_group_curated %in% c("paediatric_or_adolescent_reference", "ambiguous_NOA_adult_2") ~ FALSE,
      TRUE ~ TRUE
    ),

    notes_curated = case_when(
      disease_group_curated == "paediatric_or_adolescent_reference" ~ "Do not mix with adult fertile controls; use only for developmental/contextual interpretation.",
      disease_group_curated == "ambiguous_NOA_adult_2" ~ "Metadata conflict: sample title suggests Adult_2, but disease state says NOA/pathologic. Exclude from primary contrast until manually verified.",
      disease_group_curated == "commercial_normal_testis" ~ "Commercial normal testis; use cautiously because age range and source differ from patient biopsies.",
      accession == "GSE145467" & download_status == "failed" ~ "GEO download timeout; retry later.",
      TRUE ~ NA_character_
    )
  )

write_tsv(
  metadata_curated,
  "data/metadata/metadata_curated.tsv"
)

write_tsv(
  metadata_curated,
  "results/metadata_audit/sample_metadata_curated.tsv"
)

curated_counts <- metadata_curated %>%
  count(
    accession,
    platform_id,
    data_type,
    disease_group_curated,
    broad_group_curated,
    analysis_role_curated,
    include_primary_analysis,
    name = "n_samples"
  ) %>%
  arrange(accession, disease_group_curated)

write_tsv(
  curated_counts,
  "results/metadata_audit/curated_group_counts.tsv"
)

manual_review <- metadata_curated %>%
  filter(
    disease_group_curated %in% c(
      "ambiguous_NOA_adult_2",
      "paediatric_or_adolescent_reference",
      "commercial_normal_testis",
      "download_failed"
    )
  ) %>%
  select(
    accession,
    sample_id,
    sample_title,
    disease_group_curated,
    broad_group_curated,
    analysis_role_curated,
    include_primary_analysis,
    notes_curated,
    phenotype_raw
  )

write_tsv(
  manual_review,
  "results/metadata_audit/manual_review_samples.tsv"
)

print(curated_counts)

message("Done.")
message("Curated metadata written to: data/metadata/metadata_curated.tsv")
message("Curated group counts written to: results/metadata_audit/curated_group_counts.tsv")
message("Manual review samples written to: results/metadata_audit/manual_review_samples.tsv")
