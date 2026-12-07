# scripts/01_download_geo_metadata.R
# Project: NOA cell-type pathway transportability
# Purpose: Download GEO metadata and create an initial dataset audit table
# Robust version: continues even if one GEO accession temporarily fails

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(user_lib, .libPaths()))

message("R library paths:")
print(.libPaths())

dir.create("data/metadata", recursive = TRUE, showWarnings = FALSE)
dir.create("results/metadata_audit", recursive = TRUE, showWarnings = FALSE)
dir.create("results/metadata_audit/logs", recursive = TRUE, showWarnings = FALSE)

cran_packages <- c(
  "BiocManager",
  "dplyr",
  "purrr",
  "stringr",
  "readr",
  "tibble"
)

for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org", lib = user_lib)
  }
}

if (!requireNamespace("GEOquery", quietly = TRUE)) {
  BiocManager::install("GEOquery", ask = FALSE, update = FALSE, lib = user_lib)
}

library(GEOquery)
library(dplyr)
library(purrr)
library(stringr)
library(readr)
library(tibble)

accessions <- c(
  "GSE149512",
  "GSE216907",
  "GSE45885",
  "GSE145467"
)

extract_geo_metadata <- function(gse_id) {
  message("Downloading metadata for: ", gse_id)

  out <- tryCatch(
    {
      gse <- getGEO(gse_id, GSEMatrix = TRUE, AnnotGPL = FALSE)

      if (length(gse) > 1) {
        message("Multiple platforms found for ", gse_id, ". Keeping all platform matrices.")
      }

      pd_list <- lapply(seq_along(gse), function(i) {
        eset <- gse[[i]]

        pd <- pData(eset) %>%
          as.data.frame() %>%
          rownames_to_column("sample_id")

        pd$accession <- gse_id
        pd$platform_index <- i
        pd$platform_id <- annotation(eset)

        pd
      })

      bind_rows(pd_list)
    },
    error = function(e) {
      warning("Failed to download ", gse_id, ": ", conditionMessage(e))

      tibble(
        sample_id = NA_character_,
        accession = gse_id,
        platform_index = NA_integer_,
        platform_id = NA_character_,
        download_status = "failed",
        download_error = conditionMessage(e)
      )
    }
  )

  out
}

metadata_list <- map(accessions, extract_geo_metadata)

metadata_raw <- bind_rows(metadata_list)

write_tsv(
  metadata_raw,
  "data/metadata/GEO_metadata_raw_GSE149512_GSE216907_GSE45885_GSE145467.tsv"
)

characteristics_cols <- grep(
  "^characteristics_ch1",
  names(metadata_raw),
  value = TRUE
)

if (length(characteristics_cols) == 0) {
  metadata_raw$characteristics_all <- NA_character_
} else {
  metadata_raw$characteristics_all <- apply(
    metadata_raw[, characteristics_cols, drop = FALSE],
    1,
    function(x) paste(na.omit(x), collapse = " | ")
  )
}

metadata_audit <- metadata_raw %>%
  mutate(
    sample_title = if ("title" %in% names(.)) title else NA_character_,
    source = if ("source_name_ch1" %in% names(.)) source_name_ch1 else NA_character_,
    download_status = if ("download_status" %in% names(.)) download_status else "success",
    download_error = if ("download_error" %in% names(.)) download_error else NA_character_,
    phenotype_raw = paste(sample_title, source, characteristics_all, sep = " | "),
    phenotype_raw_lower = str_to_lower(phenotype_raw),
    disease_group = case_when(
      download_status == "failed" ~ "download_failed",
      str_detect(phenotype_raw_lower, "azfa") ~ "AZFa_deletion",
      str_detect(phenotype_raw_lower, "klinefelter|\\bks\\b") ~ "Klinefelter_syndrome",
      str_detect(phenotype_raw_lower, "inoa|idiopathic") ~ "idiopathic_NOA",
      str_detect(phenotype_raw_lower, "non-obstructive|non obstructive|\\bnoa\\b") ~ "non_obstructive_azoospermia",
      str_detect(phenotype_raw_lower, "obstructive|\\boa\\b") ~ "obstructive_azoospermia",
      str_detect(phenotype_raw_lower, "varicocele|\\bva\\b") ~ "varicocele",
      str_detect(phenotype_raw_lower, "normal spermatogenesis") ~ "normal_spermatogenesis",
      str_detect(phenotype_raw_lower, "adult|normal|control") ~ "adult_control_or_normal",
      str_detect(phenotype_raw_lower, "child|paediatric|pediatric|puberty|infant") ~ "paediatric_reference",
      TRUE ~ "unclear"
    ),
    data_type = case_when(
      accession == "GSE149512" ~ "single_cell_RNA_seq",
      accession == "GSE216907" ~ "bulk_RNA_seq",
      accession %in% c("GSE45885", "GSE145467") ~ "microarray",
      TRUE ~ "unknown"
    ),
    analysis_role = case_when(
      accession == "GSE149512" ~ "primary_single_cell_reference",
      accession == "GSE216907" ~ "primary_bulk_projection",
      accession %in% c("GSE45885", "GSE145467") ~ "secondary_validation",
      TRUE ~ "undecided"
    )
  ) %>%
  select(
    accession,
    platform_id,
    platform_index,
    data_type,
    sample_id,
    sample_title,
    source,
    characteristics_all,
    phenotype_raw,
    disease_group,
    analysis_role,
    download_status,
    download_error,
    everything()
  )

write_tsv(
  metadata_audit,
  "results/metadata_audit/dataset_metadata_audit_initial.tsv"
)

summary_table <- metadata_audit %>%
  count(accession, platform_id, data_type, disease_group, analysis_role, download_status, name = "n_samples") %>%
  arrange(accession, platform_id, disease_group)

write_tsv(
  summary_table,
  "results/metadata_audit/dataset_group_counts_initial.tsv"
)

failed_table <- metadata_audit %>%
  filter(download_status == "failed") %>%
  select(accession, download_status, download_error) %>%
  distinct()

write_tsv(
  failed_table,
  "results/metadata_audit/failed_geo_downloads.tsv"
)

print(summary_table)

message("Done.")
message("Raw metadata written to: data/metadata/GEO_metadata_raw_GSE149512_GSE216907_GSE45885_GSE145467.tsv")
message("Audit table written to: results/metadata_audit/dataset_metadata_audit_initial.tsv")
message("Group counts written to: results/metadata_audit/dataset_group_counts_initial.tsv")
message("Failed downloads written to: results/metadata_audit/failed_geo_downloads.tsv")
