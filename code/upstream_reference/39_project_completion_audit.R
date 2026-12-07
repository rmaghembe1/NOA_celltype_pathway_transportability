# scripts/39_project_completion_audit.R
# Purpose: create a reproducibility/completion audit for the NOA cell-type transportability project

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

out_dir <- "results/project_audit"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

file_status <- function(path) {
  tibble(
    path = path,
    exists = file.exists(path),
    size_bytes = ifelse(file.exists(path), file.info(path)$size, NA_real_)
  )
}

script_files <- list.files("scripts", pattern = "\\.(R|sh)$", full.names = TRUE) %>%
  sort()

script_audit <- tibble(
  script = script_files,
  exists = file.exists(script_files),
  size_bytes = file.info(script_files)$size,
  phase = case_when(
    str_detect(script, "01_|02_") ~ "metadata_audit",
    str_detect(script, "03_|04_|05_|06_|07_|08_|09_|10_|11_|12_|14_|15_|16_|17_|18|19_|20_|21_") ~ "GSE149512_single_cell_reference",
    str_detect(script, "22_|23_|24_|25_|26_|27_|28_|29_") ~ "GSE216907_bulk_projection",
    str_detect(script, "30_|31_|32_|33_|34_") ~ "GSE45885_histology_validation",
    str_detect(script, "35_|36_|37_|38_") ~ "cross_dataset_transportability",
    str_detect(script, "39_") ~ "project_audit",
    TRUE ~ "other_or_manual"
  )
)

key_outputs <- c(
  "data/metadata/metadata_curated.tsv",
  "data/processed/GSE149512_primary_qc_filtered/GSE149512_primary_qc_filtered_sparse_matrix.rds",
  "data/processed/GSE149512_seurat/GSE149512_primary_qc_filtered_seurat_annotated_refined.rds",
  "results/celltype_signatures/GSE149512/GSE149512_refined_celltype_signature_top50.tsv",
  "results/celltype_signatures/GSE149512/GSE149512_major_compartment_signature_top100.tsv",
  "data/processed/GSE216907/GSE216907_gene_symbol_tpm_matrix_gencode_v39.tsv",
  "results/pathway_scores/GSE216907/GSE216907_all_GSE149512_signature_scores.tsv",
  "results/transportability/GSE216907/GSE216907_signature_projection_NOA_contrast_statistics.tsv",
  "data/processed/GSE45885/GSE45885_gene_symbol_expression_matrix.tsv",
  "data/metadata/GSE45885_sample_metadata_curated.tsv",
  "results/pathway_scores/GSE45885/GSE45885_all_GSE149512_signature_scores.tsv",
  "results/transportability/GSE45885/GSE45885_signature_severity_gradient_statistics.tsv",
  "results/transportability/cross_dataset/cross_dataset_all_signature_transportability_summary.tsv",
  "results/transportability/cross_dataset/main_table_major_compartment_cross_dataset_transportability.tsv",
  "results/transportability/cross_dataset/main_or_supp_strict_high_overlap_refined_cross_dataset_transportability.tsv",
  "results/transportability/cross_dataset/manuscript_ready_major_compartment_transportability_table.tsv",
  "results/transportability/cross_dataset/manuscript_ready_strict_refined_transportability_table.tsv"
)

key_output_audit <- map_dfr(key_outputs, file_status) %>%
  mutate(
    output_class = case_when(
      str_detect(path, "metadata") ~ "metadata",
      str_detect(path, "processed") ~ "processed_matrix_or_object",
      str_detect(path, "celltype_signatures") ~ "signature_gene_sets",
      str_detect(path, "pathway_scores") ~ "signature_scores",
      str_detect(path, "transportability") ~ "statistics_or_summary",
      TRUE ~ "other"
    )
  )

figure_files <- c(
  list.files("results/figures/GSE149512", pattern = "\\.(png|tiff|svg)$", full.names = TRUE),
  list.files("results/figures/GSE216907", pattern = "\\.(png|tiff|svg)$", full.names = TRUE),
  list.files("results/figures/GSE45885", pattern = "\\.(png|tiff|svg)$", full.names = TRUE),
  list.files("results/figures/cross_dataset", pattern = "\\.(png|tiff|svg)$", full.names = TRUE)
) %>%
  sort()

figure_audit <- tibble(
  figure_file = figure_files,
  exists = file.exists(figure_files),
  size_bytes = file.info(figure_files)$size,
  format = tools::file_ext(figure_files),
  figure_group = case_when(
    str_detect(figure_file, "GSE149512") ~ "GSE149512_single_cell",
    str_detect(figure_file, "GSE216907") ~ "GSE216907_bulk_projection",
    str_detect(figure_file, "GSE45885") ~ "GSE45885_histology_validation",
    str_detect(figure_file, "cross_dataset") ~ "cross_dataset_summary",
    TRUE ~ "other"
  ),
  dpi_expected = ifelse(format %in% c("png", "tiff"), "1800", "editable_vector_or_not_applicable")
)

phase_status <- tribble(
  ~phase, ~status, ~main_outputs, ~interpretation_status,
  "Metadata audit and curation", "complete", "metadata_curated.tsv; curated group-count tables", "Datasets and primary/validation roles defined",
  "GSE149512 single-cell reference", "complete", "QC-filtered Seurat object; refined annotations; canonical marker scores; signatures", "Single-cell reference supports germ-cell, somatic, vascular and immune/niche compartment definitions",
  "GSE216907 bulk RNA-seq projection", "complete", "GENCODE-mapped gene TPM/count matrices; signature scores; NOA contrast statistics", "NOA shows reduced germ-cell signatures and increased somatic/immune/stromal/interstitial signatures",
  "GSE45885 histology validation", "complete", "GPL6244 gene matrix; histology groups; severity-gradient statistics", "Histology severity tracks germ-cell programme loss and immune/stromal/vascular programme increase",
  "Cross-dataset transportability", "complete", "Tiered cross-dataset tables; major and refined heatmaps", "Major Tier 1 signatures: immune_myeloid, germ_cell, somatic_stromal, somatic_mixed",
  "Manuscript-ready tables and figures", "mostly_complete", "Figure manifests; manuscript-ready TSV tables; figure legend draft", "Ready for Results drafting; final figure numbering pending"
)

limitations_and_boundaries <- tribble(
  ~item, ~boundary,
  "Bulk transcriptomic interpretation", "Bulk shifts are partly compositional and should not be interpreted as pure per-cell differential expression.",
  "Biomarker framing", "The analysis supports transportable biological programmes, not standalone diagnostic biomarkers.",
  "GSE216907 comparator size", "Non-NOA comparator groups are small and heterogeneous; strongest claims should rely on cross-dataset concordance.",
  "GSE45885 platform overlap", "Major-compartment signatures have acceptable overlap; low-overlap refined spermatid signatures should remain supplementary or be interpreted cautiously.",
  "Sertoli/Leydig signals", "Sertoli and Leydig signatures show context-dependent behaviour and should not be overgeneralised as monotonic severity markers.",
  "Causal inference", "Transcriptomic transportability does not establish causality; it identifies reproducible cell-type/niche programme structure."
)

write_tsv(script_audit, file.path(out_dir, "project_script_audit.tsv"))
write_tsv(key_output_audit, file.path(out_dir, "project_key_output_audit.tsv"))
write_tsv(figure_audit, file.path(out_dir, "project_figure_audit.tsv"))
write_tsv(phase_status, file.path(out_dir, "project_phase_status_summary.tsv"))
write_tsv(limitations_and_boundaries, file.path(out_dir, "project_interpretation_boundaries.tsv"))

completion_summary <- tibble(
  audit_component = c(
    "n_scripts",
    "n_key_outputs_expected",
    "n_key_outputs_present",
    "n_figure_files",
    "n_png_figure_files",
    "n_tiff_figure_files",
    "n_svg_figure_files",
    "n_project_phases_complete_or_mostly_complete"
  ),
  value = c(
    nrow(script_audit),
    nrow(key_output_audit),
    sum(key_output_audit$exists),
    nrow(figure_audit),
    sum(figure_audit$format == "png"),
    sum(figure_audit$format == "tiff"),
    sum(figure_audit$format == "svg"),
    sum(phase_status$status %in% c("complete", "mostly_complete"))
  )
)

write_tsv(completion_summary, file.path(out_dir, "project_completion_summary.tsv"))

print(completion_summary)
print(phase_status)
print(limitations_and_boundaries)

message("Done.")
