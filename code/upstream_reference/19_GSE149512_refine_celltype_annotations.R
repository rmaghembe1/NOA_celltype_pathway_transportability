# scripts/19_GSE149512_refine_celltype_annotations.R
# Purpose: refine provisional cluster annotations after canonical marker scoring

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(Seurat)
library(dplyr)
library(readr)
library(tibble)

obj_file <- "data/processed/GSE149512_seurat/GSE149512_primary_qc_filtered_seurat_annotated_with_canonical_scores.rds"

out_dir <- "data/processed/GSE149512_seurat"
sig_dir <- "results/celltype_signatures/GSE149512"
qc_dir <- "results/qc/GSE149512"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(sig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(obj_file)

refined <- tribble(
  ~seurat_clusters, ~refined_cell_type, ~major_compartment, ~refined_confidence, ~refinement_note,
  "0",  "peritubular_myoid_contractile_stromal", "somatic_stromal", "high", "Strong peritubular/myoid canonical score with ECM signal.",
  "1",  "fibroblast_ECM_stromal", "somatic_stromal", "high", "Strong fibroblast/ECM canonical score.",
  "2",  "KS_enriched_fibroblast_stromal_Leydig_Sertoli_mixed", "somatic_mixed", "low_to_moderate", "Fibroblast/ECM highest, with Leydig and Sertoli signal; keep disease-enriched mixed somatic label.",
  "3",  "AZFa_enriched_peritubular_fibroblast_stromal", "somatic_stromal", "moderate_to_high", "Peritubular/myoid and fibroblast/ECM scores dominate.",
  "4",  "round_elongating_spermatid", "germ_cell", "high", "Round and elongating spermatid scores dominate.",
  "5",  "AZFa_enriched_fibroblast_ECM_stromal", "somatic_stromal", "high", "Fibroblast/ECM score dominates.",
  "6",  "Sertoli_cell_like", "somatic_Sertoli", "high", "Sertoli score dominates.",
  "7",  "inflammatory_macrophage_monocyte", "immune_myeloid", "high", "Inflammatory myeloid and macrophage scores dominate.",
  "8",  "elongating_late_spermatid", "germ_cell", "high", "Elongating/late spermatid score very high.",
  "9",  "spermatid_flagellar_germ_cell", "germ_cell", "moderate", "Round/elongating spermatid scores positive.",
  "10", "elongating_late_spermatid", "germ_cell", "high", "Elongating/late and round spermatid scores high.",
  "11", "Sertoli_cell_like", "somatic_Sertoli", "high", "Sertoli score dominates.",
  "12", "meiotic_spermatocyte", "germ_cell", "high", "Meiotic spermatocyte score dominates.",
  "13", "postmeiotic_round_spermatid", "germ_cell", "high", "Round spermatid and elongating scores high.",
  "14", "round_spermatid", "germ_cell", "moderate_to_high", "Round spermatid score dominates.",
  "15", "mast_cell", "immune_mast", "high", "Mast-cell score very high.",
  "16", "meiotic_postmeiotic_transition_germ_cell", "germ_cell", "moderate", "Meiotic, round and elongating spermatid scores all positive.",
  "17", "macrophage", "immune_myeloid", "high", "Macrophage/myeloid score dominates.",
  "18", "round_spermatid_like_germ_cell", "germ_cell", "moderate", "Round spermatid score dominates weakly/moderately.",
  "19", "endothelial_cell", "vascular_endothelial", "high", "Endothelial score dominates.",
  "20", "pericyte_peritubular_smooth_muscle", "vascular_mural_stromal", "high", "Peritubular/myoid and pericyte scores dominate.",
  "21", "postmeiotic_spermatid_biased_germ_cell", "germ_cell", "moderate", "Round/elongating spermatid scores exceed early germ score; refine away from spermatogonia.",
  "22", "Sertoli_or_testicular_epithelial_secretory", "somatic_Sertoli", "moderate_to_high", "Sertoli score dominates; retain epithelial/secretory caution.",
  "23", "postmeiotic_round_spermatid", "germ_cell", "high", "Round and elongating spermatid scores high.",
  "24", "spermatogonia_early_germ_cell", "germ_cell", "moderate_to_high", "Early germ-cell score is highest, with some spermatid signal.",
  "25", "T_NK_cell", "immune_lymphoid", "high", "T/NK score dominates.",
  "26", "peritubular_myoid_smooth_muscle", "vascular_mural_stromal", "high", "Peritubular/myoid and pericyte scores dominate.",
  "27", "endothelial_cell", "vascular_endothelial", "high", "Endothelial score dominates.",
  "28", "fibroblast_stromal", "somatic_stromal", "moderate_to_high", "Fibroblast/ECM score dominates; note possible ambient germ-cell signal.",
  "29", "Sertoli_cell_like", "somatic_Sertoli", "high", "Sertoli score dominates, despite some germ marker signal.",
  "30", "late_spermatid", "germ_cell", "high", "Late/elongating spermatid scores dominate.",
  "31", "meiotic_spermatocyte", "germ_cell", "high", "Meiotic spermatocyte score dominates.",
  "32", "peritubular_myoid_contractile_stromal", "somatic_stromal", "moderate_to_high", "Peritubular/myoid score dominates; possible ambient germ-cell signal.",
  "33", "meiotic_postmeiotic_germ_cell", "germ_cell", "moderate", "Meiotic score is highest; label as transition-like germ-cell cluster.",
  "34", "round_late_spermatid_with_erythroid_signal", "germ_cell", "moderate", "Round/elongating spermatid scores dominate; HBA/HBB suggest erythroid ambient signal.",
  "35", "Leydig_cell", "somatic_Leydig", "high", "Leydig score dominates."
)

meta <- obj@meta.data %>%
  as_tibble(rownames = "seurat_cell_barcode") %>%
  mutate(seurat_clusters = as.character(seurat_clusters)) %>%
  left_join(refined, by = "seurat_clusters")

if (any(is.na(meta$refined_cell_type))) {
  stop("Some clusters are missing refined annotations.")
}

rownames_meta <- meta$seurat_cell_barcode
meta_df <- as.data.frame(meta)
rownames(meta_df) <- rownames_meta
obj@meta.data <- meta_df[, setdiff(colnames(meta_df), "seurat_cell_barcode"), drop = FALSE]

refined_counts <- obj@meta.data %>%
  as_tibble(rownames = "seurat_cell_barcode") %>%
  count(refined_cell_type, major_compartment, name = "n_cells") %>%
  arrange(major_compartment, desc(n_cells))

refined_by_group <- obj@meta.data %>%
  as_tibble(rownames = "seurat_cell_barcode") %>%
  count(refined_cell_type, major_compartment, disease_group_curated, name = "n_cells") %>%
  group_by(refined_cell_type) %>%
  mutate(
    celltype_total = sum(n_cells),
    percent_of_celltype = 100 * n_cells / celltype_total
  ) %>%
  ungroup() %>%
  arrange(major_compartment, refined_cell_type, desc(percent_of_celltype))

major_by_group <- obj@meta.data %>%
  as_tibble(rownames = "seurat_cell_barcode") %>%
  count(major_compartment, disease_group_curated, name = "n_cells") %>%
  group_by(disease_group_curated) %>%
  mutate(
    group_total = sum(n_cells),
    percent_of_group = 100 * n_cells / group_total
  ) %>%
  ungroup() %>%
  arrange(disease_group_curated, desc(percent_of_group))

write_tsv(refined, file.path(sig_dir, "GSE149512_refined_cluster_annotation_map.tsv"))
write_tsv(refined_counts, file.path(qc_dir, "GSE149512_refined_celltype_counts.tsv"))
write_tsv(refined_by_group, file.path(qc_dir, "GSE149512_refined_celltype_by_group_counts.tsv"))
write_tsv(major_by_group, file.path(qc_dir, "GSE149512_major_compartment_by_group_counts.tsv"))

saveRDS(
  obj,
  file.path(out_dir, "GSE149512_primary_qc_filtered_seurat_annotated_refined.rds")
)

print(refined_counts)
print(major_by_group)

message("Done.")
