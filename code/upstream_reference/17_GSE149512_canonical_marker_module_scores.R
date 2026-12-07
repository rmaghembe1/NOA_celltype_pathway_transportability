# scripts/17_GSE149512_canonical_marker_module_scores.R
# Purpose: validate provisional GSE149512 annotations using canonical testis marker module scores

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(Seurat)
library(dplyr)
library(readr)
library(tibble)
library(ggplot2)

obj_file <- "data/processed/GSE149512_seurat/GSE149512_primary_qc_filtered_seurat_annotated_provisional.rds"

out_dir <- "data/processed/GSE149512_seurat"
sig_dir <- "results/celltype_signatures/GSE149512"
qc_dir <- "results/qc/GSE149512"
fig_dir <- "results/figures/GSE149512"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(sig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

message("Reading annotated Seurat object...")
obj <- readRDS(obj_file)

marker_sets <- list(
  spermatogonia_early_germ = c("UTF1", "ID4", "FGFR3", "PIWIL2", "DMRT1", "MAGEA4", "TSPAN33", "KIT"),
  meiotic_spermatocyte = c("SYCP1", "SYCP2", "SYCP3", "SPO11", "DMC1", "MEIOB", "TEX101", "PIWIL1", "STRA8"),
  round_spermatid = c("ACRV1", "SPATA16", "SPACA1", "TNP1", "TNP2", "PRM1", "PRM2", "AKAP4"),
  elongating_late_spermatid = c("TNP1", "TNP2", "PRM1", "PRM2", "AKAP4", "ODF1", "ODF2", "SPEM1", "TSSK6"),
  Sertoli = c("SOX9", "WT1", "AMH", "CLU", "VIM", "GATA4", "DHH", "INHA", "CXADR"),
  Leydig = c("CYP17A1", "CYP11A1", "HSD3B2", "HSD17B3", "LHCGR", "INSL3", "STAR", "DLK1"),
  peritubular_myoid = c("ACTA2", "TAGLN", "MYH11", "MYL9", "CNN1", "TPM2", "NOTCH3", "PDGFRB"),
  fibroblast_ECM = c("COL1A1", "COL1A2", "COL3A1", "COL5A1", "DCN", "LUM", "FN1", "THY1", "PI16"),
  endothelial = c("PECAM1", "VWF", "KDR", "CLDN5", "EMCN", "TEK", "ERG", "ACKR1"),
  pericyte = c("RGS5", "CSPG4", "MCAM", "PDGFRB", "NOTCH3", "ACTA2", "GUCY1A3"),
  macrophage_myeloid = c("CD68", "LYZ", "C1QA", "C1QB", "C1QC", "TYROBP", "AIF1", "CD14", "FCGR2A"),
  inflammatory_myeloid = c("IL1B", "NLRP3", "TLR2", "C5AR1", "CYBB", "CLEC5A", "FCGR2A"),
  mast_cell = c("TPSAB1", "TPSB2", "CPA3", "CMA1", "KIT", "MS4A2", "HDC", "GATA2"),
  T_NK = c("CD3D", "CD3E", "CD3G", "NKG7", "GZMA", "GZMB", "GZMK", "PRF1", "KLRB1")
)

present_marker_sets <- lapply(marker_sets, function(x) intersect(x, rownames(obj)))

marker_presence <- tibble(
  module = names(marker_sets),
  n_markers_requested = vapply(marker_sets, length, integer(1)),
  n_markers_present = vapply(present_marker_sets, length, integer(1)),
  markers_present = vapply(present_marker_sets, paste, character(1), collapse = ", "),
  markers_missing = vapply(
    names(marker_sets),
    function(nm) paste(setdiff(marker_sets[[nm]], present_marker_sets[[nm]]), collapse = ", "),
    character(1)
  )
)

write_tsv(
  marker_presence,
  file.path(sig_dir, "GSE149512_canonical_marker_presence.tsv")
)

usable_sets <- present_marker_sets[vapply(present_marker_sets, length, integer(1)) >= 2]

message("Usable marker modules: ", paste(names(usable_sets), collapse = ", "))

obj <- AddModuleScore(
  object = obj,
  features = usable_sets,
  name = "canonical_score_",
  assay = DefaultAssay(obj)
)

score_columns <- paste0("canonical_score_", seq_along(usable_sets))
score_name_map <- tibble(
  score_column = score_columns,
  canonical_module = names(usable_sets)
)

write_tsv(
  score_name_map,
  file.path(sig_dir, "GSE149512_canonical_module_score_column_map.tsv")
)

meta <- obj@meta.data %>%
  as_tibble(rownames = "seurat_cell_barcode")

score_long <- meta %>%
  select(
    seurat_cell_barcode,
    seurat_clusters,
    disease_group_curated,
    provisional_cell_type,
    all_of(score_columns)
  ) %>%
  tidyr::pivot_longer(
    cols = all_of(score_columns),
    names_to = "score_column",
    values_to = "module_score"
  ) %>%
  left_join(score_name_map, by = "score_column")

cluster_score_summary <- score_long %>%
  group_by(seurat_clusters, provisional_cell_type, canonical_module) %>%
  summarise(
    n_cells = n(),
    median_score = median(module_score, na.rm = TRUE),
    mean_score = mean(module_score, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(as.integer(as.character(seurat_clusters)), desc(median_score))

cluster_top_modules <- cluster_score_summary %>%
  group_by(seurat_clusters, provisional_cell_type) %>%
  slice_max(median_score, n = 5, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(as.integer(as.character(seurat_clusters)), desc(median_score))

celltype_score_summary <- score_long %>%
  group_by(provisional_cell_type, canonical_module) %>%
  summarise(
    n_cells = n(),
    median_score = median(module_score, na.rm = TRUE),
    mean_score = mean(module_score, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(provisional_cell_type, desc(median_score))

write_tsv(
  cluster_score_summary,
  file.path(qc_dir, "GSE149512_canonical_module_scores_by_cluster.tsv")
)

write_tsv(
  cluster_top_modules,
  file.path(qc_dir, "GSE149512_canonical_top_modules_by_cluster.tsv")
)

write_tsv(
  celltype_score_summary,
  file.path(qc_dir, "GSE149512_canonical_module_scores_by_provisional_celltype.tsv")
)

saveRDS(
  obj,
  file.path(out_dir, "GSE149512_primary_qc_filtered_seurat_annotated_with_canonical_scores.rds")
)

p <- DotPlot(
  obj,
  features = unique(unlist(usable_sets)),
  group.by = "provisional_cell_type",
  assay = DefaultAssay(obj)
) +
  RotatedAxis() +
  ggtitle("Canonical marker expression by provisional cell type")

ggsave(
  file.path(fig_dir, "GSE149512_dotplot_canonical_markers_by_provisional_cell_type.png"),
  p,
  width = 16,
  height = 8,
  dpi = 300
)

print(marker_presence)
print(cluster_top_modules)

message("Done.")
message("Canonical-scored object written to: ", file.path(out_dir, "GSE149512_primary_qc_filtered_seurat_annotated_with_canonical_scores.rds"))
