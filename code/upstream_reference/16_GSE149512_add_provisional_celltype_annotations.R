# scripts/16_GSE149512_add_provisional_celltype_annotations.R
# Purpose: add first-pass provisional biological annotations to GSE149512 Seurat clusters

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(Seurat)
library(readr)
library(dplyr)
library(tibble)
library(ggplot2)

obj_file <- "data/processed/GSE149512_seurat/GSE149512_primary_qc_filtered_seurat_preprocessed.rds"

out_dir <- "data/processed/GSE149512_seurat"
sig_dir <- "results/celltype_signatures/GSE149512"
qc_dir <- "results/qc/GSE149512"
fig_dir <- "results/figures/GSE149512"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(sig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

message("Reading Seurat object...")
obj <- readRDS(obj_file)

annotation <- tribble(
  ~seurat_clusters, ~provisional_cell_type, ~annotation_confidence, ~annotation_notes,
  "0",  "peritubular_myoid_contractile_stromal", "moderate", "MYOCD/MYH11/SERPINE1/VCAN/PDPN; idiopathic-NOA enriched; validate against ACTA2/TAGLN/MYH11.",
  "1",  "fibroblast_ECM_stromal", "moderate", "ADAMTS5/SCARA5/C6/C7/IGF1/COL5A2; idiopathic-NOA enriched stromal/ECM programme.",
  "2",  "KS_enriched_somatic_stromal_or_Sertoli_like", "low_to_moderate", "IGFBP6/FXYD1/MDK/XIST/DLK1/DPT; KS enriched; requires canonical Sertoli/stromal marker scoring.",
  "3",  "AZFa_enriched_peritubular_or_Sertoli_stromal", "low_to_moderate", "KRT17/DPEP1/APOE/PTGDS/ENG; AZFa enriched; mixed somatic/stromal signal possible.",
  "4",  "spermatid_germ_cell_subcluster", "low_to_moderate", "Adult-normal enriched; CATSPER1/LIN28A/ATP1A4 among top30; needs germ-stage marker scoring.",
  "5",  "AZFa_enriched_fibroblast_stromal", "moderate", "CFD/CLEC3B/FGF7/MEG3/LTBP4/IL34; AZFa enriched stromal/fibroblast-like.",
  "6",  "Sertoli_cell_like", "moderate", "DHH/GJB1/IGSF1/INHA/CXADR/ACE2; idiopathic-NOA enriched Sertoli-like programme.",
  "7",  "inflammatory_macrophage_monocyte", "high", "NLRP3/TLR2/C5AR1/CD163/IL1B/CYBB/LYZ/FCGR2A.",
  "8",  "elongating_late_spermatid", "high", "TNP1/TNP2/PRM2/AKAP4/FSCN3/TSSK6.",
  "9",  "spermatid_flagellar_germ_cell", "moderate_to_high", "WDR87/KIF4B/ELMO3/LRRC74B/PKDREJ/CDKL2; adult-normal enriched.",
  "10", "spermatid_germ_cell_subcluster", "moderate", "SPATA31E1/CCDC168/SPATA31D1/PRSS37/TXNDC2; adult-normal enriched.",
  "11", "Sertoli_cell_like", "moderate", "WT1/SOX9/NR0B1/PEG10/TOX among top30; idiopathic-NOA enriched Sertoli-like.",
  "12", "meiotic_spermatocyte", "high", "DMC1/SPO11/MEIOB/SYCP1/RAD51AP2/TEX101.",
  "13", "postmeiotic_spermatid", "moderate", "TMEM190/PFN3/CATSPER3/TEX43/SUN5; adult-normal enriched.",
  "14", "spermatid_germ_cell_subcluster", "moderate", "LRRC39/LINC01351 and spermatid-associated loci; adult-normal enriched.",
  "15", "mast_cell", "high", "CPA3/TPSAB1/TPSB2/CMA1/MS4A2/HDC/KIT/GATA2.",
  "16", "germ_cell_meiotic_or_postmeiotic", "moderate", "PIWIL1/HIST1H2AA/SLC2A14/LDHAL6B/PROK2; adult-normal enriched.",
  "17", "macrophage", "high", "CD68/TREM2/FOLR2/CD14/C1QA/C1QB/HLA-DRA/TYROBP.",
  "18", "spermatogenic_germ_cell_subcluster", "low_to_moderate", "TEX40/GLIPR1L1/UBE2C/GJA8; adult-normal enriched; validate stage.",
  "19", "endothelial_cell", "high", "ECSCR/CLDN5/TEK/EMCN/KDR/ERG/TIE1.",
  "20", "pericyte_vascular_smooth_muscle", "high", "CSPG4/MCAM/NOTCH3/RGS5/GUCY1A3/GUCY1B3/THBS1.",
  "21", "early_germ_cell_spermatogonia_or_early_spermatocyte", "moderate", "MAGEA4/RHOXF1/ESX1/CTAG2/GAGE genes; adult-normal enriched.",
  "22", "Sertoli_or_testicular_epithelial_secretory", "low_to_moderate", "EPPIN/GSTA1/GSTA2/GSTA3/APOA1/DEFB genes; AZFa enriched; validate carefully.",
  "23", "postmeiotic_spermatid", "moderate", "PIWIL3/TEX43 and postmeiotic-associated loci; adult-normal enriched.",
  "24", "spermatogonia_or_early_meiotic_germ_cell", "moderate", "TRIM71/FGFR3/PIWIL2/DND1/CTCFL/MAGEA4.",
  "25", "T_NK_cell", "high", "KLRB1/GZMA/NKG7/GZMK/PRF1/CD3D/CD3E/CD8A.",
  "26", "pericyte_smooth_muscle", "moderate_to_high", "TAGLN/RERGL/NDUFA4L2/GUCY1A3/PLN/CDH6.",
  "27", "endothelial_cell", "high", "VWF/ACKR1/SOX17/EMCN/CLEC14A/ESAM.",
  "28", "fibroblast_stromal", "moderate", "CD248/PI16/COL5A1/FN1/THY1/FSTL1/COL6A2/MMP2.",
  "29", "Sertoli_cell_like", "moderate", "TF/KEL/ULBP1/EGR4/MMP15/VSIG1/EPPIN; adult-normal enriched Sertoli-like/epithelial programme.",
  "30", "late_spermatid", "high", "PRM1/SPEM1/PRSS58/TUBA8/IQCF6.",
  "31", "meiotic_spermatocyte", "high", "SPO11/MEIOB/SYCP3/TEX101/TEX12/LY6K.",
  "32", "peritubular_myoid_contractile_stromal", "high", "TAGLN/TPM2/MYL9/ACTA2/PTGDS/CNN1/MFAP4.",
  "33", "spermatid_germ_cell_subcluster", "moderate", "ADAM18/TCP10/C7orf57/PROK2 and germ-cell loci; adult-normal enriched.",
  "34", "spermatid_with_erythroid_signal", "low_to_moderate", "HBA1/HBA2/HBB plus spermatid genes; possible ambient erythroid signal; inspect.",
  "35", "Leydig_cell", "high", "CYP17A1/LHCGR/INSL3/HSD3B2/CYP11A1/HSD17B6."
)

meta <- obj@meta.data %>%
  as_tibble(rownames = "seurat_cell_barcode") %>%
  mutate(seurat_clusters = as.character(seurat_clusters)) %>%
  left_join(annotation, by = "seurat_clusters")

if (any(is.na(meta$provisional_cell_type))) {
  stop("Some clusters are missing provisional annotations.")
}

rownames_meta <- meta$seurat_cell_barcode
meta_df <- as.data.frame(meta)
rownames(meta_df) <- rownames_meta

obj@meta.data <- meta_df[, setdiff(colnames(meta_df), "seurat_cell_barcode"), drop = FALSE]

celltype_counts <- obj@meta.data %>%
  as_tibble(rownames = "seurat_cell_barcode") %>%
  count(provisional_cell_type, name = "n_cells") %>%
  arrange(desc(n_cells))

celltype_by_group <- obj@meta.data %>%
  as_tibble(rownames = "seurat_cell_barcode") %>%
  count(provisional_cell_type, disease_group_curated, name = "n_cells") %>%
  group_by(provisional_cell_type) %>%
  mutate(
    celltype_total = sum(n_cells),
    percent_of_celltype = 100 * n_cells / celltype_total
  ) %>%
  ungroup() %>%
  arrange(provisional_cell_type, desc(percent_of_celltype))

write_tsv(annotation, file.path(sig_dir, "GSE149512_provisional_cluster_annotation_map.tsv"))
write_tsv(celltype_counts, file.path(qc_dir, "GSE149512_provisional_celltype_counts.tsv"))
write_tsv(celltype_by_group, file.path(qc_dir, "GSE149512_provisional_celltype_by_group_counts.tsv"))

p <- DimPlot(
  obj,
  reduction = "umap",
  group.by = "provisional_cell_type",
  label = TRUE,
  repel = TRUE,
  raster = TRUE
) +
  ggtitle("GSE149512 provisional cell-type annotation")

ggsave(
  file.path(fig_dir, "GSE149512_umap_by_provisional_cell_type.png"),
  p,
  width = 10,
  height = 8,
  dpi = 300
)

saveRDS(
  obj,
  file.path(out_dir, "GSE149512_primary_qc_filtered_seurat_annotated_provisional.rds")
)

print(celltype_counts)
print(celltype_by_group)

message("Done.")
message("Annotated Seurat object written to: ", file.path(out_dir, "GSE149512_primary_qc_filtered_seurat_annotated_provisional.rds"))
