# scripts/18_GSE149512_export_publication_figures.R
# Purpose: regenerate GSE149512 figures as 1800 dpi PNG, 1800 dpi TIFF, and editable SVG
# Note: uses base R grDevices::svg, so svglite is not required.

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(Seurat)
library(ggplot2)

obj_file <- "data/processed/GSE149512_seurat/GSE149512_primary_qc_filtered_seurat_annotated_with_canonical_scores.rds"
fig_dir <- "results/figures/GSE149512"

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

message("Reading canonical-scored Seurat object...")
obj <- readRDS(obj_file)

save_publication_figure <- function(plot, filename_base, width, height) {
  png_file <- file.path(fig_dir, paste0(filename_base, ".png"))
  tiff_file <- file.path(fig_dir, paste0(filename_base, ".tiff"))
  svg_file <- file.path(fig_dir, paste0(filename_base, ".svg"))

  message("Saving PNG 1800 dpi: ", png_file)
  ggsave(
    filename = png_file,
    plot = plot,
    width = width,
    height = height,
    dpi = 1800,
    limitsize = FALSE
  )
  gc()

  message("Saving TIFF 1800 dpi: ", tiff_file)
  ggsave(
    filename = tiff_file,
    plot = plot,
    width = width,
    height = height,
    dpi = 1800,
    compression = "lzw",
    limitsize = FALSE
  )
  gc()

  message("Saving editable SVG: ", svg_file)
  grDevices::svg(
    filename = svg_file,
    width = width,
    height = height,
    onefile = TRUE
  )
  print(plot)
  grDevices::dev.off()
  gc()
}

p_disease <- DimPlot(
  obj,
  reduction = "umap",
  group.by = "disease_group_curated",
  raster = FALSE
) +
  ggtitle("GSE149512 primary QC-filtered cells by disease group")

save_publication_figure(
  p_disease,
  "GSE149512_umap_by_disease_group_1800dpi",
  width = 5,
  height = 4
)

p_sample <- DimPlot(
  obj,
  reduction = "umap",
  group.by = "sample_id",
  raster = FALSE
) +
  ggtitle("GSE149512 primary QC-filtered cells by sample")

save_publication_figure(
  p_sample,
  "GSE149512_umap_by_sample_1800dpi",
  width = 5,
  height = 4
)

p_clusters <- DimPlot(
  obj,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  ggtitle("GSE149512 Seurat clusters")

save_publication_figure(
  p_clusters,
  "GSE149512_umap_by_seurat_clusters_1800dpi",
  width = 5,
  height = 4
)

p_celltype <- DimPlot(
  obj,
  reduction = "umap",
  group.by = "provisional_cell_type",
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  ggtitle("GSE149512 provisional cell-type annotation")

save_publication_figure(
  p_celltype,
  "GSE149512_umap_by_provisional_cell_type_1800dpi",
  width = 7,
  height = 5
)

canonical_genes <- c(
  "UTF1", "ID4", "FGFR3", "PIWIL2", "DMRT1", "MAGEA4", "KIT",
  "SYCP1", "SYCP3", "SPO11", "DMC1", "MEIOB", "TEX101", "PIWIL1",
  "TNP1", "TNP2", "PRM1", "PRM2", "AKAP4", "ODF1", "SPEM1", "TSSK6",
  "SOX9", "WT1", "AMH", "CLU", "VIM", "DHH", "INHA", "CXADR",
  "CYP17A1", "CYP11A1", "HSD3B2", "LHCGR", "INSL3", "STAR",
  "ACTA2", "TAGLN", "MYH11", "MYL9", "CNN1", "TPM2",
  "COL1A1", "COL1A2", "COL3A1", "COL5A1", "DCN", "LUM", "FN1", "THY1",
  "PECAM1", "VWF", "KDR", "CLDN5", "EMCN", "TEK", "ERG", "ACKR1",
  "RGS5", "CSPG4", "MCAM", "PDGFRB", "NOTCH3",
  "CD68", "LYZ", "C1QA", "C1QB", "TYROBP", "AIF1", "CD14",
  "IL1B", "NLRP3", "TLR2", "C5AR1", "CYBB",
  "TPSAB1", "TPSB2", "CPA3", "CMA1", "MS4A2", "HDC",
  "CD3D", "CD3E", "NKG7", "GZMA", "GZMK", "PRF1", "KLRB1"
)

canonical_genes <- intersect(canonical_genes, rownames(obj))

p_dot <- DotPlot(
  obj,
  features = canonical_genes,
  group.by = "provisional_cell_type",
  assay = DefaultAssay(obj)
) +
  RotatedAxis() +
  ggtitle("Canonical marker expression by provisional cell type")

save_publication_figure(
  p_dot,
  "GSE149512_dotplot_canonical_markers_by_provisional_cell_type_1800dpi",
  width = 10,
  height = 6
)

figure_manifest <- data.frame(
  figure = c(
    "UMAP by disease group",
    "UMAP by sample",
    "UMAP by Seurat clusters",
    "UMAP by provisional cell type",
    "Canonical marker dotplot"
  ),
  png_1800dpi = c(
    "GSE149512_umap_by_disease_group_1800dpi.png",
    "GSE149512_umap_by_sample_1800dpi.png",
    "GSE149512_umap_by_seurat_clusters_1800dpi.png",
    "GSE149512_umap_by_provisional_cell_type_1800dpi.png",
    "GSE149512_dotplot_canonical_markers_by_provisional_cell_type_1800dpi.png"
  ),
  tiff_1800dpi = c(
    "GSE149512_umap_by_disease_group_1800dpi.tiff",
    "GSE149512_umap_by_sample_1800dpi.tiff",
    "GSE149512_umap_by_seurat_clusters_1800dpi.tiff",
    "GSE149512_umap_by_provisional_cell_type_1800dpi.tiff",
    "GSE149512_dotplot_canonical_markers_by_provisional_cell_type_1800dpi.tiff"
  ),
  svg_editable = c(
    "GSE149512_umap_by_disease_group_1800dpi.svg",
    "GSE149512_umap_by_sample_1800dpi.svg",
    "GSE149512_umap_by_seurat_clusters_1800dpi.svg",
    "GSE149512_umap_by_provisional_cell_type_1800dpi.svg",
    "GSE149512_dotplot_canonical_markers_by_provisional_cell_type_1800dpi.svg"
  )
)

write.table(
  figure_manifest,
  file.path(fig_dir, "GSE149512_publication_figure_manifest.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(figure_manifest)

message("Done.")
