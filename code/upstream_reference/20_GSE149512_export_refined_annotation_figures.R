# scripts/20_GSE149512_export_refined_annotation_figures.R
# Purpose: export refined annotation figures as 1800 dpi PNG, 1800 dpi TIFF, and editable SVG

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(Seurat)
library(ggplot2)
library(dplyr)
library(readr)
library(tibble)

obj_file <- "data/processed/GSE149512_seurat/GSE149512_primary_qc_filtered_seurat_annotated_refined.rds"
fig_dir <- "results/figures/GSE149512"
qc_dir <- "results/qc/GSE149512"

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(obj_file)

save_publication_figure <- function(plot, filename_base, width, height) {
  png_file <- file.path(fig_dir, paste0(filename_base, ".png"))
  tiff_file <- file.path(fig_dir, paste0(filename_base, ".tiff"))
  svg_file <- file.path(fig_dir, paste0(filename_base, ".svg"))

  message("Saving PNG 1800 dpi: ", png_file)
  ggsave(png_file, plot = plot, width = width, height = height, dpi = 1800, limitsize = FALSE)
  gc()

  message("Saving TIFF 1800 dpi: ", tiff_file)
  ggsave(tiff_file, plot = plot, width = width, height = height, dpi = 1800, compression = "lzw", limitsize = FALSE)
  gc()

  message("Saving editable SVG: ", svg_file)
  grDevices::svg(svg_file, width = width, height = height, onefile = TRUE)
  print(plot)
  grDevices::dev.off()
  gc()
}

p_refined <- DimPlot(
  obj,
  reduction = "umap",
  group.by = "refined_cell_type",
  label = FALSE,
  raster = FALSE
) +
  ggtitle("GSE149512 refined cell-type annotation") +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 8)
  ) +
  guides(colour = guide_legend(override.aes = list(size = 3), ncol = 1))

save_publication_figure(
  p_refined,
  "GSE149512_umap_by_refined_cell_type_1800dpi",
  width = 9,
  height = 7
)

p_major <- DimPlot(
  obj,
  reduction = "umap",
  group.by = "major_compartment",
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  ggtitle("GSE149512 major compartments")

save_publication_figure(
  p_major,
  "GSE149512_umap_by_major_compartment_1800dpi",
  width = 7,
  height = 5
)

major_by_group <- read_tsv(
  file.path(qc_dir, "GSE149512_major_compartment_by_group_counts.tsv"),
  show_col_types = FALSE
)

p_major_bar <- major_by_group %>%
  mutate(
    disease_group_curated = factor(
      disease_group_curated,
      levels = c(
        "adult_normal_spermatogenesis",
        "idiopathic_NOA",
        "Klinefelter_syndrome",
        "AZFa_deletion"
      )
    )
  ) %>%
  ggplot(aes(x = disease_group_curated, y = percent_of_group, fill = major_compartment)) +
  geom_col(width = 0.8) +
  labs(
    title = "Major compartment composition by disease group",
    x = NULL,
    y = "Percentage of cells",
    fill = "Major compartment"
  ) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "right"
  )

save_publication_figure(
  p_major_bar,
  "GSE149512_major_compartment_composition_by_group_1800dpi",
  width = 8,
  height = 5
)

refined_by_group <- read_tsv(
  file.path(qc_dir, "GSE149512_refined_celltype_by_group_counts.tsv"),
  show_col_types = FALSE
)

p_refined_bar <- refined_by_group %>%
  mutate(
    disease_group_curated = factor(
      disease_group_curated,
      levels = c(
        "adult_normal_spermatogenesis",
        "idiopathic_NOA",
        "Klinefelter_syndrome",
        "AZFa_deletion"
      )
    )
  ) %>%
  ggplot(aes(x = disease_group_curated, y = percent_of_celltype, fill = refined_cell_type)) +
  geom_col(width = 0.8) +
  labs(
    title = "Refined cell-type distribution by disease group",
    x = NULL,
    y = "Percentage within refined cell type",
    fill = "Refined cell type"
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "right",
    legend.text = element_text(size = 5)
  )

save_publication_figure(
  p_refined_bar,
  "GSE149512_refined_celltype_distribution_by_group_1800dpi",
  width = 10,
  height = 6
)

manifest <- data.frame(
  figure = c(
    "UMAP by refined cell type",
    "UMAP by major compartment",
    "Major compartment composition by group",
    "Refined cell-type distribution by group"
  ),
  png_1800dpi = c(
    "GSE149512_umap_by_refined_cell_type_1800dpi.png",
    "GSE149512_umap_by_major_compartment_1800dpi.png",
    "GSE149512_major_compartment_composition_by_group_1800dpi.png",
    "GSE149512_refined_celltype_distribution_by_group_1800dpi.png"
  ),
  tiff_1800dpi = c(
    "GSE149512_umap_by_refined_cell_type_1800dpi.tiff",
    "GSE149512_umap_by_major_compartment_1800dpi.tiff",
    "GSE149512_major_compartment_composition_by_group_1800dpi.tiff",
    "GSE149512_refined_celltype_distribution_by_group_1800dpi.tiff"
  ),
  svg_editable = c(
    "GSE149512_umap_by_refined_cell_type_1800dpi.svg",
    "GSE149512_umap_by_major_compartment_1800dpi.svg",
    "GSE149512_major_compartment_composition_by_group_1800dpi.svg",
    "GSE149512_refined_celltype_distribution_by_group_1800dpi.svg"
  )
)

write.table(
  manifest,
  file.path(fig_dir, "GSE149512_refined_annotation_figure_manifest.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(manifest)
message("Done.")
