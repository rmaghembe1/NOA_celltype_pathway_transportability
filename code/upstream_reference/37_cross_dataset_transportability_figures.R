# scripts/37_cross_dataset_transportability_figures.R
# Purpose: create compact cross-dataset transportability summary figures

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(stringr)

in_dir <- "results/transportability/cross_dataset"
fig_dir <- "results/figures/cross_dataset"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

major_file <- file.path(in_dir, "main_table_major_compartment_cross_dataset_transportability.tsv")
refined_file <- file.path(in_dir, "main_or_supp_strict_high_overlap_refined_cross_dataset_transportability.tsv")

major <- read_tsv(major_file, show_col_types = FALSE)
refined <- read_tsv(refined_file, show_col_types = FALSE)

save_publication_figure <- function(plot, filename_base, width, height) {
  png_file <- file.path(fig_dir, paste0(filename_base, ".png"))
  tiff_file <- file.path(fig_dir, paste0(filename_base, ".tiff"))
  svg_file <- file.path(fig_dir, paste0(filename_base, ".svg"))

  ggsave(png_file, plot = plot, width = width, height = height, dpi = 1800, limitsize = FALSE)
  ggsave(tiff_file, plot = plot, width = width, height = height, dpi = 1800, compression = "lzw", limitsize = FALSE)

  grDevices::svg(svg_file, width = width, height = height, onefile = TRUE)
  print(plot)
  grDevices::dev.off()
}

evidence_rank <- c(
  "Tier_1_concordant_FDR_significant_both",
  "Tier_2_concordant_nominal_GSE216907_FDR_GSE45885",
  "Tier_3_histology_gradient_only",
  "Tier_4_bulk_NOA_contrast_only",
  "lower_or_context_dependent"
)

direction_label <- function(x) {
  case_when(
    x %in% c("higher_in_NOA", "increases_with_histology_severity") ~ "Pathology-associated increase",
    x %in% c("lower_in_NOA", "decreases_with_histology_severity") ~ "Pathology-associated decrease",
    TRUE ~ "Context-dependent"
  )
}

# Major-compartment figure
major_order <- major %>%
  mutate(
    evidence_tier = factor(evidence_tier, levels = evidence_rank),
    abs_rho = abs(GSE45885_spearman_rho),
    abs_d = abs(GSE216907_cohens_d)
  ) %>%
  arrange(evidence_tier, desc(abs_rho), desc(abs_d)) %>%
  pull(signature_name)

major_long <- major %>%
  mutate(
    signature_name = factor(signature_name, levels = rev(major_order)),
    GSE216907_label = direction_label(GSE216907_direction),
    GSE45885_label = direction_label(GSE45885_direction),
    GSE216907_metric = GSE216907_cohens_d,
    GSE45885_metric = GSE45885_spearman_rho
  ) %>%
  select(
    signature_name,
    evidence_tier,
    GSE216907_metric,
    GSE216907_label,
    GSE216907_FDR,
    GSE45885_metric,
    GSE45885_label,
    GSE45885_FDR
  ) %>%
  pivot_longer(
    cols = c(GSE216907_metric, GSE45885_metric),
    names_to = "dataset_metric",
    values_to = "effect"
  ) %>%
  mutate(
    dataset = recode(
      dataset_metric,
      GSE216907_metric = "GSE216907\nNOA vs non-NOA\nCohen's d",
      GSE45885_metric = "GSE45885\nhistology severity\nSpearman rho"
    ),
    direction = ifelse(effect >= 0, "increase", "decrease"),
    label = sprintf("%.2f", effect)
  )

p_major <- ggplot(
  major_long,
  aes(x = dataset, y = signature_name, fill = effect)
) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = label), size = 2.7) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = "Effect"
  ) +
  labs(
    title = "Cross-dataset transportability of major-compartment signatures",
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 8),
    plot.title = element_text(face = "bold")
  )

save_publication_figure(
  p_major,
  "cross_dataset_major_compartment_transportability_heatmap_1800dpi",
  width = 7,
  height = 4.8
)

# Refined-signature figure
refined_order <- refined %>%
  mutate(
    evidence_tier = factor(evidence_tier, levels = evidence_rank),
    abs_rho = abs(GSE45885_spearman_rho),
    abs_d = abs(GSE216907_cohens_d)
  ) %>%
  arrange(evidence_tier, desc(abs_rho), desc(abs_d)) %>%
  pull(signature_name)

refined_long <- refined %>%
  mutate(
    signature_name = factor(signature_name, levels = rev(refined_order)),
    GSE216907_metric = GSE216907_cohens_d,
    GSE45885_metric = GSE45885_spearman_rho
  ) %>%
  select(
    signature_name,
    evidence_tier,
    GSE45885_percent_present,
    GSE216907_metric,
    GSE216907_FDR,
    GSE45885_metric,
    GSE45885_FDR
  ) %>%
  pivot_longer(
    cols = c(GSE216907_metric, GSE45885_metric),
    names_to = "dataset_metric",
    values_to = "effect"
  ) %>%
  mutate(
    dataset = recode(
      dataset_metric,
      GSE216907_metric = "GSE216907\nNOA vs non-NOA\nCohen's d",
      GSE45885_metric = "GSE45885\nhistology severity\nSpearman rho"
    ),
    label = sprintf("%.2f", effect)
  )

p_refined <- ggplot(
  refined_long,
  aes(x = dataset, y = signature_name, fill = effect)
) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = label), size = 2.5) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = "Effect"
  ) +
  labs(
    title = "Strict high-overlap refined signatures with cross-dataset support",
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 7),
    axis.text.y = element_text(size = 7),
    plot.title = element_text(face = "bold")
  )

save_publication_figure(
  p_refined,
  "cross_dataset_strict_refined_transportability_heatmap_1800dpi",
  width = 7,
  height = 4.8
)

figure_manifest <- tibble(
  figure = c(
    "Cross-dataset major-compartment transportability heatmap",
    "Cross-dataset strict refined-signature transportability heatmap"
  ),
  png_1800dpi = c(
    "cross_dataset_major_compartment_transportability_heatmap_1800dpi.png",
    "cross_dataset_strict_refined_transportability_heatmap_1800dpi.png"
  ),
  tiff_1800dpi = c(
    "cross_dataset_major_compartment_transportability_heatmap_1800dpi.tiff",
    "cross_dataset_strict_refined_transportability_heatmap_1800dpi.tiff"
  ),
  svg_editable = c(
    "cross_dataset_major_compartment_transportability_heatmap_1800dpi.svg",
    "cross_dataset_strict_refined_transportability_heatmap_1800dpi.svg"
  )
)

write_tsv(
  figure_manifest,
  file.path(fig_dir, "cross_dataset_transportability_figure_manifest.tsv")
)

print(figure_manifest)
message("Done.")
