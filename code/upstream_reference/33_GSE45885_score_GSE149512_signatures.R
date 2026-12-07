# scripts/33_GSE45885_score_GSE149512_signatures.R
# Purpose: project GSE149512-derived signatures into histology-resolved GSE45885 microarray expression data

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

expr_file <- "data/processed/GSE45885/GSE45885_gene_symbol_expression_matrix.tsv"
sample_file <- "data/metadata/GSE45885_sample_metadata_curated.tsv"
major_sig_file <- "results/celltype_signatures/GSE149512/GSE149512_major_compartment_signature_top100.tsv"
refined_sig_file <- "results/celltype_signatures/GSE149512/GSE149512_refined_celltype_signature_top50.tsv"

out_dir <- "results/pathway_scores/GSE45885"
fig_dir <- "results/figures/GSE45885"
qc_dir <- "results/qc/GSE45885"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

message("Reading expression and metadata...")
expr_tbl <- read_tsv(expr_file, show_col_types = FALSE)
sample_tbl <- read_tsv(sample_file, show_col_types = FALSE)

expr_mat <- expr_tbl %>%
  as.data.frame()

rownames(expr_mat) <- expr_mat$SYMBOL
expr_mat$SYMBOL <- NULL
expr_mat <- as.matrix(expr_mat)

# GSE45885 expression matrix is already log-scale microarray expression.
# Use gene-wise z-scores across samples.
z_expr <- t(scale(t(expr_mat)))
z_expr[is.na(z_expr)] <- 0

histology_levels <- c(
  "control_full_spermatogenesis",
  "NOA_postmeiotic_arrest",
  "NOA_meiotic_arrest",
  "NOA_premeiotic_arrest",
  "NOA_Sertoli_cell_only_syndrome"
)

severity_tbl <- tibble(
  histology_group_curated = histology_levels,
  spermatogenic_failure_severity = c(0, 1, 2, 3, 4)
)

score_signature_set <- function(sig_tbl, set_col, gene_col, prefix) {
  gene_universe <- rownames(z_expr)

  score_list <- sig_tbl %>%
    group_by(.data[[set_col]]) %>%
    summarise(
      signature_genes = list(unique(.data[[gene_col]])),
      .groups = "drop"
    )

  scores <- lapply(seq_len(nrow(score_list)), function(i) {
    set_name <- score_list[[set_col]][i]
    genes <- unlist(score_list$signature_genes[i])
    present <- intersect(genes, gene_universe)

    if (length(present) < 5) {
      score <- rep(NA_real_, ncol(z_expr))
    } else {
      score <- colMeans(z_expr[present, , drop = FALSE], na.rm = TRUE)
    }

    tibble(
      sample_id = colnames(z_expr),
      signature_level = prefix,
      signature_name = set_name,
      score = score,
      n_signature_genes = length(unique(genes)),
      n_genes_present = length(present),
      percent_present = 100 * length(present) / length(unique(genes))
    )
  }) %>%
    bind_rows()

  scores
}

major_sig <- read_tsv(major_sig_file, show_col_types = FALSE)
refined_sig <- read_tsv(refined_sig_file, show_col_types = FALSE)

major_scores <- score_signature_set(
  sig_tbl = major_sig,
  set_col = "major_compartment",
  gene_col = "gene",
  prefix = "major_compartment"
)

refined_scores <- score_signature_set(
  sig_tbl = refined_sig,
  set_col = "refined_cell_type",
  gene_col = "gene",
  prefix = "refined_cell_type"
)

all_scores <- bind_rows(major_scores, refined_scores) %>%
  left_join(
    sample_tbl %>% select(sample_id, histology_group_curated),
    by = "sample_id"
  ) %>%
  left_join(severity_tbl, by = "histology_group_curated") %>%
  mutate(
    histology_group_curated = factor(histology_group_curated, levels = histology_levels)
  )

write_tsv(
  all_scores %>% filter(signature_level == "major_compartment"),
  file.path(out_dir, "GSE45885_major_compartment_signature_scores.tsv")
)

write_tsv(
  all_scores %>% filter(signature_level == "refined_cell_type"),
  file.path(out_dir, "GSE45885_refined_celltype_signature_scores.tsv")
)

write_tsv(
  all_scores,
  file.path(out_dir, "GSE45885_all_GSE149512_signature_scores.tsv")
)

score_summary <- all_scores %>%
  group_by(signature_level, signature_name, histology_group_curated) %>%
  summarise(
    n_samples = n(),
    mean_score = mean(score, na.rm = TRUE),
    median_score = median(score, na.rm = TRUE),
    sd_score = sd(score, na.rm = TRUE),
    mean_percent_genes_present = mean(percent_present, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(signature_level, signature_name, histology_group_curated)

write_tsv(
  score_summary,
  file.path(out_dir, "GSE45885_signature_score_summary_by_histology.tsv")
)

projection_qc <- all_scores %>%
  group_by(signature_level, signature_name) %>%
  summarise(
    n_signature_genes = first(n_signature_genes),
    n_genes_present = first(n_genes_present),
    percent_present = first(percent_present),
    n_missing_scores = sum(is.na(score)),
    .groups = "drop"
  ) %>%
  arrange(signature_level, percent_present)

write_tsv(
  projection_qc,
  file.path(qc_dir, "GSE45885_signature_projection_qc.tsv")
)

# Wide matrices
major_wide <- all_scores %>%
  filter(signature_level == "major_compartment") %>%
  select(sample_id, histology_group_curated, spermatogenic_failure_severity, signature_name, score) %>%
  pivot_wider(names_from = signature_name, values_from = score)

refined_wide <- all_scores %>%
  filter(signature_level == "refined_cell_type") %>%
  select(sample_id, histology_group_curated, spermatogenic_failure_severity, signature_name, score) %>%
  pivot_wider(names_from = signature_name, values_from = score)

write_tsv(major_wide, file.path(out_dir, "GSE45885_major_compartment_signature_scores_wide.tsv"))
write_tsv(refined_wide, file.path(out_dir, "GSE45885_refined_celltype_signature_scores_wide.tsv"))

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

major_plot_tbl <- all_scores %>%
  filter(signature_level == "major_compartment")

p_major <- ggplot(
  major_plot_tbl,
  aes(x = histology_group_curated, y = score)
) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.12, height = 0), size = 1.5) +
  facet_wrap(~ signature_name, scales = "free_y", ncol = 2) +
  labs(
    title = "GSE45885 projection of GSE149512 major-compartment signatures",
    x = NULL,
    y = "Mean gene-wise z-score"
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    strip.text = element_text(size = 8)
  )

save_publication_figure(
  p_major,
  "GSE45885_major_compartment_signature_projection_by_histology_1800dpi",
  width = 10,
  height = 8
)

high_overlap_refined <- projection_qc %>%
  filter(signature_level == "refined_cell_type", percent_present >= 70) %>%
  pull(signature_name)

refined_plot_tbl <- all_scores %>%
  filter(signature_level == "refined_cell_type", signature_name %in% high_overlap_refined)

p_refined <- ggplot(
  refined_plot_tbl,
  aes(x = histology_group_curated, y = score)
) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.12, height = 0), size = 1.2) +
  facet_wrap(~ signature_name, scales = "free_y", ncol = 3) +
  labs(
    title = "GSE45885 projection of high-overlap refined GSE149512 signatures",
    x = NULL,
    y = "Mean gene-wise z-score"
  ) +
  theme_bw(base_size = 8) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    strip.text = element_text(size = 6)
  )

save_publication_figure(
  p_refined,
  "GSE45885_high_overlap_refined_signature_projection_by_histology_1800dpi",
  width = 13,
  height = 9
)

figure_manifest <- tibble(
  figure = c(
    "Major-compartment signature projection by histology",
    "High-overlap refined signature projection by histology"
  ),
  png_1800dpi = c(
    "GSE45885_major_compartment_signature_projection_by_histology_1800dpi.png",
    "GSE45885_high_overlap_refined_signature_projection_by_histology_1800dpi.png"
  ),
  tiff_1800dpi = c(
    "GSE45885_major_compartment_signature_projection_by_histology_1800dpi.tiff",
    "GSE45885_high_overlap_refined_signature_projection_by_histology_1800dpi.tiff"
  ),
  svg_editable = c(
    "GSE45885_major_compartment_signature_projection_by_histology_1800dpi.svg",
    "GSE45885_high_overlap_refined_signature_projection_by_histology_1800dpi.svg"
  )
)

write_tsv(
  figure_manifest,
  file.path(fig_dir, "GSE45885_signature_projection_figure_manifest.tsv")
)

print(projection_qc)
print(score_summary)
print(figure_manifest)

message("Done.")
