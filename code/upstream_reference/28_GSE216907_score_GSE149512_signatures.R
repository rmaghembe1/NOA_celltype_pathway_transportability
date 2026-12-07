# scripts/28_GSE216907_score_GSE149512_signatures.R
# Purpose: project GSE149512-derived signatures into GSE216907 gene-level TPM matrix

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)
library(stringr)
library(tidyr)
library(ggplot2)

expr_file <- "data/processed/GSE216907/GSE216907_gene_symbol_tpm_matrix_gencode_v39.tsv"
sample_file <- "results/qc/GSE216907/GSE216907_sample_table_from_abundance_files.tsv"
major_sig_file <- "results/celltype_signatures/GSE149512/GSE149512_major_compartment_signature_top100.tsv"
refined_sig_file <- "results/celltype_signatures/GSE149512/GSE149512_refined_celltype_signature_top50.tsv"

out_dir <- "results/pathway_scores/GSE216907"
fig_dir <- "results/figures/GSE216907"
qc_dir <- "results/qc/GSE216907"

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

# log2 TPM and gene-wise z-score across samples
log_expr <- log2(expr_mat + 1)

z_expr <- t(scale(t(log_expr)))
z_expr[is.na(z_expr)] <- 0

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
    sample_tbl %>% select(sample_id, sample_short, disease_group_curated),
    by = "sample_id"
  )

write_tsv(
  major_scores %>%
    left_join(sample_tbl %>% select(sample_id, sample_short, disease_group_curated), by = "sample_id"),
  file.path(out_dir, "GSE216907_major_compartment_signature_scores.tsv")
)

write_tsv(
  refined_scores %>%
    left_join(sample_tbl %>% select(sample_id, sample_short, disease_group_curated), by = "sample_id"),
  file.path(out_dir, "GSE216907_refined_celltype_signature_scores.tsv")
)

write_tsv(
  all_scores,
  file.path(out_dir, "GSE216907_all_GSE149512_signature_scores.tsv")
)

score_summary <- all_scores %>%
  group_by(signature_level, signature_name, disease_group_curated) %>%
  summarise(
    n_samples = n(),
    mean_score = mean(score, na.rm = TRUE),
    median_score = median(score, na.rm = TRUE),
    sd_score = sd(score, na.rm = TRUE),
    mean_percent_genes_present = mean(percent_present, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(signature_level, signature_name, disease_group_curated)

write_tsv(
  score_summary,
  file.path(out_dir, "GSE216907_signature_score_summary_by_group.tsv")
)

# Wide matrices for later plotting/statistics
major_wide <- major_scores %>%
  select(sample_id, signature_name, score) %>%
  pivot_wider(names_from = signature_name, values_from = score) %>%
  left_join(sample_tbl %>% select(sample_id, sample_short, disease_group_curated), by = "sample_id") %>%
  relocate(sample_id, sample_short, disease_group_curated)

refined_wide <- refined_scores %>%
  select(sample_id, signature_name, score) %>%
  pivot_wider(names_from = signature_name, values_from = score) %>%
  left_join(sample_tbl %>% select(sample_id, sample_short, disease_group_curated), by = "sample_id") %>%
  relocate(sample_id, sample_short, disease_group_curated)

write_tsv(major_wide, file.path(out_dir, "GSE216907_major_compartment_signature_scores_wide.tsv"))
write_tsv(refined_wide, file.path(out_dir, "GSE216907_refined_celltype_signature_scores_wide.tsv"))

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
  file.path(qc_dir, "GSE216907_signature_projection_qc.tsv")
)

# Figures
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
  filter(signature_level == "major_compartment") %>%
  mutate(
    disease_group_curated = factor(
      disease_group_curated,
      levels = c(
        "commercial_normal_testis",
        "obstructive_azoospermia",
        "varicocele",
        "non_obstructive_azoospermia"
      )
    )
  )

p_major <- ggplot(
  major_plot_tbl,
  aes(x = disease_group_curated, y = score)
) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(aes(shape = sample_short), position = position_jitter(width = 0.12, height = 0), size = 1.6) +
  facet_wrap(~ signature_name, scales = "free_y", ncol = 2) +
  labs(
    title = "GSE216907 projection of GSE149512 major-compartment signatures",
    x = NULL,
    y = "Mean gene-wise z-score"
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "none",
    strip.text = element_text(size = 8)
  )

save_publication_figure(
  p_major,
  "GSE216907_major_compartment_signature_projection_1800dpi",
  width = 9,
  height = 8
)

# Select refined signatures with at least 70% gene overlap
high_overlap_refined <- projection_qc %>%
  filter(signature_level == "refined_cell_type", percent_present >= 70) %>%
  pull(signature_name)

refined_plot_tbl <- all_scores %>%
  filter(signature_level == "refined_cell_type", signature_name %in% high_overlap_refined) %>%
  mutate(
    disease_group_curated = factor(
      disease_group_curated,
      levels = c(
        "commercial_normal_testis",
        "obstructive_azoospermia",
        "varicocele",
        "non_obstructive_azoospermia"
      )
    )
  )

p_refined <- ggplot(
  refined_plot_tbl,
  aes(x = disease_group_curated, y = score)
) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(aes(shape = sample_short), position = position_jitter(width = 0.12, height = 0), size = 1.4) +
  facet_wrap(~ signature_name, scales = "free_y", ncol = 3) +
  labs(
    title = "GSE216907 projection of high-overlap refined GSE149512 signatures",
    x = NULL,
    y = "Mean gene-wise z-score"
  ) +
  theme_bw(base_size = 8) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "none",
    strip.text = element_text(size = 6)
  )

save_publication_figure(
  p_refined,
  "GSE216907_high_overlap_refined_signature_projection_1800dpi",
  width = 12,
  height = 9
)

figure_manifest <- tibble(
  figure = c(
    "Major-compartment signature projection",
    "High-overlap refined signature projection"
  ),
  png_1800dpi = c(
    "GSE216907_major_compartment_signature_projection_1800dpi.png",
    "GSE216907_high_overlap_refined_signature_projection_1800dpi.png"
  ),
  tiff_1800dpi = c(
    "GSE216907_major_compartment_signature_projection_1800dpi.tiff",
    "GSE216907_high_overlap_refined_signature_projection_1800dpi.tiff"
  ),
  svg_editable = c(
    "GSE216907_major_compartment_signature_projection_1800dpi.svg",
    "GSE216907_high_overlap_refined_signature_projection_1800dpi.svg"
  )
)

write_tsv(
  figure_manifest,
  file.path(fig_dir, "GSE216907_signature_projection_figure_manifest.tsv")
)

print(projection_qc)
print(score_summary)
print(figure_manifest)

message("Done.")
