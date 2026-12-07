# scripts/29_GSE216907_signature_projection_statistics.R
# Purpose: simple effect-size statistics for GSE216907 signature projection

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)

score_file <- "results/pathway_scores/GSE216907/GSE216907_all_GSE149512_signature_scores.tsv"
out_dir <- "results/transportability/GSE216907"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

scores <- read_tsv(score_file, show_col_types = FALSE)

cohens_d <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  pooled_sd <- sqrt(((length(x) - 1) * var(x) + (length(y) - 1) * var(y)) / (length(x) + length(y) - 2))
  if (!is.finite(pooled_sd) || pooled_sd == 0) return(NA_real_)
  (mean(x) - mean(y)) / pooled_sd
}

compare_groups <- function(df, comparator_mode) {
  if (comparator_mode == "NOA_vs_all_non_NOA") {
    df2 <- df %>%
      mutate(contrast_group = ifelse(disease_group_curated == "non_obstructive_azoospermia", "NOA", "non_NOA"))
  } else if (comparator_mode == "NOA_vs_commercial_normal") {
    df2 <- df %>%
      filter(disease_group_curated %in% c("non_obstructive_azoospermia", "commercial_normal_testis")) %>%
      mutate(contrast_group = ifelse(disease_group_curated == "non_obstructive_azoospermia", "NOA", "commercial_normal"))
  } else {
    stop("Unknown comparator_mode")
  }

  df2 %>%
    group_by(signature_level, signature_name) %>%
    summarise(
      contrast = comparator_mode,
      n_NOA = sum(contrast_group == "NOA" & is.finite(score)),
      n_comparator = sum(contrast_group != "NOA" & is.finite(score)),
      mean_NOA = mean(score[contrast_group == "NOA"], na.rm = TRUE),
      mean_comparator = mean(score[contrast_group != "NOA"], na.rm = TRUE),
      median_NOA = median(score[contrast_group == "NOA"], na.rm = TRUE),
      median_comparator = median(score[contrast_group != "NOA"], na.rm = TRUE),
      mean_difference_NOA_minus_comparator = mean_NOA - mean_comparator,
      cohens_d_NOA_minus_comparator = cohens_d(
        score[contrast_group == "NOA"],
        score[contrast_group != "NOA"]
      ),
      wilcox_p = tryCatch(
        wilcox.test(score ~ contrast_group, data = cur_data(), exact = FALSE)$p.value,
        error = function(e) NA_real_
      ),
      .groups = "drop"
    )
}

stats_all <- bind_rows(
  compare_groups(scores, "NOA_vs_all_non_NOA"),
  compare_groups(scores, "NOA_vs_commercial_normal")
) %>%
  group_by(contrast) %>%
  mutate(wilcox_BH_FDR = p.adjust(wilcox_p, method = "BH")) %>%
  ungroup() %>%
  arrange(contrast, signature_level, desc(abs(cohens_d_NOA_minus_comparator)))

write_tsv(
  stats_all,
  file.path(out_dir, "GSE216907_signature_projection_NOA_contrast_statistics.tsv")
)

major_stats <- stats_all %>%
  filter(signature_level == "major_compartment")

high_overlap_refined_stats <- stats_all %>%
  filter(signature_level == "refined_cell_type") %>%
  left_join(
    scores %>%
      distinct(signature_level, signature_name, n_signature_genes, n_genes_present, percent_present),
    by = c("signature_level", "signature_name")
  ) %>%
  filter(percent_present >= 70)

write_tsv(
  major_stats,
  file.path(out_dir, "GSE216907_major_compartment_NOA_contrast_statistics.tsv")
)

write_tsv(
  high_overlap_refined_stats,
  file.path(out_dir, "GSE216907_high_overlap_refined_NOA_contrast_statistics.tsv")
)

print(major_stats)
print(high_overlap_refined_stats)

message("Done.")
