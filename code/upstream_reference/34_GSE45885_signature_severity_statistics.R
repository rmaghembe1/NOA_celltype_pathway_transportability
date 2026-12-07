# scripts/34_GSE45885_signature_severity_statistics.R
# Purpose: test ordered histology-severity gradients for GSE45885 signature scores

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)

score_file <- "results/pathway_scores/GSE45885/GSE45885_all_GSE149512_signature_scores.tsv"
out_dir <- "results/transportability/GSE45885"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

scores <- read_tsv(score_file, show_col_types = FALSE)

spearman_one <- function(df) {
  df <- df %>% filter(is.finite(score), is.finite(spermatogenic_failure_severity))
  if (nrow(df) < 5 || length(unique(df$spermatogenic_failure_severity)) < 3) {
    return(tibble(
      n_samples = nrow(df),
      spearman_rho = NA_real_,
      spearman_p = NA_real_,
      lm_beta_per_severity_unit = NA_real_,
      lm_p = NA_real_
    ))
  }

  ct <- suppressWarnings(cor.test(
    df$spermatogenic_failure_severity,
    df$score,
    method = "spearman",
    exact = FALSE
  ))

  fit <- lm(score ~ spermatogenic_failure_severity, data = df)
  fit_sum <- summary(fit)

  tibble(
    n_samples = nrow(df),
    spearman_rho = unname(ct$estimate),
    spearman_p = ct$p.value,
    lm_beta_per_severity_unit = unname(coef(fit)[["spermatogenic_failure_severity"]]),
    lm_p = fit_sum$coefficients["spermatogenic_failure_severity", "Pr(>|t|)"]
  )
}

severity_stats <- scores %>%
  group_by(signature_level, signature_name) %>%
  group_modify(~ spearman_one(.x)) %>%
  ungroup() %>%
  group_by(signature_level) %>%
  mutate(
    spearman_BH_FDR = p.adjust(spearman_p, method = "BH"),
    lm_BH_FDR = p.adjust(lm_p, method = "BH")
  ) %>%
  ungroup() %>%
  left_join(
    scores %>%
      distinct(signature_level, signature_name, n_signature_genes, n_genes_present, percent_present),
    by = c("signature_level", "signature_name")
  ) %>%
  arrange(signature_level, spearman_p)

major_stats <- severity_stats %>%
  filter(signature_level == "major_compartment")

high_overlap_refined_stats <- severity_stats %>%
  filter(signature_level == "refined_cell_type", percent_present >= 70)

write_tsv(
  severity_stats,
  file.path(out_dir, "GSE45885_signature_severity_gradient_statistics.tsv")
)

write_tsv(
  major_stats,
  file.path(out_dir, "GSE45885_major_compartment_severity_gradient_statistics.tsv")
)

write_tsv(
  high_overlap_refined_stats,
  file.path(out_dir, "GSE45885_high_overlap_refined_severity_gradient_statistics.tsv")
)

print(major_stats)
print(high_overlap_refined_stats)

message("Done.")
