# scripts/36_cross_dataset_strict_main_tables.R
# Purpose: create strict main-text and supplement-ready cross-dataset transportability tables

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)

in_file <- "results/transportability/cross_dataset/cross_dataset_all_signature_transportability_summary.tsv"
out_dir <- "results/transportability/cross_dataset"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

x <- read_tsv(in_file, show_col_types = FALSE)

main_major <- x %>%
  filter(signature_level == "major_compartment") %>%
  transmute(
    signature_name,
    GSE216907_direction = direction_GSE216907,
    GSE216907_cohens_d = GSE216907_cohens_d_NOA_minus_nonNOA,
    GSE216907_FDR = GSE216907_wilcox_BH_FDR,
    GSE45885_direction = direction_GSE45885,
    GSE45885_spearman_rho = GSE45885_spearman_rho_severity,
    GSE45885_FDR = GSE45885_spearman_BH_FDR,
    direction_concordance,
    evidence_tier
  ) %>%
  arrange(
    factor(
      evidence_tier,
      levels = c(
        "Tier_1_concordant_FDR_significant_both",
        "Tier_2_concordant_nominal_GSE216907_FDR_GSE45885",
        "Tier_3_histology_gradient_only",
        "Tier_4_bulk_NOA_contrast_only",
        "lower_or_context_dependent"
      )
    ),
    desc(abs(GSE45885_spearman_rho))
  )

strict_refined <- x %>%
  filter(
    signature_level == "refined_cell_type",
    percent_present_GSE45885 >= 70,
    !is.na(GSE216907_wilcox_BH_FDR),
    !is.na(GSE45885_spearman_BH_FDR),
    GSE216907_wilcox_BH_FDR < 0.05,
    GSE45885_spearman_BH_FDR < 0.05,
    direction_concordance %in% c(
      "concordant_pathology_increase",
      "concordant_pathology_decrease"
    )
  ) %>%
  transmute(
    signature_name,
    GSE216907_direction = direction_GSE216907,
    GSE216907_cohens_d = GSE216907_cohens_d_NOA_minus_nonNOA,
    GSE216907_FDR = GSE216907_wilcox_BH_FDR,
    GSE45885_direction = direction_GSE45885,
    GSE45885_spearman_rho = GSE45885_spearman_rho_severity,
    GSE45885_FDR = GSE45885_spearman_BH_FDR,
    GSE45885_percent_present = percent_present_GSE45885,
    direction_concordance,
    evidence_tier
  ) %>%
  arrange(direction_concordance, desc(abs(GSE45885_spearman_rho)))

supplement_all <- x %>%
  arrange(
    signature_level,
    factor(
      evidence_tier,
      levels = c(
        "Tier_1_concordant_FDR_significant_both",
        "Tier_2_concordant_nominal_GSE216907_FDR_GSE45885",
        "Tier_3_histology_gradient_only",
        "Tier_4_bulk_NOA_contrast_only",
        "lower_or_context_dependent"
      )
    ),
    desc(abs(GSE45885_spearman_rho_severity))
  )

write_tsv(main_major, file.path(out_dir, "main_table_major_compartment_cross_dataset_transportability.tsv"))
write_tsv(strict_refined, file.path(out_dir, "main_or_supp_strict_high_overlap_refined_cross_dataset_transportability.tsv"))
write_tsv(supplement_all, file.path(out_dir, "supplement_all_signature_cross_dataset_transportability_ranked.tsv"))

print(main_major)
print(strict_refined)

message("Done.")
