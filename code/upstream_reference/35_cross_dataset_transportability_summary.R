# scripts/35_cross_dataset_transportability_summary.R
# Purpose: combine GSE216907 and GSE45885 signature-transportability statistics into manuscript-ready summary tables

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)
library(stringr)

out_dir <- "results/transportability/cross_dataset"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

gse216907_file <- "results/transportability/GSE216907/GSE216907_signature_projection_NOA_contrast_statistics.tsv"
gse45885_file <- "results/transportability/GSE45885/GSE45885_signature_severity_gradient_statistics.tsv"

g216 <- read_tsv(gse216907_file, show_col_types = FALSE)
g45885 <- read_tsv(gse45885_file, show_col_types = FALSE)

# Keep the most useful GSE216907 contrast: NOA versus all non-NOA.
g216_main <- g216 %>%
  filter(contrast == "NOA_vs_all_non_NOA") %>%
  transmute(
    signature_level,
    signature_name,
    GSE216907_n_NOA = n_NOA,
    GSE216907_n_comparator = n_comparator,
    GSE216907_mean_difference_NOA_minus_nonNOA = mean_difference_NOA_minus_comparator,
    GSE216907_cohens_d_NOA_minus_nonNOA = cohens_d_NOA_minus_comparator,
    GSE216907_wilcox_p = wilcox_p,
    GSE216907_wilcox_BH_FDR = wilcox_BH_FDR
  )

g45885_main <- g45885 %>%
  transmute(
    signature_level,
    signature_name,
    GSE45885_n_samples = n_samples,
    GSE45885_spearman_rho_severity = spearman_rho,
    GSE45885_spearman_p = spearman_p,
    GSE45885_spearman_BH_FDR = spearman_BH_FDR,
    GSE45885_lm_beta_per_severity_unit = lm_beta_per_severity_unit,
    GSE45885_lm_p = lm_p,
    GSE45885_lm_BH_FDR = lm_BH_FDR,
    n_signature_genes,
    n_genes_present_GSE45885 = n_genes_present,
    percent_present_GSE45885 = percent_present
  )

combined <- full_join(
  g216_main,
  g45885_main,
  by = c("signature_level", "signature_name")
) %>%
  mutate(
    direction_GSE216907 = case_when(
      is.na(GSE216907_cohens_d_NOA_minus_nonNOA) ~ NA_character_,
      GSE216907_cohens_d_NOA_minus_nonNOA > 0 ~ "higher_in_NOA",
      GSE216907_cohens_d_NOA_minus_nonNOA < 0 ~ "lower_in_NOA",
      TRUE ~ "no_direction"
    ),
    direction_GSE45885 = case_when(
      is.na(GSE45885_spearman_rho_severity) ~ NA_character_,
      GSE45885_spearman_rho_severity > 0 ~ "increases_with_histology_severity",
      GSE45885_spearman_rho_severity < 0 ~ "decreases_with_histology_severity",
      TRUE ~ "no_direction"
    ),
    direction_concordance = case_when(
      direction_GSE216907 == "higher_in_NOA" &
        direction_GSE45885 == "increases_with_histology_severity" ~ "concordant_pathology_increase",
      direction_GSE216907 == "lower_in_NOA" &
        direction_GSE45885 == "decreases_with_histology_severity" ~ "concordant_pathology_decrease",
      is.na(direction_GSE216907) | is.na(direction_GSE45885) ~ "not_tested_in_both",
      TRUE ~ "discordant_or_context_dependent"
    ),
    evidence_tier = case_when(
      GSE216907_wilcox_BH_FDR < 0.05 &
        GSE45885_spearman_BH_FDR < 0.05 &
        direction_concordance %in% c("concordant_pathology_increase", "concordant_pathology_decrease") ~ "Tier_1_concordant_FDR_significant_both",
      GSE216907_wilcox_p < 0.05 &
        GSE45885_spearman_BH_FDR < 0.05 &
        direction_concordance %in% c("concordant_pathology_increase", "concordant_pathology_decrease") ~ "Tier_2_concordant_nominal_GSE216907_FDR_GSE45885",
      GSE45885_spearman_BH_FDR < 0.05 ~ "Tier_3_histology_gradient_only",
      GSE216907_wilcox_BH_FDR < 0.05 ~ "Tier_4_bulk_NOA_contrast_only",
      TRUE ~ "lower_or_context_dependent"
    )
  ) %>%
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
    desc(abs(GSE45885_spearman_rho_severity)),
    desc(abs(GSE216907_cohens_d_NOA_minus_nonNOA))
  )

major_summary <- combined %>%
  filter(signature_level == "major_compartment")

high_overlap_refined_summary <- combined %>%
  filter(signature_level == "refined_cell_type") %>%
  filter(is.na(percent_present_GSE45885) | percent_present_GSE45885 >= 70)

manuscript_compact <- combined %>%
  filter(
    signature_level == "major_compartment" |
      evidence_tier %in% c(
        "Tier_1_concordant_FDR_significant_both",
        "Tier_2_concordant_nominal_GSE216907_FDR_GSE45885",
        "Tier_3_histology_gradient_only"
      )
  ) %>%
  transmute(
    signature_level,
    signature_name,
    direction_GSE216907,
    GSE216907_cohens_d_NOA_minus_nonNOA,
    GSE216907_wilcox_BH_FDR,
    direction_GSE45885,
    GSE45885_spearman_rho_severity,
    GSE45885_spearman_BH_FDR,
    direction_concordance,
    evidence_tier
  )

write_tsv(combined, file.path(out_dir, "cross_dataset_all_signature_transportability_summary.tsv"))
write_tsv(major_summary, file.path(out_dir, "cross_dataset_major_compartment_transportability_summary.tsv"))
write_tsv(high_overlap_refined_summary, file.path(out_dir, "cross_dataset_high_overlap_refined_transportability_summary.tsv"))
write_tsv(manuscript_compact, file.path(out_dir, "cross_dataset_manuscript_compact_transportability_table.tsv"))

print(major_summary)
print(manuscript_compact)

message("Done.")
