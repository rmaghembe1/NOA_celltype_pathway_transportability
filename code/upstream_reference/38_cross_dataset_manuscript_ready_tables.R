# scripts/38_cross_dataset_manuscript_ready_tables.R
# Purpose: make rounded, manuscript-ready cross-dataset tables

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)

in_dir <- "results/transportability/cross_dataset"
out_dir <- "results/transportability/cross_dataset"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

major <- read_tsv(
  file.path(in_dir, "main_table_major_compartment_cross_dataset_transportability.tsv"),
  show_col_types = FALSE
)

refined <- read_tsv(
  file.path(in_dir, "main_or_supp_strict_high_overlap_refined_cross_dataset_transportability.tsv"),
  show_col_types = FALSE
)

fmt_p <- function(x) {
  ifelse(
    is.na(x),
    NA_character_,
    ifelse(x < 0.001, formatC(x, format = "e", digits = 2), sprintf("%.3f", x))
  )
}

major_ready <- major %>%
  transmute(
    Signature = signature_name,
    `GSE216907 direction` = GSE216907_direction,
    `GSE216907 Cohen d` = sprintf("%.2f", GSE216907_cohens_d),
    `GSE216907 FDR` = fmt_p(GSE216907_FDR),
    `GSE45885 direction` = GSE45885_direction,
    `GSE45885 rho` = sprintf("%.2f", GSE45885_spearman_rho),
    `GSE45885 FDR` = fmt_p(GSE45885_FDR),
    `Evidence tier` = evidence_tier
  )

refined_ready <- refined %>%
  transmute(
    Signature = signature_name,
    `GSE216907 direction` = GSE216907_direction,
    `GSE216907 Cohen d` = sprintf("%.2f", GSE216907_cohens_d),
    `GSE216907 FDR` = fmt_p(GSE216907_FDR),
    `GSE45885 direction` = GSE45885_direction,
    `GSE45885 rho` = sprintf("%.2f", GSE45885_spearman_rho),
    `GSE45885 FDR` = fmt_p(GSE45885_FDR),
    `GSE45885 overlap (%)` = sprintf("%.0f", GSE45885_percent_present),
    `Evidence tier` = evidence_tier
  )

write_tsv(
  major_ready,
  file.path(out_dir, "manuscript_ready_major_compartment_transportability_table.tsv")
)

write_tsv(
  refined_ready,
  file.path(out_dir, "manuscript_ready_strict_refined_transportability_table.tsv")
)

print(major_ready)
print(refined_ready)

message("Done.")
