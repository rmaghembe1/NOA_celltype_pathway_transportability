# scripts/03_list_GSE149512_files.R
# Purpose: list supplementary files available for GSE149512

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(GEOquery)
library(readr)
library(dplyr)
library(tibble)

dir.create("data/raw/GSE149512", recursive = TRUE, showWarnings = FALSE)
dir.create("results/qc/GSE149512", recursive = TRUE, showWarnings = FALSE)

supp <- getGEOSuppFiles(
  "GSE149512",
  makeDirectory = FALSE,
  baseDir = "data/raw/GSE149512",
  fetch_files = FALSE
)

supp_tbl <- supp %>%
  rownames_to_column("file_url_or_name")

write_tsv(
  supp_tbl,
  "results/qc/GSE149512/GSE149512_supplementary_files.tsv"
)

print(supp_tbl)
message("Done. File list written to results/qc/GSE149512/GSE149512_supplementary_files.tsv")
