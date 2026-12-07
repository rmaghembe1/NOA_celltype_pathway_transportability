# scripts/30_list_GSE45885_files.R
# Purpose: list supplementary files and ExpressionSet availability for GSE45885

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(GEOquery)
library(readr)
library(tibble)
library(dplyr)

out_dir <- "results/qc/GSE45885"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("Listing GSE45885 supplementary files...")
supp <- getGEOSuppFiles("GSE45885", fetch_files = FALSE, makeDirectory = FALSE)

supp_tbl <- supp %>%
  as.data.frame() %>%
  rownames_to_column("file_url") %>%
  as_tibble()

write_tsv(
  supp_tbl,
  file.path(out_dir, "GSE45885_supplementary_file_inventory.tsv")
)

print(supp_tbl)

message("Checking GEO Series Matrix availability...")
gse <- getGEO("GSE45885", GSEMatrix = TRUE, getGPL = FALSE)

series_qc <- tibble(
  n_expression_sets = length(gse),
  class_first_object = class(gse[[1]])[1],
  n_features = nrow(exprs(gse[[1]])),
  n_samples = ncol(exprs(gse[[1]]))
)

write_tsv(
  series_qc,
  file.path(out_dir, "GSE45885_series_matrix_qc.tsv")
)

print(series_qc)

message("Done.")
