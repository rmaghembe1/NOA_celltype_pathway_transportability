# scripts/22_list_GSE216907_files.R
# Purpose: list supplementary files for GSE216907

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(GEOquery)
library(readr)
library(tibble)
library(dplyr)

out_dir <- "results/qc/GSE216907"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("Listing GSE216907 supplementary files...")

supp <- getGEOSuppFiles("GSE216907", fetch_files = FALSE, makeDirectory = FALSE)

supp_tbl <- supp %>%
  as.data.frame() %>%
  rownames_to_column("file_url") %>%
  as_tibble()

write_tsv(
  supp_tbl,
  file.path(out_dir, "GSE216907_supplementary_file_inventory.tsv")
)

print(supp_tbl)

message("Done.")
