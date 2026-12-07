# scripts/24_inventory_GSE216907_abundance_files.R
# Purpose: robust inventory of GSE216907 abundance.tsv.gz files

user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
}
.libPaths(c(user_lib, .libPaths()))

library(readr)
library(dplyr)
library(tibble)
library(stringr)

in_dir <- "data/raw/GSE216907/extracted"
out_dir <- "results/qc/GSE216907"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(in_dir, pattern = "_abundance\\.tsv\\.gz$", full.names = TRUE)

if (length(files) == 0) {
  stop("No abundance.tsv.gz files found in ", in_dir)
}

inventory <- lapply(files, function(f) {
  header <- readLines(gzfile(f), n = 1)
  first_data <- readLines(gzfile(f), n = 2)[2]
  n_rows <- length(readLines(gzfile(f)))
  n_features <- n_rows - 1
  n_cols <- length(strsplit(header, "\t", fixed = TRUE)[[1]])
  first_feature <- strsplit(first_data, "\t", fixed = TRUE)[[1]][1]

  tibble(
    file = basename(f),
    n_rows_including_header = n_rows,
    n_features_estimated = n_features,
    n_columns = n_cols,
    header = header,
    first_feature = first_feature
  )
}) %>%
  bind_rows() %>%
  arrange(file)

write_tsv(
  inventory,
  file.path(out_dir, "GSE216907_abundance_file_inventory.tsv")
)

print(inventory)

message("Done.")
