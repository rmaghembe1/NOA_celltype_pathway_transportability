#!/usr/bin/env bash
set -euo pipefail

in_dir="data/raw/GSE216907/extracted"
out_dir="results/qc/GSE216907"
out_file="$out_dir/GSE216907_abundance_file_inventory.tsv"

mkdir -p "$out_dir"

printf "file\tn_rows_including_header\tn_features_estimated\tn_columns\theader\nfirst_feature\n" > "$out_file"

for f in "$in_dir"/*_abundance.tsv.gz; do
  base=$(basename "$f")
  n_rows=$(zcat "$f" | wc -l)
  n_features=$((n_rows - 1))
  header=$(zcat "$f" | head -n 1)
  n_cols=$(printf "%s\n" "$header" | awk -F'\t' '{print NF}')
  first_feature=$(zcat "$f" | sed -n '2p' | cut -f1)
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$base" "$n_rows" "$n_features" "$n_cols" "$header" "$first_feature" >> "$out_file"
done

cat "$out_file"
