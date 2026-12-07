#!/usr/bin/env bash
set -eu

PROJECT_DIR="${NOA_PROJECT_ROOT:-$PWD}"
EXTRACTED_DIR="${PROJECT_DIR}/data/raw/GSE149512/extracted"
QC_DIR="${PROJECT_DIR}/results/qc/GSE149512"

mkdir -p "${QC_DIR}"

OUT="${QC_DIR}/GSE149512_matrix_inventory.tsv"

echo -e "file\tn_rows_including_header\tn_genes_estimated\tn_columns_header\tn_cells_estimated\tfirst_gene\tsecond_gene" > "${OUT}"

for f in "${EXTRACTED_DIR}"/*.csv.gz; do
    echo "Processing $(basename "$f")..." >&2

    rows=$(gzip -cd "$f" | wc -l)
    genes=$((rows - 1))

    cols=$(gzip -cd "$f" | awk -F',' 'NR==1 {print NF; exit}')
    cells=$((cols - 1))

    first_gene=$(gzip -cd "$f" | awk -F',' 'NR==2 {gsub(/"/, "", $1); print $1; exit}')
    second_gene=$(gzip -cd "$f" | awk -F',' 'NR==3 {gsub(/"/, "", $1); print $1; exit}')

    echo -e "$(basename "$f")\t${rows}\t${genes}\t${cols}\t${cells}\t${first_gene}\t${second_gene}" >> "${OUT}"
done

echo
cat "${OUT}"
