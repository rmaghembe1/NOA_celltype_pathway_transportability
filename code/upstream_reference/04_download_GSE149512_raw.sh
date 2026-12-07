#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="${NOA_PROJECT_ROOT:-$PWD}"
RAW_DIR="${PROJECT_DIR}/data/raw/GSE149512"
QC_DIR="${PROJECT_DIR}/results/qc/GSE149512"

mkdir -p "${RAW_DIR}"
mkdir -p "${QC_DIR}"

cd "${RAW_DIR}"

URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE149nnn/GSE149512/suppl/GSE149512_RAW.tar"

echo "Downloading GSE149512_RAW.tar..."
wget -c "${URL}" -O GSE149512_RAW.tar

echo "Download complete."
echo "File size:"
ls -lh GSE149512_RAW.tar

echo "Listing archive contents..."
tar -tf GSE149512_RAW.tar > "${QC_DIR}/GSE149512_RAW_tar_filelist.txt"

echo "First 50 archive entries:"
head -n 50 "${QC_DIR}/GSE149512_RAW_tar_filelist.txt"

echo "Done."
echo "Archive file list written to: ${QC_DIR}/GSE149512_RAW_tar_filelist.txt"
