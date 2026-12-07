#!/usr/bin/env bash
set -euo pipefail

mkdir -p data/raw/GSE216907
mkdir -p results/qc/GSE216907

url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE216nnn/GSE216907/suppl/GSE216907_RAW.tar"
out="data/raw/GSE216907/GSE216907_RAW.tar"

echo "Downloading GSE216907_RAW.tar..."
wget -c "$url" -O "$out"

echo "Archive size:"
ls -lh "$out"

echo "Listing archive contents..."
tar -tf "$out" > results/qc/GSE216907/GSE216907_RAW_tar_filelist.txt

echo "First 80 files:"
head -n 80 results/qc/GSE216907/GSE216907_RAW_tar_filelist.txt

echo "Done."
