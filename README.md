# NOA cell-type pathway transportability

This repository contains the reproducible workflow, curated metadata, signature resources, processed summary outputs and figure-generation materials supporting the manuscript:

Single-cell-informed transcriptomics reveals transportable germ-cell depletion and inflammatory niche remodelling in human non-obstructive azoospermia

## Study overview

This project implements a single-cell-informed transcriptomic transportability workflow for human non-obstructive azoospermia (NOA). Public human testis datasets were integrated to derive cell-type and major-compartment signatures from a single-cell reference and project them into independent bulk transcriptomic datasets.

The analysis uses:

- GSE149512 as the adult human testis single-cell reference.
- GSE216907 as an independent bulk RNA-seq NOA projection dataset.
- GSE45885 as a histology-resolved microarray validation dataset.

The workflow evaluates whether germ-cell, somatic, stromal, vascular and immune programmes derived from single-cell data are reproducibly detectable across independent datasets and whether they track NOA status and histological severity.

## Repository contents

scripts/        Analysis scripts
metadata/       Curated sample metadata
signatures/     Cell-type and major-compartment signature gene sets
results/        Processed results, tables, figures and audits
docs/           Reproducibility notes and manuscript repository statement
supplementary/  Supplementary tables or supporting files

Raw public datasets are not redistributed here because they are available from GEO.

## Data sources

- GSE149512: human testis single-cell transcriptomics
- GSE216907: bulk RNA-seq of NOA and comparator testicular samples
- GSE45885: histology-resolved testicular microarray dataset

## Main analysis concept

The workflow is designed for programme transportability, not standalone diagnostic classifier development. It tests whether single-cell-derived testicular programmes are reproducibly detectable in independent bulk datasets and whether they show concordant associations with NOA status and histological severity.

## Citation

If using this workflow or associated processed outputs, please cite the associated manuscript when available:

Maghembe, R. S. Single-cell-informed transcriptomics reveals transportable germ-cell depletion and inflammatory niche remodelling in human non-obstructive azoospermia.

## License

Code is released under the MIT License unless otherwise stated.
