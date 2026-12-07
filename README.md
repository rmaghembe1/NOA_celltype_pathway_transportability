# Single-cell-informed transcriptomic projection in human non-obstructive azoospermia

Reproducibility code, signatures and processed analytical outputs — version 2.0.0.

Associated study: *Single-cell-informed transcriptomic projection resolves germ-cell stage representation and composition-linked immune-stromal signals in human non-obstructive azoospermia*.

## Reproduce the reported statistical results

This offline workflow starts from the supplied, hash-authenticated gene-level expression matrices and the fixed original/adult-normal/QC signature memberships and mapping decisions. It recreates the bulk projection scores and final inference, including sensitivity analyses and the additional tests shown in Figures 4–6. No credentials or network access are required after installing dependencies.

Tested Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3 (Linux). Use an isolated Python environment:

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -B reproduce.py --output reproduced_results
```

On Windows activate `.venv\Scripts\activate` in the appropriate shell. The output directory must not exist. The script checks release hashes, regenerates projection scores, runs inference using the regenerated scores, recalculates secondary tests, and compares all 14 scientific TSVs to accepted outputs. In the tested environment every table is byte-identical. Other numerical-library builds can introduce floating-point differences; verification allows absolute numerical tolerance 1e-10 while preserving text, missingness and significance classifications. `verification.json` records the result. The supplied `Verification.json` documents the original test, not results from a reader's machine.

## Contents

| Path | Role |
|---|---|
| `reproduce.py` | Single verified entry point for processed-matrix-to-statistics reproduction |
| `code/integrated_projection.py`, `code/statistical_inference.py`, `code/secondary_inference.py` | Projection, inference and secondary analyses |
| `data/processed/` | Gene-symbol TPM (GSE216907, 34,856 genes x 14 samples) and microarray (GSE45885, 20,003 genes x 31 samples) matrices |
| `inputs/` | Mapping and expression-filter audits, baseline reference scores, aggregate QC and expected projection tables |
| `expected/` | Accepted primary, sensitivity and descriptive statistical tables |
| `support/` | Gene memberships, donor support, annotation decisions, transcript mapping, aggregate reference specificity and QC, secondary results |
| `annotation/` | Frozen HGNC nomenclature snapshot |
| `code/upstream_reference/`, `code/reference_qc/`, `code/identifier_and_abundance_audit/`, `code/figure_source/` | Recovered historical and reference-dependent source code; see REFERENCE_RECONSTRUCTION.md |
| `reference_inputs/` | Curated reference replay inputs and explicit RDS requirements |
| `Release_lineage.tsv`, `Source_Lineage.tsv`, `Source_status.tsv`, `SHA256SUMS.tsv` | Source provenance, portability modifications and file integrity |

## Scientific definitions

Primary: five major-compartment and six maturation programmes from four adult-normal donors, conservative identity mapping, no additional low-expression filter. Baseline reference includes 16,688 adult-normal cells; the full 11-sample reference includes 50,685 filtered cells. Maturation eligibility is state- and donor-specific. One early-germ programme is unavailable after MT <10%; insufficient overlap is explicitly retained as a hold. Extended mapping is a sensitivity only. RNA-seq TPM >=1 in >=2 samples is a label-blind filter sensitivity, not the primary analysis.

Scores are means of gene-wise standardized expression (log2(TPM+1) for RNA-seq, existing log-scale array), with sample SD and constant rows set to zero; at least five recovered genes are required. Exact rank-sum permutation tests enumerate 3,003 allocations in the 8-NOA versus 6 heterogeneous-comparator analysis. Welch intervals are pointwise mean-difference intervals, not permutation-derived intervals. Histological categories and restricted subsets are explicit, with ordinal correlations as complementary analyses. BH correction is within each defined programme family, scenario, subset and test type. Composition-adjusted models use an expression-derived germ-cell proxy, not measured cell fractions. Historical mixed-reference scores are descriptive and historical evidence tiers are not used for the revised inference.

## Scope and limits

The validated run reproduces 1,143 projection groups (1,130 evaluable, 13 expected holds), 22,479 sample-score records, 1,200 adult-normal inference records (39 primary), and 213 secondary records. It does not freshly reconstruct the single-cell reference, regenerate doublet calls, rederive signatures, repeat upstream raw-transcript mapping, or redraw all figure images. The recovered code for these steps is supplied for transparency, with source provenance and required inputs described separately. The two large, exact hash-bound single-cell RDS objects and cell-level outputs are not included. Some historical scripts depend on the original project layout and optional inputs; they have not been re-executed in this portable package. Old inferential methods and tier outputs are superseded, not part of the recommended workflow. This is research code, not a clinical classifier or mechanistic proof.

Historical public release: https://github.com/rmaghembe1/NOA_celltype_pathway_transportability/releases/tag/v1.0.0 (preserved). See DATA_RIGHTS.md for third-party attribution and rights. Cite this version using its version-specific Zenodo DOI once the record is published.
