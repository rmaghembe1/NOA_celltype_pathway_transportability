#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) == 0) "--preflight" else args[[1]]

PROJECT <- normalizePath(Sys.getenv("NOA_PROJECT_ROOT", unset=getwd()), mustWork=TRUE)
REF_RDS <- file.path(PROJECT, "data/processed/GSE149512_seurat/GSE149512_primary_qc_filtered_seurat_annotated_refined.rds")
G216 <- file.path(PROJECT, "data/processed/GSE216907/GSE216907_gene_symbol_tpm_matrix_gencode_v39.tsv")
G458 <- file.path(PROJECT, "data/processed/GSE45885/GSE45885_gene_symbol_expression_matrix.tsv")
META216 <- file.path(PROJECT, "docs/manuscript_notes/phase4_GSE216907_major_compartment_signature_scores_wide.tsv")
META458 <- file.path(PROJECT, "docs/manuscript_notes/phase5_GSE45885_major_compartment_signature_scores_wide.tsv")
A4_SUPPORT <- file.path(PROJECT, "revision/PLOS_R1_20261020/R1_A4_normal_reference_feasibility_20261021T185039Z/A4_GSE149512_normal_major_compartment_support.tsv")

NORMAL_LABEL <- "adult_normal_spermatogenesis"
G216_NOA_LABEL <- "non_obstructive_azoospermia"
G216_COMPARATOR_LABELS <- c("obstructive_azoospermia", "varicocele", "commercial_normal_testis")
G458_SCOS_LABEL <- "NOA_Sertoli_cell_only_syndrome"
SUPPORTED <- c("germ_cell", "somatic_stromal", "somatic_Sertoli", "immune_myeloid", "vascular_endothelial")
SEED <- 149512L

die <- function(msg, code=1L) {
  cat("FINAL_STATUS=REFUSE_R1_A5\n", sep="")
  cat("ERROR=", msg, "\n", sep="")
  quit(save="no", status=code)
}

need_file <- function(p) {
  if (!file.exists(p)) die(paste0("MISSING_FILE:", p), 90L)
  if (Sys.readlink(p) != "") die(paste0("REFUSE_SYMLINK:", p), 91L)
  info <- file.info(p)
  if (is.na(info$size) || info$size <= 0) die(paste0("EMPTY_FILE:", p), 92L)
  invisible(info$size)
}

sha256_file <- function(p) {
  out <- suppressWarnings(system2("sha256sum", shQuote(p), stdout=TRUE, stderr=TRUE))
  if (length(out) < 1) return(NA_character_)
  strsplit(out[[1]], "[[:space:]]+")[[1]][1]
}

bh <- function(p) p.adjust(p, method="BH")

cohen_d <- function(x, y) {
  nx <- length(x); ny <- length(y)
  if (nx < 2 || ny < 2) return(NA_real_)
  sx <- stats::sd(x); sy <- stats::sd(y)
  sp <- sqrt(((nx-1)*sx^2 + (ny-1)*sy^2) / (nx+ny-2))
  if (!is.finite(sp) || sp == 0) return(NA_real_)
  (mean(x) - mean(y)) / sp
}

score_matrix <- function(expr, signatures, log2_tpm=FALSE) {
  if (log2_tpm) expr <- log2(expr + 1)
  mu <- rowMeans(expr)
  s <- apply(expr, 1, stats::sd)
  z <- sweep(expr, 1, mu, "-")
  good <- is.finite(s) & s > 0
  z[good, ] <- z[good, , drop=FALSE] / s[good]
  z[!good, ] <- 0
  out <- matrix(NA_real_, nrow=length(signatures), ncol=ncol(expr),
                dimnames=list(names(signatures), colnames(expr)))
  coverage <- data.frame()
  for (nm in names(signatures)) {
    genes <- intersect(signatures[[nm]], rownames(z))
    if (length(genes) >= 5) out[nm, ] <- colMeans(z[genes, , drop=FALSE])
    coverage <- rbind(coverage, data.frame(
      signature=nm,
      signature_genes=length(signatures[[nm]]),
      matched_genes=length(genes),
      matched_fraction=length(genes)/max(1,length(signatures[[nm]])),
      stringsAsFactors=FALSE
    ))
  }
  list(scores=out, coverage=coverage)
}

selftest <- function() {
  x <- c(1,2,3,4); y <- c(2,3,4,5)
  stopifnot(is.finite(cohen_d(x,y)))
  stopifnot(all.equal(bh(c(0.01,0.04,0.2)), p.adjust(c(0.01,0.04,0.2), "BH")))
  cat("SELFTEST=PASS\n")
}

preflight <- function() {
  for (p in c(REF_RDS,G216,G458,META216,META458,A4_SUPPORT)) {
    sz <- need_file(p)
    cat("READY=", sub(paste0("^", PROJECT, "/"), "", p), " BYTES=", sz, " SHA256=", sha256_file(p), "\n", sep="")
  }
  a4 <- read.delim(A4_SUPPORT, check.names=FALSE, stringsAsFactors=FALSE)
  req <- c("major_compartment","normal_cells","normal_donors_present","feasibility")
  if (!all(req %in% names(a4))) die("A4_SUPPORT_SCHEMA_MISMATCH", 93L)
  got <- sort(a4$major_compartment[a4$feasibility=="SUPPORTED_FOR_NORMAL_ONLY_DERIVATION"])
  if (!identical(got, sort(SUPPORTED))) {
    die(paste0("A4_SUPPORTED_SET_MISMATCH:", paste(got, collapse=",")), 94L)
  }

  m216 <- read.delim(META216, check.names=FALSE, stringsAsFactors=FALSE)
  req216 <- c("sample_id","sample_short","disease_group_curated")
  if (!all(req216 %in% names(m216))) die("G216_METADATA_SCHEMA_MISMATCH", 94L)
  g216tab <- table(m216$disease_group_curated)
  if (!identical(as.integer(g216tab[G216_NOA_LABEL]), 8L)) die("G216_EXPECTED_8_NOA", 94L)
  if (sum(m216$disease_group_curated %in% G216_COMPARATOR_LABELS) != 6L) die("G216_EXPECTED_6_COMPARATORS", 94L)
  if (!all(G216_COMPARATOR_LABELS %in% names(g216tab))) die("G216_COMPARATOR_LABEL_MISSING", 94L)

  m458 <- read.delim(META458, check.names=FALSE, stringsAsFactors=FALSE)
  req458 <- c("sample_id","histology_group_curated","spermatogenic_failure_severity")
  if (!all(req458 %in% names(m458))) die("G458_METADATA_SCHEMA_MISMATCH", 94L)
  if (nrow(m458) != 31L) die(paste0("G458_EXPECTED_31_SAMPLES_GOT_", nrow(m458)), 94L)
  if (sum(m458$histology_group_curated == G458_SCOS_LABEL) != 7L) die("G458_EXPECTED_7_SCOS", 94L)

  cat("NORMAL_LABEL=", NORMAL_LABEL, "\n", sep="")
  cat("G216_NOA_LABEL=", G216_NOA_LABEL, "\n", sep="")
  cat("G216_COMPARATOR_LABELS=", paste(G216_COMPARATOR_LABELS, collapse=","), "\n", sep="")
  cat("G458_SCOS_LABEL=", G458_SCOS_LABEL, "\n", sep="")
  cat("SUPPORTED_COMPARTMENTS=", paste(SUPPORTED, collapse=","), "\n", sep="")
  cat("NETWORK_REQUESTS_PLANNED=0\nSOURCE_FILES_TO_MODIFY=0\nGIT_WRITES_PLANNED=0\n")
  cat("FINAL_STATUS=PASS_R1_A5_R3_PREFLIGHT_ONLY\n")
}

execute <- function() {
  preflight()
  # Use the active R library paths.
  suppressPackageStartupMessages({
    library(SeuratObject)
    library(Matrix)
  })
  set.seed(SEED)

  cat("SEURATOBJECT_VERSION=", as.character(packageVersion("SeuratObject")), "\n", sep="")
  cat("MATRIX_VERSION=", as.character(packageVersion("Matrix")), "\n", sep="")

  obj <- readRDS(REF_RDS)
  if (!inherits(obj, "Seurat")) die("REFERENCE_OBJECT_NOT_SEURAT", 95L)
  if (ncol(obj) != 50685L) die(paste0("REFERENCE_CELL_COUNT_MISMATCH:", ncol(obj)), 95L)
  if (nrow(obj) != 44453L) die(paste0("REFERENCE_FEATURE_COUNT_MISMATCH:", nrow(obj)), 95L)
  if (!"RNA" %in% names(obj@assays)) die("RNA_ASSAY_MISSING", 95L)
  meta <- obj@meta.data
  reqm <- c("sample_id","disease_group_curated","major_compartment")
  if (!all(reqm %in% names(meta))) die("REF_METADATA_SCHEMA_MISMATCH", 96L)

  normal_all <- rownames(meta)[meta$disease_group_curated == NORMAL_LABEL]
  if (length(normal_all) != 16688L) {
    die(paste0("EXPECTED_16688_NORMAL_CELLS_GOT_", length(normal_all)), 97L)
  }
  normal_cells <- rownames(meta)[meta$disease_group_curated == NORMAL_LABEL &
                                  meta$major_compartment %in% SUPPORTED]
  if (length(normal_cells) == 0) die("NO_NORMAL_SUPPORTED_CELLS", 97L)

  sm <- meta[normal_cells, , drop=FALSE]
  donor_counts <- as.data.frame.matrix(table(sm$sample_id, sm$major_compartment))
  for (nm in SUPPORTED) if (!nm %in% colnames(donor_counts)) donor_counts[[nm]] <- 0
  donor_counts <- donor_counts[, SUPPORTED, drop=FALSE]
  if (nrow(donor_counts) != 4) die(paste0("EXPECTED_4_NORMAL_DONORS_GOT_", nrow(donor_counts)), 98L)
  if (any(donor_counts == 0)) die("SUPPORTED_COMPARTMENT_ABSENT_IN_A_NORMAL_DONOR", 99L)

  counts_all <- GetAssayData(obj, assay="RNA", layer="counts")
  if (nrow(counts_all) != 44453L || ncol(counts_all) != 50685L) {
    die(paste0("COUNTS_DIMENSION_MISMATCH:", nrow(counts_all), "x", ncol(counts_all)), 100L)
  }
  counts <- counts_all[, normal_cells, drop=FALSE]
  if (ncol(counts) != nrow(sm)) die("NORMAL_COUNTS_METADATA_MISMATCH", 100L)
  grp <- paste(sm$sample_id, sm$major_compartment, sep="__")
  lev <- unique(grp)
  j <- match(grp, lev)
  design <- sparseMatrix(i=seq_along(j), j=j, x=1,
                         dims=c(length(j), length(lev)),
                         dimnames=list(colnames(counts), lev))
  pb <- counts %*% design
  lib <- Matrix::colSums(pb)
  if (any(lib <= 0)) die("ZERO_PSEUDOBULK_LIBRARY", 100L)
  cpm <- t(t(as.matrix(pb)) / lib * 1e6)
  logcpm <- log2(cpm + 1)

  donors <- sort(unique(sm$sample_id))
  signatures <- list()
  audit_rows <- list()

  for (target in SUPPORTED) {
    per_donor <- matrix(NA_real_, nrow=nrow(logcpm), ncol=length(donors),
                        dimnames=list(rownames(logcpm), donors))
    target_expr <- per_donor
    for (d in donors) {
      tc <- paste(d, target, sep="__")
      others <- paste(d, setdiff(SUPPORTED, target), sep="__")
      if (!tc %in% colnames(logcpm) || !all(others %in% colnames(logcpm)))
        die(paste0("MISSING_PSEUDOBULK_GROUP:", d, ":", target), 101L)
      target_expr[,d] <- logcpm[,tc]
      per_donor[,d] <- logcpm[,tc] - apply(logcpm[,others,drop=FALSE], 1, max)
    }
    positive_donors <- rowSums(per_donor > 0)
    strong_donors <- rowSums(per_donor >= 0.5)
    med_specificity <- apply(per_donor,1,median)
    min_specificity <- apply(per_donor,1,min)
    med_expr <- apply(target_expr,1,median)
    keep <- positive_donors >= 3 & strong_donors >= 3 &
            med_specificity >= 0.5 & med_expr >= 1
    tab <- data.frame(
      gene=rownames(logcpm),
      positive_donors=positive_donors,
      strong_donors=strong_donors,
      median_specificity_log2=med_specificity,
      minimum_specificity_log2=min_specificity,
      median_target_log2CPM=med_expr,
      eligible=keep,
      stringsAsFactors=FALSE
    )
    tab <- tab[order(-tab$eligible, -tab$median_specificity_log2,
                     -tab$minimum_specificity_log2, -tab$median_target_log2CPM,
                     tab$gene),]
    sig <- head(tab$gene[tab$eligible], 100)
    if (length(sig) < 20) die(paste0("TOO_FEW_NORMAL_ONLY_MARKERS:", target, ":", length(sig)), 102L)
    signatures[[target]] <- sig
    tab$selected_top100 <- tab$gene %in% sig
    tab$major_compartment <- target
    audit_rows[[target]] <- tab
  }

  outroot <- file.path(PROJECT, "revision/PLOS_R1_20261020")
  stamp <- format(Sys.time(), "%Y%m%dT%H%M%SZ", tz="UTC")
  outdir <- file.path(outroot, paste0("R1_A5_normal_only_signatures_", stamp))
  if (file.exists(outdir)) die("OUTPUT_DIR_ALREADY_EXISTS", 103L)
  dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

  write.table(data.frame(sample_id=rownames(donor_counts), donor_counts, check.names=FALSE),
              file.path(outdir,"A5_normal_donor_by_supported_compartment_counts.tsv"),
              sep="\t", quote=FALSE, row.names=FALSE)

  audit <- do.call(rbind, audit_rows)
  write.table(audit, file.path(outdir,"A5_normal_only_marker_specificity_audit.tsv"),
              sep="\t", quote=FALSE, row.names=FALSE)

  sig_long <- do.call(rbind, lapply(names(signatures), function(nm)
    data.frame(signature=nm, rank=seq_along(signatures[[nm]]), gene=signatures[[nm]],
               stringsAsFactors=FALSE)))
  write.table(sig_long, file.path(outdir,"A5_normal_only_major_compartment_signatures.tsv"),
              sep="\t", quote=FALSE, row.names=FALSE)

  gmt <- vapply(names(signatures), function(nm)
    paste(c(paste0("normal_only_",nm),"GSE149512 adult-normal donor-aware pseudobulk",signatures[[nm]]),
          collapse="\t"), character(1))
  writeLines(gmt, file.path(outdir,"A5_normal_only_major_compartment_signatures.gmt"))

  e216 <- read.delim(G216, check.names=FALSE, row.names=1)
  e216 <- as.matrix(e216); storage.mode(e216) <- "double"
  e458 <- read.delim(G458, check.names=FALSE, row.names=1)
  e458 <- as.matrix(e458); storage.mode(e458) <- "double"

  s216 <- score_matrix(e216, signatures, log2_tpm=TRUE)
  s458 <- score_matrix(e458, signatures, log2_tpm=FALSE)
  write.table(s216$coverage, file.path(outdir,"A5_GSE216907_normal_only_signature_coverage.tsv"),
              sep="\t", quote=FALSE, row.names=FALSE)
  write.table(s458$coverage, file.path(outdir,"A5_GSE45885_normal_only_signature_coverage.tsv"),
              sep="\t", quote=FALSE, row.names=FALSE)

  m216 <- read.delim(META216, check.names=FALSE, stringsAsFactors=FALSE)
  m458 <- read.delim(META458, check.names=FALSE, stringsAsFactors=FALSE)
  sid216 <- colnames(s216$scores); sid458 <- colnames(s458$scores)

  md216 <- m216[match(sid216, m216$sample_id), , drop=FALSE]
  md458 <- m458[match(sid458, m458$sample_id), , drop=FALSE]
  if (any(is.na(md216$sample_id)) || any(is.na(md458$sample_id))) die("SAMPLE_METADATA_MATCH_FAILURE", 106L)

  is_noa <- md216$disease_group_curated == G216_NOA_LABEL
  is_comp <- md216$disease_group_curated %in% G216_COMPARATOR_LABELS
  if (sum(is_noa) != 8L || sum(is_comp) != 6L || any(!(is_noa | is_comp))) {
    die(paste0("EXPECTED_8_NOA_6_COMPARATOR_GOT_",sum(is_noa),"_",sum(is_comp)),107L)
  }

  res216 <- data.frame()
  for (nm in rownames(s216$scores)) {
    x <- as.numeric(s216$scores[nm,is_noa]); y <- as.numeric(s216$scores[nm,!is_noa])
    wt <- suppressWarnings(wilcox.test(x,y,exact=FALSE,correct=TRUE))
    res216 <- rbind(res216, data.frame(signature=nm, n_NOA=length(x), n_comparator=length(y),
      mean_NOA=mean(x), mean_comparator=mean(y), mean_difference=mean(x)-mean(y),
      cohen_d=cohen_d(x,y), wilcoxon_p=wt$p.value, stringsAsFactors=FALSE))
  }
  res216$FDR_BH_5_normal_only <- bh(res216$wilcoxon_p)
  write.table(res216, file.path(outdir,"A5_GSE216907_normal_only_NOA_contrast.tsv"),
              sep="\t", quote=FALSE, row.names=FALSE)

  sev <- as.numeric(md458$spermatogenic_failure_severity)
  hist <- as.character(md458$histology_group_curated)
  scos <- hist == G458_SCOS_LABEL
  if (sum(scos) != 7L) die(paste0("EXPECTED_7_SCOS_GOT_", sum(scos)), 107L)
  res458 <- data.frame()
  for (nm in rownames(s458$scores)) {
    x <- as.numeric(s458$scores[nm,])
    cf <- suppressWarnings(cor.test(x,sev,method="spearman",exact=FALSE))
    cn <- suppressWarnings(cor.test(x[!scos],sev[!scos],method="spearman",exact=FALSE))
    res458 <- rbind(res458, data.frame(signature=nm,
      rho_full=unname(cf$estimate), p_full=cf$p.value,
      rho_no_SCOS=unname(cn$estimate), p_no_SCOS=cn$p.value,
      n_full=length(x), n_no_SCOS=sum(!scos), stringsAsFactors=FALSE))
  }
  res458$FDR_full_BH_5_normal_only <- bh(res458$p_full)
  res458$FDR_no_SCOS_BH_5_normal_only <- bh(res458$p_no_SCOS)
  write.table(res458, file.path(outdir,"A5_GSE45885_normal_only_full_and_no_SCOS.tsv"),
              sep="\t", quote=FALSE, row.names=FALSE)

  # Save sample-level scores for reviewer-facing transparency.
  w216 <- data.frame(
    sample_id=sid216,
    sample_short=md216$sample_short,
    disease_group_curated=md216$disease_group_curated,
    t(s216$scores),
    check.names=FALSE
  )
  w458 <- data.frame(
    sample_id=sid458,
    histology_group_curated=md458$histology_group_curated,
    spermatogenic_failure_severity=md458$spermatogenic_failure_severity,
    t(s458$scores),
    check.names=FALSE
  )
  write.table(w216, file.path(outdir,"A5_GSE216907_normal_only_scores_wide.tsv"),
              sep="\t", quote=FALSE, row.names=FALSE)
  write.table(w458, file.path(outdir,"A5_GSE45885_normal_only_scores_wide.tsv"),
              sep="\t", quote=FALSE, row.names=FALSE)

  receipt <- c(
    paste0("STAGE=R1_A5_R3_NORMAL_ONLY_SIGNATURE_SENSITIVITY"),
    paste0("NORMAL_LABEL=", NORMAL_LABEL),
    paste0("G216_NOA_LABEL=", G216_NOA_LABEL),
    paste0("G216_COMPARATOR_LABELS=", paste(G216_COMPARATOR_LABELS,collapse=",")),
    paste0("G458_SCOS_LABEL=", G458_SCOS_LABEL),
    paste0("NORMAL_DONORS=", length(donors)),
    paste0("SUPPORTED_COMPARTMENTS=", paste(SUPPORTED,collapse=",")),
    paste0("NORMAL_CELLS_USED=", ncol(counts)),
    paste0("NETWORK_REQUESTS=0"),
    paste0("SOURCE_FILES_MODIFIED=0"),
    paste0("GIT_WRITES=0"),
    paste0("REFERENCE_RDS_SHA256=", sha256_file(REF_RDS)),
    paste0("GSE216907_MATRIX_SHA256=", sha256_file(G216)),
    paste0("GSE45885_MATRIX_SHA256=", sha256_file(G458))
  )
  writeLines(receipt, file.path(outdir,"A5_execution_receipt.txt"))

  readme <- c(
    "NOA PLOS R1 A5-R3 normal-only signature sensitivity analysis",
    "Post-review sensitivity analysis; not part of the historical v1.0.0 workflow. Exact historical metadata labels are bound explicitly to avoid heuristic group assignment.",
    "Normal-only signatures are derived only for major compartments supported by A4 across all four adult-normal donors. The existing SeuratObject 5.4.0 installation is used directly; full Seurat is not required for this sensitivity analysis.",
    "Method: donor x compartment pseudobulk counts; log2(CPM+1); genes ranked by within-donor specificity against the maximum of the other supported compartments.",
    "Eligibility: positive specificity in >=3/4 donors, specificity >=0.5 log2 units in >=3/4 donors, median specificity >=0.5, median target log2CPM >=1; top 100 retained.",
    "The disease-enriched somatic_mixed compartment is intentionally excluded because A4 showed only 1 normal cell in 1/4 donors.",
    "Projection uses the same mean gene-wise z-score framework as the original workflow.",
    "GSE45885 is reported both full-cohort and with SCOS excluded.",
    "This analysis tests reference robustness; it does not estimate cell fractions or establish cell-intrinsic activation."
  )
  writeLines(readme, file.path(outdir,"README_R1_A5.txt"))

  zipfile <- paste0(outdir, ".zip")
  old <- getwd(); on.exit(setwd(old), add=TRUE)
  setwd(dirname(outdir))
  status <- system2("zip", c("-qr", shQuote(zipfile), shQuote(basename(outdir))))
  if (status != 0 || !file.exists(zipfile)) die("ZIP_CREATION_FAILED",108L)
  zipsha <- sha256_file(zipfile)

  cat("FINAL_STATUS=PASS_R1_A5_R3_NORMAL_ONLY_SIGNATURE_SENSITIVITY_CREATED\n")
  cat("OUTPUT_DIR=", outdir, "\n", sep="")
  cat("BUNDLE=", zipfile, "\n", sep="")
  cat("SHA256=", zipsha, "\n", sep="")
  cat("NORMAL_DONORS=", length(donors), "\n", sep="")
  cat("SUPPORTED_COMPARTMENTS=", paste(SUPPORTED,collapse=","), "\n", sep="")
  cat("SOURCE_FILES_MODIFIED=0\nNETWORK_REQUESTS=0\nGIT_WRITES=0\n")
}

if (mode == "--selftest") {
  selftest()
} else if (mode == "--preflight") {
  preflight()
} else if (mode == "--execute") {
  execute()
} else {
  die(paste0("UNKNOWN_MODE:", mode), 64L)
}
