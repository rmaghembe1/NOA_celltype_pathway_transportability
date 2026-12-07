#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) == 0) "--preflight" else args[[1]]

PROJECT <- normalizePath(Sys.getenv("NOA_PROJECT_ROOT", unset=getwd()), mustWork=TRUE)

REF_RDS <- file.path(
  PROJECT,
  "data/processed/GSE149512_seurat/GSE149512_primary_qc_filtered_seurat_annotated_refined.rds"
)
G216 <- file.path(
  PROJECT,
  "data/processed/GSE216907/GSE216907_gene_symbol_tpm_matrix_gencode_v39.tsv"
)
G458 <- file.path(
  PROJECT,
  "data/processed/GSE45885/GSE45885_gene_symbol_expression_matrix.tsv"
)

A4_COUNTS <- file.path(
  PROJECT,
  "revision/PLOS_R1_20261020/R1_A4_normal_reference_feasibility_20261021T185039Z/",
  "A4_GSE149512_sample_by_refined_state_counts.tsv"
)
A4_SUPPORT <- file.path(
  PROJECT,
  "revision/PLOS_R1_20261020/R1_A4_normal_reference_feasibility_20261021T185039Z/",
  "A4_GSE149512_normal_refined_state_support.tsv"
)

A5_G216 <- file.path(
  PROJECT,
  "revision/PLOS_R1_20261020/R1_A5_normal_only_signatures_20261022T073450Z/",
  "A5_GSE216907_normal_only_scores_wide.tsv"
)
A5_G458 <- file.path(
  PROJECT,
  "revision/PLOS_R1_20261020/R1_A5_normal_only_signatures_20261022T073450Z/",
  "A5_GSE45885_normal_only_scores_wide.tsv"
)

HIST216 <- file.path(
  PROJECT,
  "docs/manuscript_notes/phase4_GSE216907_refined_celltype_signature_scores_wide.tsv"
)
HIST458 <- file.path(
  PROJECT,
  "docs/manuscript_notes/phase5_GSE45885_refined_celltype_signature_scores_wide.tsv"
)

NORMAL_LABEL <- "adult_normal_spermatogenesis"
G216_NOA_LABEL <- "non_obstructive_azoospermia"
G216_COMPARATOR_LABELS <- c(
  "obstructive_azoospermia",
  "varicocele",
  "commercial_normal_testis"
)
G458_SCOS_LABEL <- "NOA_Sertoli_cell_only_syndrome"

TARGET_STATES <- c(
  "elongating_late_spermatid",
  "round_elongating_spermatid",
  "spermatid_flagellar_germ_cell",
  "meiotic_postmeiotic_transition_germ_cell",
  "spermatogonia_early_germ_cell",
  "meiotic_spermatocyte"
)

PRIMARY_STATES <- c(
  "elongating_late_spermatid",
  "round_elongating_spermatid",
  "spermatid_flagellar_germ_cell",
  "meiotic_postmeiotic_transition_germ_cell",
  "spermatogonia_early_germ_cell"
)

DONOR_MIN_TARGET_CELLS <- 100L
MIN_ELIGIBLE_DONORS <- 3L
MAX_SIGNATURE_GENES <- 100L
MIN_SIGNATURE_GENES <- 20L
SPECIFICITY_THRESHOLD <- 0.5
MIN_MEDIAN_TARGET_LOG2CPM <- 1
SEED <- 149512L

die <- function(msg, code=1L) {
  cat("FINAL_STATUS=REFUSE_R1_A7\n", sep="")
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

  out <- matrix(
    NA_real_,
    nrow=length(signatures),
    ncol=ncol(expr),
    dimnames=list(names(signatures), colnames(expr))
  )

  coverage <- data.frame()

  for (nm in names(signatures)) {
    genes <- intersect(signatures[[nm]], rownames(z))
    if (length(genes) >= 5) {
      out[nm, ] <- colMeans(z[genes, , drop=FALSE])
    }
    coverage <- rbind(
      coverage,
      data.frame(
        signature=nm,
        signature_genes=length(signatures[[nm]]),
        matched_genes=length(genes),
        matched_fraction=length(genes)/max(1,length(signatures[[nm]])),
        stringsAsFactors=FALSE
      )
    )
  }

  list(scores=out, coverage=coverage)
}

write_tsv <- function(x, p) {
  write.table(x, p, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
}

selftest <- function() {
  stopifnot(length(TARGET_STATES) == 6L)
  stopifnot(length(PRIMARY_STATES) == 5L)
  stopifnot(all(PRIMARY_STATES %in% TARGET_STATES))
  stopifnot(DONOR_MIN_TARGET_CELLS == 100L)
  stopifnot(MIN_ELIGIBLE_DONORS == 3L)
  stopifnot(is.finite(cohen_d(c(1,2,3,4), c(2,3,4,5))))
  stopifnot(all.equal(
    bh(c(0.01,0.04,0.2)),
    p.adjust(c(0.01,0.04,0.2), method="BH")
  ))
  cat("SELFTEST=PASS\n")
}

preflight <- function() {
  files <- c(
    REF_RDS,G216,G458,A4_COUNTS,A4_SUPPORT,
    A5_G216,A5_G458,HIST216,HIST458
  )

  for (p in files) {
    sz <- need_file(p)
    cat(
      "READY=", sub(paste0("^", PROJECT, "/"), "", p),
      " BYTES=", sz,
      " SHA256=", sha256_file(p),
      "\n",
      sep=""
    )
  }

  a4c <- read.delim(A4_COUNTS, check.names=FALSE, stringsAsFactors=FALSE)
  reqc <- c(
    "sample_id","disease_group_curated","refined_cell_type",
    "major_compartment","n_cells"
  )
  if (!all(reqc %in% names(a4c))) die("A4_COUNTS_SCHEMA_MISMATCH", 93L)

  a4n <- a4c[
    a4c$disease_group_curated == NORMAL_LABEL &
    a4c$major_compartment == "germ_cell" &
    a4c$refined_cell_type %in% TARGET_STATES,
    ,
    drop=FALSE
  ]

  if (nrow(a4n) == 0) die("NO_A4_NORMAL_TARGET_ROWS", 94L)

  donor_summary <- aggregate(
    n_cells ~ refined_cell_type,
    data=a4n[a4n$n_cells >= DONOR_MIN_TARGET_CELLS,,drop=FALSE],
    FUN=length
  )
  names(donor_summary)[2] <- "eligible_donors"

  for (st in TARGET_STATES) {
    n_ok <- donor_summary$eligible_donors[donor_summary$refined_cell_type == st]
    if (length(n_ok) == 0) n_ok <- 0L
    if (n_ok < MIN_ELIGIBLE_DONORS) {
      die(paste0("TOO_FEW_ELIGIBLE_NORMAL_DONORS:", st, ":", n_ok), 95L)
    }
  }

  a5_216 <- read.delim(A5_G216, check.names=FALSE, stringsAsFactors=FALSE)
  a5_458 <- read.delim(A5_G458, check.names=FALSE, stringsAsFactors=FALSE)

  req216 <- c("sample_id","disease_group_curated","germ_cell")
  req458 <- c(
    "sample_id","histology_group_curated",
    "spermatogenic_failure_severity","germ_cell"
  )

  if (!all(req216 %in% names(a5_216))) die("A5_G216_SCHEMA_MISMATCH", 96L)
  if (!all(req458 %in% names(a5_458))) die("A5_G458_SCHEMA_MISMATCH", 97L)

  if (sum(a5_216$disease_group_curated == G216_NOA_LABEL) != 8L) {
    die("A5_G216_EXPECTED_8_NOA", 98L)
  }
  if (sum(a5_216$disease_group_curated %in% G216_COMPARATOR_LABELS) != 6L) {
    die("A5_G216_EXPECTED_6_COMPARATORS", 99L)
  }
  if (nrow(a5_458) != 31L) die("A5_G458_EXPECTED_31", 100L)
  if (sum(a5_458$histology_group_curated == G458_SCOS_LABEL) != 7L) {
    die("A5_G458_EXPECTED_7_SCOS", 101L)
  }

  cat("TARGET_STATES=", paste(TARGET_STATES, collapse=","), "\n", sep="")
  cat("PRIMARY_STATES=", paste(PRIMARY_STATES, collapse=","), "\n", sep="")
  cat("DONOR_MIN_TARGET_CELLS=", DONOR_MIN_TARGET_CELLS, "\n", sep="")
  cat("MIN_ELIGIBLE_DONORS=", MIN_ELIGIBLE_DONORS, "\n", sep="")
  cat("NETWORK_REQUESTS_PLANNED=0\n")
  cat("SOURCE_FILES_TO_MODIFY=0\n")
  cat("GIT_WRITES_PLANNED=0\n")
  cat("FINAL_STATUS=PASS_R1_A7_PREFLIGHT_ONLY\n")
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

  if (!inherits(obj, "Seurat")) die("REFERENCE_OBJECT_NOT_SEURAT", 102L)
  if (ncol(obj) != 50685L) {
    die(paste0("REFERENCE_CELL_COUNT_MISMATCH:", ncol(obj)), 103L)
  }
  if (nrow(obj) != 44453L) {
    die(paste0("REFERENCE_FEATURE_COUNT_MISMATCH:", nrow(obj)), 104L)
  }
  if (!"RNA" %in% names(obj@assays)) die("RNA_ASSAY_MISSING", 105L)

  meta <- obj@meta.data
  reqm <- c(
    "sample_id","disease_group_curated",
    "major_compartment","refined_cell_type"
  )
  if (!all(reqm %in% names(meta))) die("REFERENCE_METADATA_SCHEMA_MISMATCH", 106L)

  normal_germ <- rownames(meta)[
    meta$disease_group_curated == NORMAL_LABEL &
    meta$major_compartment == "germ_cell"
  ]

  if (length(normal_germ) != 14852L) {
    die(paste0("EXPECTED_14852_NORMAL_GERM_CELLS_GOT_", length(normal_germ)), 107L)
  }

  counts_all <- GetAssayData(obj, assay="RNA", layer="counts")
  if (nrow(counts_all) != 44453L || ncol(counts_all) != 50685L) {
    die(
      paste0(
        "COUNTS_DIMENSION_MISMATCH:",
        nrow(counts_all), "x", ncol(counts_all)
      ),
      108L
    )
  }

  a4c <- read.delim(A4_COUNTS, check.names=FALSE, stringsAsFactors=FALSE)
  normal_counts <- a4c[
    a4c$disease_group_curated == NORMAL_LABEL &
    a4c$major_compartment == "germ_cell",
    ,
    drop=FALSE
  ]

  signatures <- list()
  marker_audit <- list()
  donor_audit <- data.frame()

  for (st in TARGET_STATES) {
    eligible <- normal_counts[
      normal_counts$refined_cell_type == st &
      normal_counts$n_cells >= DONOR_MIN_TARGET_CELLS,
      ,
      drop=FALSE
    ]

    donors <- sort(unique(eligible$sample_id))
    if (length(donors) < MIN_ELIGIBLE_DONORS) {
      die(
        paste0("TOO_FEW_ELIGIBLE_DONORS_RUNTIME:", st, ":", length(donors)),
        109L
      )
    }

    spec <- matrix(
      NA_real_,
      nrow=nrow(counts_all),
      ncol=length(donors),
      dimnames=list(rownames(counts_all), donors)
    )
    target_expr <- spec

    for (d in donors) {
      target_cells <- rownames(meta)[
        meta$disease_group_curated == NORMAL_LABEL &
        meta$sample_id == d &
        meta$major_compartment == "germ_cell" &
        meta$refined_cell_type == st
      ]

      other_cells <- rownames(meta)[
        meta$disease_group_curated == NORMAL_LABEL &
        meta$sample_id == d &
        meta$major_compartment == "germ_cell" &
        meta$refined_cell_type != st
      ]

      if (length(target_cells) < DONOR_MIN_TARGET_CELLS) {
        die(
          paste0(
            "TARGET_CELL_COUNT_BELOW_THRESHOLD_RUNTIME:",
            st, ":", d, ":", length(target_cells)
          ),
          110L
        )
      }
      if (length(other_cells) < DONOR_MIN_TARGET_CELLS) {
        die(
          paste0(
            "OTHER_GERM_CELL_COUNT_BELOW_THRESHOLD:",
            st, ":", d, ":", length(other_cells)
          ),
          111L
        )
      }

      tc <- Matrix::rowSums(counts_all[, target_cells, drop=FALSE])
      oc <- Matrix::rowSums(counts_all[, other_cells, drop=FALSE])

      tlib <- sum(tc)
      olib <- sum(oc)
      if (tlib <= 0 || olib <= 0) {
        die(paste0("ZERO_PSEUDOBULK_LIBRARY:", st, ":", d), 112L)
      }

      tlog <- log2((tc / tlib * 1e6) + 1)
      olog <- log2((oc / olib * 1e6) + 1)

      target_expr[, d] <- tlog
      spec[, d] <- tlog - olog

      donor_audit <- rbind(
        donor_audit,
        data.frame(
          signature=st,
          donor=d,
          target_cells=length(target_cells),
          other_germ_cells=length(other_cells),
          stringsAsFactors=FALSE
        )
      )
    }

    n_donors <- length(donors)
    required_strong <- max(3L, ceiling(0.75 * n_donors))

    positive_donors <- rowSums(spec > 0)
    strong_donors <- rowSums(spec >= SPECIFICITY_THRESHOLD)
    med_specificity <- apply(spec, 1, median)
    min_specificity <- apply(spec, 1, min)
    med_expr <- apply(target_expr, 1, median)

    keep <- (
      positive_donors >= required_strong &
      strong_donors >= required_strong &
      med_specificity >= SPECIFICITY_THRESHOLD &
      med_expr >= MIN_MEDIAN_TARGET_LOG2CPM
    )

    tab <- data.frame(
      signature=st,
      gene=rownames(counts_all),
      eligible_donors=n_donors,
      required_strong_donors=required_strong,
      positive_donors=positive_donors,
      strong_donors=strong_donors,
      median_specificity_log2=med_specificity,
      minimum_specificity_log2=min_specificity,
      median_target_log2CPM=med_expr,
      eligible=keep,
      stringsAsFactors=FALSE
    )

    tab <- tab[
      order(
        -tab$eligible,
        -tab$median_specificity_log2,
        -tab$minimum_specificity_log2,
        -tab$median_target_log2CPM,
        tab$gene
      ),
    ]

    sig <- head(tab$gene[tab$eligible], MAX_SIGNATURE_GENES)

    if (length(sig) < MIN_SIGNATURE_GENES) {
      die(
        paste0(
          "TOO_FEW_NORMAL_ONLY_MATURATION_MARKERS:",
          st, ":", length(sig)
        ),
        113L
      )
    }

    signatures[[st]] <- sig
    tab$selected_top100 <- tab$gene %in% sig
    marker_audit[[st]] <- tab
  }

  outroot <- file.path(PROJECT, "revision/PLOS_R1_20261020")
  stamp <- format(Sys.time(), "%Y%m%dT%H%M%SZ", tz="UTC")
  outdir <- file.path(
    outroot,
    paste0("R1_A7_normal_only_germ_maturation_", stamp)
  )

  if (file.exists(outdir)) die("OUTPUT_DIR_ALREADY_EXISTS", 114L)
  dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

  write_tsv(
    donor_audit,
    file.path(outdir, "A7_normal_donor_target_cell_support.tsv")
  )

  all_marker_audit <- do.call(rbind, marker_audit)
  write_tsv(
    all_marker_audit,
    file.path(outdir, "A7_normal_only_germ_maturation_marker_audit.tsv")
  )

  sig_long <- do.call(
    rbind,
    lapply(
      names(signatures),
      function(nm) {
        data.frame(
          signature=nm,
          rank=seq_along(signatures[[nm]]),
          gene=signatures[[nm]],
          primary_revision_state=nm %in% PRIMARY_STATES,
          stringsAsFactors=FALSE
        )
      }
    )
  )

  write_tsv(
    sig_long,
    file.path(outdir, "A7_normal_only_germ_maturation_signatures.tsv")
  )

  gmt <- vapply(
    names(signatures),
    function(nm) {
      paste(
        c(
          paste0("normal_only_germ_maturation_", nm),
          "GSE149512 adult-normal donor-aware within-germ-cell pseudobulk",
          signatures[[nm]]
        ),
        collapse="\t"
      )
    },
    character(1)
  )
  writeLines(
    gmt,
    file.path(outdir, "A7_normal_only_germ_maturation_signatures.gmt")
  )

  e216 <- read.delim(G216, check.names=FALSE, row.names=1)
  e216 <- as.matrix(e216)
  storage.mode(e216) <- "double"

  e458 <- read.delim(G458, check.names=FALSE, row.names=1)
  e458 <- as.matrix(e458)
  storage.mode(e458) <- "double"

  s216 <- score_matrix(e216, signatures, log2_tpm=TRUE)
  s458 <- score_matrix(e458, signatures, log2_tpm=FALSE)

  write_tsv(
    s216$coverage,
    file.path(outdir, "A7_GSE216907_maturation_signature_coverage.tsv")
  )
  write_tsv(
    s458$coverage,
    file.path(outdir, "A7_GSE45885_maturation_signature_coverage.tsv")
  )

  md216 <- read.delim(A5_G216, check.names=FALSE, stringsAsFactors=FALSE)
  md458 <- read.delim(A5_G458, check.names=FALSE, stringsAsFactors=FALSE)

  sid216 <- colnames(s216$scores)
  sid458 <- colnames(s458$scores)

  md216 <- md216[match(sid216, md216$sample_id), , drop=FALSE]
  md458 <- md458[match(sid458, md458$sample_id), , drop=FALSE]

  if (any(is.na(md216$sample_id)) || any(is.na(md458$sample_id))) {
    die("SAMPLE_METADATA_MATCH_FAILURE", 115L)
  }

  is_noa <- md216$disease_group_curated == G216_NOA_LABEL
  is_comp <- md216$disease_group_curated %in% G216_COMPARATOR_LABELS

  if (
    sum(is_noa) != 8L ||
    sum(is_comp) != 6L ||
    any(!(is_noa | is_comp))
  ) {
    die("G216_GROUP_COUNT_MISMATCH", 116L)
  }

  g216_res <- data.frame()

  for (nm in rownames(s216$scores)) {
    x <- as.numeric(s216$scores[nm, is_noa])
    y <- as.numeric(s216$scores[nm, is_comp])

    wt <- suppressWarnings(
      wilcox.test(x, y, exact=FALSE, correct=TRUE)
    )

    dat <- data.frame(
      score=as.numeric(s216$scores[nm, ]),
      noa=as.integer(is_noa),
      germ_cell=as.numeric(md216$germ_cell)
    )

    fit <- lm(score ~ noa + germ_cell, data=dat)
    co <- summary(fit)$coefficients

    g216_res <- rbind(
      g216_res,
      data.frame(
        signature=nm,
        primary_revision_state=nm %in% PRIMARY_STATES,
        n_NOA=length(x),
        n_comparator=length(y),
        mean_NOA=mean(x),
        mean_comparator=mean(y),
        mean_difference=mean(x)-mean(y),
        cohen_d=cohen_d(x,y),
        wilcoxon_p=wt$p.value,
        adjusted_NOA_beta=unname(co["noa","Estimate"]),
        adjusted_NOA_SE=unname(co["noa","Std. Error"]),
        adjusted_NOA_p=unname(co["noa","Pr(>|t|)"]),
        adjusted_germ_cell_beta=unname(co["germ_cell","Estimate"]),
        adjusted_germ_cell_p=unname(co["germ_cell","Pr(>|t|)"]),
        model_R_squared=summary(fit)$r.squared,
        NOA_germ_cell_pearson_r=cor(dat$noa, dat$germ_cell),
        stringsAsFactors=FALSE
      )
    )
  }

  g216_res$wilcoxon_FDR_BH_6 <- bh(g216_res$wilcoxon_p)
  g216_res$adjusted_NOA_FDR_BH_6 <- bh(g216_res$adjusted_NOA_p)

  write_tsv(
    g216_res,
    file.path(outdir, "A7_GSE216907_normal_only_maturation_NOA_results.tsv")
  )

  hist <- as.character(md458$histology_group_curated)
  sev <- as.numeric(md458$spermatogenic_failure_severity)
  scos <- hist == G458_SCOS_LABEL
  arrest <- hist %in% c(
    "NOA_postmeiotic_arrest",
    "NOA_meiotic_arrest",
    "NOA_premeiotic_arrest"
  )

  sets <- list(
    full_31=rep(TRUE, nrow(md458)),
    exclude_SCOS_24=!scos,
    arrest_only_20=arrest
  )

  g458_spear <- data.frame()
  g458_ols <- data.frame()
  g458_kw <- data.frame()
  g458_group <- data.frame()

  for (setname in names(sets)) {
    keep <- sets[[setname]]
    dmeta <- md458[keep,,drop=FALSE]
    dsev <- sev[keep]

    for (nm in rownames(s458$scores)) {
      x <- as.numeric(s458$scores[nm, keep])

      ct <- suppressWarnings(
        cor.test(x, dsev, method="spearman", exact=FALSE)
      )

      g458_spear <- rbind(
        g458_spear,
        data.frame(
          signature=nm,
          primary_revision_state=nm %in% PRIMARY_STATES,
          analysis_set=setname,
          n=length(x),
          spearman_rho=unname(ct$estimate),
          spearman_p=ct$p.value,
          stringsAsFactors=FALSE
        )
      )

      dat <- data.frame(
        score=x,
        severity=dsev,
        germ_cell=as.numeric(dmeta$germ_cell)
      )

      fit <- lm(score ~ severity + germ_cell, data=dat)
      co <- summary(fit)$coefficients

      g458_ols <- rbind(
        g458_ols,
        data.frame(
          signature=nm,
          primary_revision_state=nm %in% PRIMARY_STATES,
          analysis_set=setname,
          n=nrow(dat),
          severity_beta=unname(co["severity","Estimate"]),
          severity_SE=unname(co["severity","Std. Error"]),
          severity_p=unname(co["severity","Pr(>|t|)"]),
          germ_cell_beta=unname(co["germ_cell","Estimate"]),
          germ_cell_p=unname(co["germ_cell","Pr(>|t|)"]),
          R_squared=summary(fit)$r.squared,
          severity_germ_cell_pearson_r=cor(dat$severity, dat$germ_cell),
          stringsAsFactors=FALSE
        )
      )

      groups <- as.character(dmeta$histology_group_curated)
      splitx <- split(x, groups)

      if (length(splitx) >= 2) {
        kw <- kruskal.test(splitx)
        g458_kw <- rbind(
          g458_kw,
          data.frame(
            signature=nm,
            primary_revision_state=nm %in% PRIMARY_STATES,
            analysis_set=setname,
            n=length(x),
            n_groups=length(splitx),
            groups=paste(names(splitx), collapse="|"),
            kruskal_H=unname(kw$statistic),
            kruskal_p=kw$p.value,
            stringsAsFactors=FALSE
          )
        )
      }

      for (gr in names(splitx)) {
        vals <- splitx[[gr]]
        g458_group <- rbind(
          g458_group,
          data.frame(
            signature=nm,
            primary_revision_state=nm %in% PRIMARY_STATES,
            analysis_set=setname,
            histology_group=gr,
            n=length(vals),
            mean=mean(vals),
            sd=if (length(vals) > 1) sd(vals) else NA_real_,
            median=median(vals),
            IQR=IQR(vals),
            min=min(vals),
            max=max(vals),
            stringsAsFactors=FALSE
          )
        )
      }
    }
  }

  g458_spear$spearman_FDR_BH_6 <- ave(
    g458_spear$spearman_p,
    g458_spear$analysis_set,
    FUN=bh
  )

  g458_ols$severity_FDR_BH_6 <- ave(
    g458_ols$severity_p,
    g458_ols$analysis_set,
    FUN=bh
  )

  g458_kw$kruskal_FDR_BH_6 <- ave(
    g458_kw$kruskal_p,
    g458_kw$analysis_set,
    FUN=bh
  )

  write_tsv(
    g458_spear,
    file.path(outdir, "A7_GSE45885_normal_only_maturation_spearman.tsv")
  )
  write_tsv(
    g458_ols,
    file.path(outdir, "A7_GSE45885_normal_only_maturation_germ_adjusted_OLS.tsv")
  )
  write_tsv(
    g458_kw,
    file.path(outdir, "A7_GSE45885_normal_only_maturation_categorical_KW.tsv")
  )
  write_tsv(
    g458_group,
    file.path(outdir, "A7_GSE45885_normal_only_maturation_group_summary.tsv")
  )

  # Sample-level score tables.
  out216 <- data.frame(
    sample_id=sid216,
    disease_group_curated=md216$disease_group_curated,
    broad_normal_only_germ_cell=md216$germ_cell,
    t(s216$scores),
    check.names=FALSE
  )
  out458 <- data.frame(
    sample_id=sid458,
    histology_group_curated=md458$histology_group_curated,
    spermatogenic_failure_severity=md458$spermatogenic_failure_severity,
    broad_normal_only_germ_cell=md458$germ_cell,
    t(s458$scores),
    check.names=FALSE
  )

  write_tsv(
    out216,
    file.path(outdir, "A7_GSE216907_normal_only_maturation_scores_wide.tsv")
  )
  write_tsv(
    out458,
    file.path(outdir, "A7_GSE45885_normal_only_maturation_scores_wide.tsv")
  )

  # Historical vs new score correlations for matching names.
  hist216 <- read.delim(HIST216, check.names=FALSE, stringsAsFactors=FALSE)
  hist458 <- read.delim(HIST458, check.names=FALSE, stringsAsFactors=FALSE)

  corr <- data.frame()

  for (nm in TARGET_STATES) {
    if (
      nm %in% names(hist216) &&
      nm %in% rownames(s216$scores)
    ) {
      h <- hist216[match(sid216, hist216$sample_id), nm]
      n <- as.numeric(s216$scores[nm, ])
      if (!any(is.na(h))) {
        p <- cor.test(h, n, method="pearson")
        s <- suppressWarnings(cor.test(h, n, method="spearman", exact=FALSE))
        corr <- rbind(
          corr,
          data.frame(
            dataset="GSE216907",
            signature=nm,
            n=length(n),
            pearson_r=unname(p$estimate),
            pearson_p=p$p.value,
            spearman_rho=unname(s$estimate),
            spearman_p=s$p.value,
            stringsAsFactors=FALSE
          )
        )
      }
    }

    if (
      nm %in% names(hist458) &&
      nm %in% rownames(s458$scores)
    ) {
      h <- hist458[match(sid458, hist458$sample_id), nm]
      n <- as.numeric(s458$scores[nm, ])
      if (!any(is.na(h))) {
        p <- cor.test(h, n, method="pearson")
        s <- suppressWarnings(cor.test(h, n, method="spearman", exact=FALSE))
        corr <- rbind(
          corr,
          data.frame(
            dataset="GSE45885",
            signature=nm,
            n=length(n),
            pearson_r=unname(p$estimate),
            pearson_p=p$p.value,
            spearman_rho=unname(s$estimate),
            spearman_p=s$p.value,
            stringsAsFactors=FALSE
          )
        )
      }
    }
  }

  write_tsv(
    corr,
    file.path(outdir, "A7_historical_vs_normal_only_maturation_score_correlations.tsv")
  )

  # Reviewer-facing adjudication.
  adj <- merge(
    g216_res[
      ,
      c(
        "signature","primary_revision_state","cohen_d",
        "wilcoxon_FDR_BH_6","adjusted_NOA_FDR_BH_6"
      )
    ],
    g458_spear[
      g458_spear$analysis_set == "exclude_SCOS_24",
      c(
        "signature","spearman_rho","spearman_FDR_BH_6"
      )
    ],
    by="signature",
    all=TRUE
  )

  names(adj)[names(adj) == "spearman_rho"] <- "GSE45885_no_SCOS_rho"
  names(adj)[names(adj) == "spearman_FDR_BH_6"] <- "GSE45885_no_SCOS_FDR"

  arrest_s <- g458_spear[
    g458_spear$analysis_set == "arrest_only_20",
    c("signature","spearman_rho","spearman_FDR_BH_6")
  ]
  names(arrest_s)[2:3] <- c(
    "GSE45885_arrest_only_rho",
    "GSE45885_arrest_only_FDR"
  )
  adj <- merge(adj, arrest_s, by="signature", all=TRUE)

  no_scos_ols <- g458_ols[
    g458_ols$analysis_set == "exclude_SCOS_24",
    c("signature","severity_beta","severity_FDR_BH_6")
  ]
  names(no_scos_ols)[2:3] <- c(
    "GSE45885_no_SCOS_adjusted_severity_beta",
    "GSE45885_no_SCOS_adjusted_severity_FDR"
  )
  adj <- merge(adj, no_scos_ols, by="signature", all=TRUE)

  adj$adjudication <- ifelse(
    adj$wilcoxon_FDR_BH_6 < 0.05 &
    adj$GSE45885_no_SCOS_FDR < 0.05,
    "ROBUST_NOA_AND_NO_SCOS_HISTOLOGY_SIGNAL",
    ifelse(
      adj$wilcoxon_FDR_BH_6 < 0.05 &
      adj$GSE45885_no_SCOS_FDR < 0.10,
      "ROBUST_NOA_WITH_SUGGESTIVE_NO_SCOS_HISTOLOGY_SIGNAL",
      ifelse(
        adj$wilcoxon_FDR_BH_6 < 0.05,
        "ROBUST_GSE216907_NOA_SIGNAL_ONLY",
        "NO_CROSS_DATASET_ROBUST_SUPPORT"
      )
    )
  )

  write_tsv(
    adj,
    file.path(outdir, "A7_reviewer_facing_germ_maturation_adjudication.tsv")
  )

  receipt <- c(
    "STAGE=R1_A7_NORMAL_ONLY_GERM_MATURATION",
    paste0("NORMAL_LABEL=", NORMAL_LABEL),
    paste0("TARGET_STATES=", paste(TARGET_STATES, collapse=",")),
    paste0("PRIMARY_STATES=", paste(PRIMARY_STATES, collapse=",")),
    paste0("DONOR_MIN_TARGET_CELLS=", DONOR_MIN_TARGET_CELLS),
    paste0("MIN_ELIGIBLE_DONORS=", MIN_ELIGIBLE_DONORS),
    paste0("SEURATOBJECT_VERSION=", as.character(packageVersion("SeuratObject"))),
    paste0("MATRIX_VERSION=", as.character(packageVersion("Matrix"))),
    paste0("REFERENCE_RDS_SHA256=", sha256_file(REF_RDS)),
    paste0("GSE216907_MATRIX_SHA256=", sha256_file(G216)),
    paste0("GSE45885_MATRIX_SHA256=", sha256_file(G458)),
    "NETWORK_REQUESTS=0",
    "SOURCE_FILES_MODIFIED=0",
    "GIT_WRITES=0"
  )

  writeLines(
    receipt,
    file.path(outdir, "A7_execution_receipt.txt")
  )

  readme <- c(
    "NOA PLOS ONE R1-A7 adult-normal germ-cell maturation sensitivity analysis",
    "",
    "Purpose: test whether germ-cell maturation-stage signals persist after restricting reference derivation to adult-normal cells and after removing SCOS.",
    "This is a post-review sensitivity analysis and does not replace the historical v1.0.0 workflow.",
    "",
    "Signature derivation:",
    "- adult-normal GSE149512 cells only;",
    "- within-germ-cell donor-aware pseudobulk contrast;",
    "- target state compared with all other germ-cell states in the same donor;",
    "- donor must contain at least 100 target cells;",
    "- at least 3 eligible normal donors are required;",
    "- genes require consistent within-donor specificity and adequate target expression;",
    "- up to 100 genes retained per target state.",
    "",
    "Interpretation:",
    "- GSE45885 is analysed as full cohort, no-SCOS, and maturation-arrest-only;",
    "- broad adult-normal germ-cell score is included as a composition proxy in sensitivity OLS models;",
    "- this is not cell-fraction deconvolution and does not prove cell-intrinsic regulation."
  )

  writeLines(
    readme,
    file.path(outdir, "README_R1_A7.txt")
  )

  # Manifest before zipping.
  outputs <- list.files(outdir, full.names=TRUE)
  man <- data.frame(
    file=basename(outputs),
    bytes=file.info(outputs)$size,
    sha256=vapply(outputs, sha256_file, character(1)),
    stringsAsFactors=FALSE
  )

  write_tsv(
    man,
    file.path(outdir, "A7_manifest.tsv")
  )

  zipfile <- paste0(outdir, ".zip")
  oldwd <- getwd()
  on.exit(setwd(oldwd), add=TRUE)
  setwd(dirname(outdir))

  status <- system2(
    "zip",
    c("-qr", shQuote(zipfile), shQuote(basename(outdir)))
  )

  if (status != 0 || !file.exists(zipfile)) {
    die("ZIP_CREATION_FAILED", 117L)
  }

  zipsha <- sha256_file(zipfile)

  cat("FINAL_STATUS=PASS_R1_A7_NORMAL_ONLY_GERM_MATURATION_CREATED\n")
  cat("OUTPUT_DIR=", outdir, "\n", sep="")
  cat("BUNDLE=", zipfile, "\n", sep="")
  cat("SHA256=", zipsha, "\n", sep="")
  cat("TARGET_STATES=", paste(TARGET_STATES, collapse=","), "\n", sep="")
  cat("PRIMARY_STATES=", paste(PRIMARY_STATES, collapse=","), "\n", sep="")
  cat("SOURCE_FILES_MODIFIED=0\n")
  cat("NETWORK_REQUESTS=0\n")
  cat("GIT_WRITES=0\n")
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
