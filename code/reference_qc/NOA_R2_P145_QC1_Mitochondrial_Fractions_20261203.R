#!/usr/bin/env Rscript
# NOA R2 Major Comment 6: mitochondrial fractions and cell-retention sensitivity.
# No renaming, filtering of source objects, doublet calls, signature derivation,
# bulk scoring, or changes to R1 artifacts. All output is in a new R2 directory.

options(stringsAsFactors=FALSE)
  # Use the active R library paths.
ROOT <- normalizePath(Sys.getenv("NOA_PROJECT_ROOT", unset=getwd()), mustWork=TRUE)
R2 <- file.path(ROOT,"revision/PLOS_R2_20261203")
REF <- file.path(ROOT,"data/processed/GSE149512_seurat",
                 "GSE149512_primary_qc_filtered_seurat_annotated_refined.rds")
OUT <- file.path(R2,"P145_QC1_Mitochondrial_Fractions_20261203")
EXPECTED <- "763e6294dfa75e86b2adf2abc4a05dc8ab70566116a1fde1ca815fe816479308"
NORMAL <- "adult_normal_spermatogenesis"
DONORS <- c("GSM4504182","GSM4504191","GSM4504192","GSM4504193")
A5 <- c("germ_cell","somatic_stromal","somatic_Sertoli",
        "immune_myeloid","vascular_endothelial")
A7 <- c("elongating_late_spermatid","round_elongating_spermatid",
        "spermatid_flagellar_germ_cell","meiotic_postmeiotic_transition_germ_cell",
        "spermatogonia_early_germ_cell","meiotic_spermatocyte")
SUFFIX <- c("ATP6","ATP8","CO1","CO2","CO3","CYB","ND1","ND2","ND3",
            "ND4","ND4L","ND5","ND6","RNR1","RNR2","TA","TC","TD",
            "TE","TF","TG","TH","TI","TK","TL1","TL2","TM","TN","TP",
            "TQ","TR","TS1","TS2","TT","TV","TW","TY")
MT <- paste0("MT.",SUFFIX)
THRESHOLDS <- c(10,20,40)

need <- function(ok,msg) {
  if (!isTRUE(ok)) stop(paste0("STOP_",msg),call.=FALSE)
}
hash <- function(p) {
  ans <- system2("sha256sum",shQuote(p),stdout=TRUE,stderr=TRUE)
  need(length(ans)==1L && is.null(attr(ans,"status")),"HASH_FAILED")
  ans <- strsplit(ans,"[[:space:]]+")[[1]][1]
  need(grepl("^[a-f0-9]{64}$",ans),"HASH_FORMAT")
  ans
}
write_tsv <- function(x,name) {
  p <- file.path(OUT,name)
  need(!file.exists(p),"OUTPUT_FILE_EXISTS")
  write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
  need(file.info(p)$size>0,"EMPTY_OUTPUT")
}
safe_label <- function(x) {
  x <- as.character(x)
  x[is.na(x) | !nzchar(x)] <- "[missing]"
  need(!any(grepl("[\t\r\n]",x)),"INVALID_METADATA_LABEL")
  x
}

cat("GATE=NOA_R2_P145_QC1\n")
cat("MODE=LOCAL_COUNT_BASED_MITOCHONDRIAL_QC\n")
need(dir.exists(R2) && !file.exists(OUT),"OUTPUT_EXISTS_OR_R2_MISSING")
need(file.exists(REF) && !dir.exists(REF) &&
     identical(Sys.readlink(REF),""),"REFERENCE_FILE")
need(hash(REF)==EXPECTED,"REFERENCE_HASH")
cat("REFERENCE_SHA256=",EXPECTED,"\n",sep="")
need(requireNamespace("SeuratObject",quietly=TRUE),"SEURATOBJECT_UNAVAILABLE")
need(requireNamespace("Matrix",quietly=TRUE),"MATRIX_UNAVAILABLE")

obj <- readRDS(REF)
need(inherits(obj,"Seurat") && "RNA" %in% names(obj@assays),"REFERENCE_CLASS")
counts <- SeuratObject::GetAssayData(obj,assay="RNA",layer="counts")
need(inherits(counts,"dgCMatrix"),"EXPECTED_SPARSE_DGCMATRIX")
need(identical(as.integer(dim(counts)),c(44453L,50685L)),"COUNTS_DIMENSIONS")
need(!is.null(rownames(counts)) && !anyDuplicated(rownames(counts)) &&
     !is.null(colnames(counts)) && !anyDuplicated(colnames(counts)),
     "COUNT_DIMNAMES")
meta <- obj@meta.data
req <- c("sample_id","disease_group_curated","major_compartment",
         "refined_cell_type","seurat_clusters")
if (!all(req %in% names(meta))) {
  cat("METADATA_COLUMNS=",paste(names(meta),collapse="|"),"\n",sep="")
  stop("STOP_METADATA_SCHEMA",call.=FALSE)
}
need(!anyDuplicated(rownames(meta)) && setequal(rownames(meta),colnames(counts)),
     "METADATA_CELL_PARITY")
meta <- meta[colnames(counts),,drop=FALSE]
need(identical(rownames(meta),colnames(counts)),"METADATA_CELL_ORDER")
rm(obj)
invisible(gc())

need(length(MT)==37L && !anyDuplicated(MT),"MT_EXPECTATION")
need(setequal(rownames(counts)[startsWith(rownames(counts),"MT.")],MT) &&
     !any(startsWith(rownames(counts),"MT-")),"MT_FEATURE_SET")
xr <- range(counts@x)
need(all(is.finite(xr)) && xr[1]>=0,"COUNT_VALUES")
lib <- as.numeric(Matrix::colSums(counts))
mt_count <- as.numeric(Matrix::colSums(counts[MT,,drop=FALSE]))
need(all(is.finite(lib)) && all(lib>0) && all(is.finite(mt_count)) &&
     all(mt_count>=0 & mt_count<=lib),"COUNT_DENOMINATORS")
pct <- 100*mt_count/lib
need(all(is.finite(pct) & pct>=0 & pct<=100),"MT_FRACTIONS")

qc <- data.frame(cell_id=colnames(counts),
                 sample_id=safe_label(meta$sample_id),
                 disease_group=safe_label(meta$disease_group_curated),
                 cluster=safe_label(meta$seurat_clusters),
                 major_compartment=safe_label(meta$major_compartment),
                 refined_cell_type=safe_label(meta$refined_cell_type),
                 total_counts=lib,mitochondrial_counts=mt_count,
                 mitochondrial_percent=pct,stringsAsFactors=FALSE)
need(!any(qc$sample_id=="[missing]") && !any(qc$disease_group=="[missing]"),
     "MISSING_SAMPLE_OR_DISEASE_GROUP")
normal <- qc$disease_group==NORMAL
need(sum(normal)==16688L && setequal(qc$sample_id[normal],DONORS),
     "ADULT_NORMAL_PARITY")
need(sum(normal & qc$major_compartment %in% A5)==16622L &&
     sum(normal & qc$major_compartment=="germ_cell")==14852L,
     "ADULT_NORMAL_COMPARTMENT_PARITY")
need(all(qc$cluster[normal]!="[missing]") &&
     all(qc$refined_cell_type[normal]!="[missing]"),
     "ADULT_NORMAL_ANNOTATION_MISSING")
rm(counts,meta)
invisible(gc())

# Group summaries; missing annotation labels, if any outside the adult-normal
# reference, are reported explicitly rather than dropped.
summary_rows <- list()
for (scope in c("all_retained_cells","adult_normal")) {
  ids <- if (scope=="adult_normal") which(normal) else seq_len(nrow(qc))
  for (group in c("cluster","refined_cell_type","major_compartment","sample_id")) {
    for (label in sort(unique(qc[[group]][ids]))) {
      ix <- ids[qc[[group]][ids]==label]
      v <- pct[ix]
      qs <- quantile(v,c(.25,.5,.75,.95),names=FALSE,type=7)
      summary_rows[[length(summary_rows)+1L]] <- data.frame(
        scope=scope,group=group,label=label,n_cells=length(ix),
        mean_mt_pct=mean(v),q25_mt_pct=qs[1],median_mt_pct=qs[2],
        q75_mt_pct=qs[3],q95_mt_pct=qs[4],max_mt_pct=max(v),
        n_ge_10=sum(v>=10),n_ge_20=sum(v>=20),n_ge_40=sum(v>=40))
    }
  }
}
summ <- do.call(rbind,summary_rows)
for (scope in c("all_retained_cells","adult_normal")) {
  target_n <- if (scope=="adult_normal") 16688L else 50685L
  for (group in c("cluster","refined_cell_type","major_compartment","sample_id"))
    need(sum(summ$n_cells[summ$scope==scope & summ$group==group])==target_n,
         "SUMMARY_TOTAL_PARITY")
}

# Thresholds are diagnostic sensitivity scenarios only, not exclusions.
# The original A7 rule is >=100 target and >=100 comparator cells, >=3 donors.
# A5 required the five compartments to be represented in all four donors.
support_rows <- list()
retention_rows <- list()
for (cut in c(Inf,THRESHOLDS)) {
  tag <- if (is.infinite(cut)) "baseline" else paste0("mt_lt_",cut)
  keep <- pct<cut
  for (d in DONORS) {
    di <- normal & qc$sample_id==d
    retention_rows[[length(retention_rows)+1L]] <- data.frame(
      scenario=tag,donor=d,baseline_cells=sum(di),retained_cells=sum(di&keep),
      excluded_cells=sum(di&!keep),retained_pct=100*sum(di&keep)/sum(di))
    for (target in A5) {
      n <- sum(di & keep & qc$major_compartment==target)
      support_rows[[length(support_rows)+1L]] <- data.frame(
        scenario=tag,family="A5",programme=target,donor=d,
        target_cells=n,other_germ_cells=NA_integer_,
        meets_original_cell_support=n>0,meets_20_target_cells=n>=20,
        meets_50_target_cells=n>=50,meets_100_target_cells=n>=100)
    }
    germ <- di & keep & qc$major_compartment=="germ_cell"
    for (target in A7) {
      n <- sum(germ & qc$refined_cell_type==target)
      other <- sum(germ & qc$refined_cell_type!=target)
      support_rows[[length(support_rows)+1L]] <- data.frame(
        scenario=tag,family="A7",programme=target,donor=d,
        target_cells=n,other_germ_cells=other,
        meets_original_cell_support=n>=100 && other>=100,
        meets_20_target_cells=n>=20,meets_50_target_cells=n>=50,
        meets_100_target_cells=n>=100)
    }
  }
}
support <- do.call(rbind,support_rows)
retention <- do.call(rbind,retention_rows)
need(nrow(support)==176L && nrow(retention)==16L,"SUPPORT_CENSUS")
baseline_a5 <- support[support$scenario=="baseline" & support$family=="A5",]
baseline_a7 <- support[support$scenario=="baseline" & support$family=="A7",]
need(sum(baseline_a5$target_cells)==16622L &&
     all(baseline_a5$meets_original_cell_support),"A5_BASELINE_SUPPORT")
elig <- tapply(baseline_a7$meets_original_cell_support,
               baseline_a7$programme,sum)
need(all(elig[A7]==c(3,3,3,3,3,4)),"A7_BASELINE_SUPPORT")
# Availability is an installation census, not a package execution test.
pkgs <- c("SeuratObject","Matrix","SingleCellExperiment","scDblFinder",
          "BiocParallel","scater","scran","xgboost")
versions <- do.call(rbind,lapply(pkgs,function(p) {
  available <- length(find.package(p,quiet=TRUE))>0L
  data.frame(package=p,installed=available,
             version=if(available)as.character(packageVersion(p))else "ABSENT")
}))

need(dir.create(OUT,recursive=FALSE,showWarnings=FALSE),"CREATE_OUTPUT")
write_tsv(qc,"P145_QC1_Cell_Level_Mitochondrial_QC_LOCAL_ONLY.tsv")
write_tsv(summ,"P145_QC1_Mitochondrial_Group_Summary.tsv")
write_tsv(support,"P145_QC1_Donor_Programme_Support.tsv")
write_tsv(retention,"P145_QC1_Adult_Normal_Retention.tsv")
write_tsv(versions,"P145_QC1_Package_Versions.tsv")
write_tsv(data.frame(feature=MT),"P145_QC1_Mitochondrial_Features.tsv")

cat("CELLS=",nrow(qc),"\n",sep="")
cat("ADULT_NORMAL_CELLS=",sum(normal),"\n",sep="")
cat("MITOCHONDRIAL_FEATURES=",length(MT),"\n",sep="")
cat("ALL_CELL_MEDIAN_MT_PERCENT=",median(pct),"\n",sep="")
cat("ADULT_NORMAL_MEDIAN_MT_PERCENT=",median(pct[normal]),"\n",sep="")
for (t in THRESHOLDS) {
  cat("THRESHOLD=",t," ALL_GE=",sum(pct>=t),
      " ADULT_NORMAL_GE=",sum(normal & pct>=t),"\n",sep="")
}
print(retention,row.names=FALSE)
print(versions,row.names=FALSE)
status <- "PASS_P145_QC1_MITOCHONDRIAL_QC"
output_files <- sort(list.files(OUT,full.names=TRUE))
receipt <- c(paste0("FINAL_STATUS=",status),
             paste0("REFERENCE_SHA256=",EXPECTED),
             paste0("R_VERSION=",R.version.string),
             paste0("LOCALE=",Sys.getlocale()),
             "CELLS=50685","ADULT_NORMAL_CELLS=16688",
             "MITOCHONDRIAL_FEATURES=37",
             "MT_FRACTION=100*sum(37_MT_gene_counts)/sum(all_gene_counts)",
             "RETENTION_SCENARIOS=baseline|mt_lt_10|mt_lt_20|mt_lt_40",
             "SOURCE_OBJECTS_MODIFIED=0","APPROVED_ALIASES=0",
             "BULK_PROJECTION_RERUNS=0","SIGNATURE_REDERIVATIONS=0",
             "NEW_MITOCHONDRIAL_QC_ANALYSIS=YES","DOUBLET_DETECTION_RUN=NO",
             "FROZEN_SUBMISSION_FILES_MODIFIED=0",
             vapply(output_files,function(p)paste("OUTPUT_SHA256",basename(p),hash(p),sep="\t"),
                    character(1)))
writeLines(receipt,file.path(OUT,"P145_QC1_Receipt.txt"))
need(file.info(file.path(OUT,"P145_QC1_Receipt.txt"))$size>0,"EMPTY_RECEIPT")
cat("OUTPUT_DIR=",OUT,"\n",sep="")
cat("SOURCE_OBJECTS_MODIFIED=0\nAPPROVED_ALIASES=0\n")
cat("BULK_PROJECTION_RERUNS=0\nSIGNATURE_REDERIVATIONS=0\n")
cat("DOUBLET_DETECTION_RUN=NO\nFROZEN_SUBMISSION_FILES_MODIFIED=0\n")
cat("FINAL_STATUS=",status,"\n",sep="")
