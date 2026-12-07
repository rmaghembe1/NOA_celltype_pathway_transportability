#!/usr/bin/env Rscript
# R2 M6: predicted doublets in the four adult-normal donors, by capture.
# No source modification, no package installation, no identifier approval,
# no signature rederivation or bulk projection. Cell-level output stays local.
options(stringsAsFactors=FALSE, mc.cores=1)
ROOT <- normalizePath(Sys.getenv("NOA_PROJECT_ROOT", unset=getwd()), mustWork=TRUE)
R2 <- file.path(ROOT,"revision/PLOS_R2_20261203")
ENV <- Sys.getenv("CONDA_PREFIX")
QC1 <- file.path(R2,"P145_QC1_Mitochondrial_Fractions_20261203")
OUT <- file.path(R2,"P145_QC2_B_Capture_Aware_Doublets_20261203")
MAT <- file.path(ROOT,"data/processed/GSE149512_primary_qc_filtered",
                 "GSE149512_primary_qc_filtered_sparse_matrix.rds")
QFILE <- file.path(QC1,"P145_QC1_Cell_Level_Mitochondrial_QC_LOCAL_ONLY.tsv")
MFILE <- file.path(QC1,"P145_QC1_Mitochondrial_Features.tsv")
RECEIPT <- file.path(QC1,"P145_QC1_Receipt.txt")
REF_SHA <- "763e6294dfa75e86b2adf2abc4a05dc8ab70566116a1fde1ca815fe816479308"
EXPECTED <- setNames(c(
  "cd795d392838e216ca1739b73c454759af71cfa70e1e1af442f5d411a9468a99",
  "d830f1d0cdf5209944a65b221589baac1625b9e0c2e2b5b2ba9921ebdfc71c85",
  "066360ef153055e76f6b63d07d1fa5d416cda020b34d46092dd51e50ecc7dc15"
),c(MAT,QFILE,MFILE))
DONORS <- c("GSM4504182","GSM4504191","GSM4504192","GSM4504193")
A5 <- c("germ_cell","somatic_stromal","somatic_Sertoli","immune_myeloid","vascular_endothelial")
A7 <- c("elongating_late_spermatid","round_elongating_spermatid",
        "spermatid_flagellar_germ_cell","meiotic_postmeiotic_transition_germ_cell",
        "spermatogonia_early_germ_cell","meiotic_spermatocyte")
need <- function(ok,msg) if(!isTRUE(ok)) stop(paste0("STOP_",msg),call.=FALSE)
hash <- function(p) {
  need(file.exists(p) && !dir.exists(p) && identical(Sys.readlink(p),""),"INVALID_INPUT_FILE")
  z <- system2("sha256sum",shQuote(p),stdout=TRUE,stderr=TRUE)
  need(length(z)==1L && is.null(attr(z,"status")),"HASH_FAILED")
  h <- strsplit(z,"[[:space:]]+")[[1]][1]
  need(grepl("^[a-f0-9]{64}$",h),"HASH_FORMAT")
  h
}
write_tsv <- function(x,name) {
  p <- file.path(OUT,name)
  need(!file.exists(p),"OUTPUT_EXISTS")
  write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
  need(file.info(p)$size>0,"EMPTY_OUTPUT")
}
read_tsv <- function(p) read.delim(p,check.names=FALSE,quote="",comment.char="",stringsAsFactors=FALSE)
cat("GATE=NOA_R2_P145_QC2_B\nMODE=CAPTURE_AWARE_DOUBLET_PREDICTION\n")
need(dir.exists(R2) && !file.exists(OUT) && (is.na(Sys.readlink(OUT)) || !nzchar(Sys.readlink(OUT))),"OUTPUT_EXISTS_OR_R2_MISSING")
need(identical(normalizePath(Sys.getenv("CONDA_PREFIX"),mustWork=TRUE),normalizePath(ENV,mustWork=TRUE)),"WRONG_ENVIRONMENT")
versions <- c(scDblFinder="1.16.0",SingleCellExperiment="1.24.0",Matrix="1.6.5",
              BiocParallel="1.36.0",scater="1.30.1",scran="1.30.0",xgboost="1.7.6.1")
need(as.character(getRversion())=="4.3.3","R_VERSION")
for(p in names(versions)) {
  need(requireNamespace(p,quietly=TRUE),paste0("PACKAGE_MISSING_",p))
  need(as.character(packageVersion(p))==versions[[p]],paste0("PACKAGE_VERSION_",p))
  need(startsWith(normalizePath(find.package(p)),paste0(normalizePath(ENV),"/")),paste0("PACKAGE_OUTSIDE_ENV_",p))
}
for(p in names(EXPECTED)) {
  need(hash(p)==EXPECTED[[p]],paste0("INPUT_HASH_",basename(p)))
  cat("AUTHENTICATED=",p,"\n",sep="")
}
r <- readLines(RECEIPT,warn=FALSE)
need(all(c("FINAL_STATUS=PASS_P145_QC1_MITOCHONDRIAL_QC",paste0("REFERENCE_SHA256=",REF_SHA),
           "CELLS=50685","ADULT_NORMAL_CELLS=16688","MITOCHONDRIAL_FEATURES=37") %in% r),"QC1_RECEIPT")
for(p in c(QFILE,MFILE)) need(paste("OUTPUT_SHA256",basename(p),EXPECTED[[p]],sep="\t") %in% r,"QC1_RECEIPT_HASH")

# Functional smoke test before production, not a biological validation.
fit <- function(m,rate,uncertainty,seed,synthetic=FALSE) {
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  sce <- SingleCellExperiment::SingleCellExperiment(assays=list(counts=m))
  args <- list(sce=sce,clusters=NULL,samples=NULL,dbr=rate,dbr.sd=uncertainty,
               returnType="sce",verbose=TRUE,BPPARAM=BiocParallel::SerialParam(RNGseed=seed))
  if(synthetic) args <- c(args,list(nfeatures=400L,dims=10L,includePCs=9L,artificialDoublets=600L))
  z <- do.call(scDblFinder::scDblFinder,args)
  cd <- SummarizedExperiment::colData(z)
  need(identical(colnames(z),colnames(m)),"DOUBLET_CELL_ORDER")
  need(all(c("scDblFinder.score","scDblFinder.class") %in% names(cd)),"DOUBLET_OUTPUT_SCHEMA")
  ans <- data.frame(cell_id=colnames(z),score=as.numeric(cd$scDblFinder.score),
                    call=as.character(cd$scDblFinder.class))
  need(nrow(ans)==ncol(m) && !anyDuplicated(ans$cell_id) &&
       all(is.finite(ans$score)) && all(ans$score>=0 & ans$score<=1) &&
       all(ans$call %in% c("singlet","doublet")),"DOUBLET_OUTPUT_VALUES")
  ans
}
set.seed(145201L)
toy <- matrix(rpois(500L*570L,lambda=1),nrow=500L)
for(i in 1:3) {
  rr <- ((i-1L)*50L+1L):(i*50L)
  cc <- ((i-1L)*190L+1L):(i*190L)
  toy[rr,cc] <- toy[rr,cc]+matrix(rpois(50L*190L,lambda=6),nrow=50L)
}
toy <- cbind(toy,toy[,1:30]+toy[,191:220])
rownames(toy) <- paste0("toy_gene_",seq_len(nrow(toy)))
colnames(toy) <- paste0("toy_cell_",seq_len(ncol(toy)))
toy <- methods::as(Matrix::Matrix(toy,sparse=TRUE),"dgCMatrix")
test <- fit(toy,.05,.02,145202L,synthetic=TRUE)
need(nrow(test)==600L,"SMOKE_TEST_COUNT")
cat("SYNTHETIC_MODEL_FIT=PASS\n")
rm(toy,test); invisible(gc())

# Use the previously authenticated QC-filtered sparse RDS, not an integrated
# or normalized assay. Join to the QC1 metadata by exact cell identifier.
q <- read_tsv(QFILE)
req <- c("cell_id","sample_id","disease_group","cluster","major_compartment","refined_cell_type",
         "total_counts","mitochondrial_counts","mitochondrial_percent")
need(all(req %in% names(q)) && nrow(q)==50685L && !anyDuplicated(q$cell_id),"QC1_CELL_SCHEMA")
mt <- read_tsv(MFILE)$feature
need(length(mt)==37L && !anyDuplicated(mt),"MITOCHONDRIAL_FEATURES")
m <- readRDS(MAT)
need(inherits(m,"dgCMatrix") && identical(as.integer(dim(m)),c(44453L,50685L)),"MATRIX_CLASS_DIM")
need(!anyDuplicated(rownames(m)) && !anyDuplicated(colnames(m)) && setequal(colnames(m),q$cell_id),"MATRIX_CELL_IDENTITY")
need(setequal(rownames(m)[startsWith(rownames(m),"MT.")],mt) && !any(startsWith(rownames(m),"MT-")),"MATRIX_MT_NAMES")
q <- q[match(colnames(m),q$cell_id),,drop=FALSE]
need(identical(q$cell_id,colnames(m)),"CELL_ID_ORDER")
lib <- as.numeric(Matrix::colSums(m)); mc <- as.numeric(Matrix::colSums(m[mt,,drop=FALSE]))
need(all(lib>0) && all(lib==q$total_counts) && all(mc==q$mitochondrial_counts) &&
     all(abs(100*mc/lib-q$mitochondrial_percent)<1e-8),"QC1_COUNT_AND_MT_PARITY")
normal <- q$disease_group=="adult_normal_spermatogenesis"
need(sum(normal)==16688L && setequal(q$sample_id[normal],DONORS),"NORMAL_REFERENCE")
q <- q[normal,,drop=FALSE]; m <- m[,normal,drop=FALSE]
need(all(is.finite(m@x)) && all(m@x>=0) && all(m@x==floor(m@x)),"NONINTEGER_OR_INVALID_COUNTS")
need(identical(colnames(m),q$cell_id) && sum(q$major_compartment %in% A5)==16622L &&
     sum(q$major_compartment=="germ_cell")==14852L,"NORMAL_REFERENCE_PARITY")
need(all(as.integer(table(factor(q$sample_id,levels=DONORS)))==c(6447L,3217L,3476L,3548L)),"DONOR_TOTALS")
q$capture <- ifelse(q$sample_id==DONORS[1],"10x_LZ003","BD_LZ013_LZ014_LZ015")
cat("QC1_CELL_ID_AND_COUNT_MT_PARITY=PASS\nADULT_NORMAL_CELLS=16688\n")
print(table(q$capture,q$sample_id))
need(dir.create(OUT,recursive=FALSE,showWarnings=FALSE),"CREATE_OUTPUT")

# Three independent fits. The same BD seed is used for the rate-sensitivity fit.
# 10x approximate 5% prior; BD rate uncertain (wide prior for primary, narrower
# 5% +/- 2.5 percentage points for sensitivity). These are assumptions, not
# experimentally established multiplet rates. Random artificial doublets.
plan <- data.frame(model=c("10x_primary","BD_primary_wide","BD_rate_sensitivity"),
                   capture=c("10x_LZ003","BD_LZ013_LZ014_LZ015","BD_LZ013_LZ014_LZ015"),
                   dbr=c(.05,.05,.05),dbr_sd=c(.02,1,.025),seed=c(145211L,145212L,145212L))
write_tsv(plan,"P145_QC2_B_Model_Plan.tsv")
writeLines(capture.output(sessionInfo()),file.path(OUT,"P145_QC2_B_Session_Info.txt"))
res <- list()
for(i in seq_len(nrow(plan))) {
  p <- plan[i,]; ix <- which(q$capture==p$capture)
  cat("START_MODEL=",p$model," N_CELLS=",length(ix)," DBR=",p$dbr," DBR_SD=",p$dbr_sd,"\n",sep="")
  x <- fit(m[,ix,drop=FALSE],p$dbr,p$dbr_sd,p$seed)
  x$model <- p$model; x$capture <- p$capture
  res[[p$model]] <- x
  write_tsv(x,paste0("P145_QC2_B_",p$model,"_Calls_LOCAL_ONLY.tsv"))
  cat("COMPLETE_MODEL=",p$model," PREDICTED_DOUBLETS=",sum(x$call=="doublet"),"\n",sep="")
  invisible(gc())
}
primary <- rbind(res[["10x_primary"]],res[["BD_primary_wide"]])
alt <- rbind(res[["10x_primary"]],res[["BD_rate_sensitivity"]])
for(x in list(primary,alt)) need(nrow(x)==16688L && !anyDuplicated(x$cell_id) && setequal(x$cell_id,q$cell_id),"MODEL_CENSUS")
primary <- primary[match(q$cell_id,primary$cell_id),]
alt <- alt[match(q$cell_id,alt$cell_id),]
q$primary_score <- primary$score; q$primary_call <- primary$call
q$alternative_score <- alt$score; q$alternative_call <- alt$call
write_tsv(q,"P145_QC2_B_Adult_Normal_Combined_Calls_LOCAL_ONLY.tsv")

rows <- list()
for(sc in c("primary","alternative")) {
  call <- q[[paste0(sc,"_call")]]; score <- q[[paste0(sc,"_score")]]
  for(group in c("capture","sample_id","cluster","refined_cell_type","major_compartment")) {
    for(label in sort(unique(q[[group]]))) {
      ix <- which(q[[group]]==label); n <- length(ix); k <- sum(call[ix]=="doublet")
      rows[[length(rows)+1L]] <- data.frame(scenario=sc,group=group,label=label,n_cells=n,
        predicted_doublets=k,doublet_pct=100*k/n,median_score=median(score[ix]),
        n_mt_ge20=sum(q$mitochondrial_percent[ix]>=20),
        n_doublet_and_mt_ge20=sum(call[ix]=="doublet" & q$mitochondrial_percent[ix]>=20),
        n_singlet_mt_lt20=sum(call[ix]=="singlet" & q$mitochondrial_percent[ix]<20))
    }
  }
}
groups <- do.call(rbind,rows)
for(sc in c("primary","alternative")) for(g in unique(groups$group))
  need(sum(groups$n_cells[groups$scenario==sc & groups$group==g])==16688L,"GROUP_TOTALS")
write_tsv(groups,"P145_QC2_B_Doublet_Group_Summary.tsv")
agreement <- as.data.frame(table(capture=q$capture,primary=q$primary_call,alternative=q$alternative_call))
write_tsv(agreement,"P145_QC2_B_Call_Agreement.tsv")

# Diagnose original support after filtering; no rederivation or exclusion yet.
keeps <- list(baseline=rep(TRUE,nrow(q)),mt_lt_20=q$mitochondrial_percent<20,
              primary_singlet=q$primary_call=="singlet",
              primary_singlet_mt_lt_20=q$primary_call=="singlet" & q$mitochondrial_percent<20,
              alternative_singlet=q$alternative_call=="singlet",
              alternative_singlet_mt_lt_20=q$alternative_call=="singlet" & q$mitochondrial_percent<20)
rows <- list(); support_summary <- list()
for(sc in names(keeps)) {
  keep <- keeps[[sc]]
  a5_complete <- setNames(logical(length(DONORS)),DONORS)
  for(d in DONORS) {
    di <- q$sample_id==d & keep
    ns <- vapply(A5,function(t)sum(di & q$major_compartment==t),integer(1))
    a5_complete[[d]] <- all(ns>0)
    for(t in A5) rows[[length(rows)+1L]] <- data.frame(scenario=sc,family="A5",programme=t,donor=d,
      target_cells=ns[[t]],other_germ_cells=NA_integer_,meets_original_support=ns[[t]]>0,
      A5_complete_donor=a5_complete[[d]])
    germ <- di & q$major_compartment=="germ_cell"
    for(t in A7) {
      n <- sum(germ & q$refined_cell_type==t); other <- sum(germ & q$refined_cell_type!=t)
      rows[[length(rows)+1L]] <- data.frame(scenario=sc,family="A7",programme=t,donor=d,
        target_cells=n,other_germ_cells=other,meets_original_support=n>=100 & other>=100,
        A5_complete_donor=NA)
    }
  }
  cat("SUPPORT_SCENARIO=",sc," RETAINED=",sum(keep)," A5_COMPLETE_DONORS=",sum(a5_complete),"\n",sep="")
}
support <- do.call(rbind,rows)
need(nrow(support)==length(keeps)*44L,"SUPPORT_ROWS")
for(sc in names(keeps)) for(f in c("A5","A7")) for(t in (if(f=="A5") A5 else A7)) {
  a <- support[support$scenario==sc & support$family==f & support$programme==t,]
  support_summary[[length(support_summary)+1L]] <- data.frame(scenario=sc,family=f,programme=t,
    total_target_cells=sum(a$target_cells),donors_meeting_original_support=sum(a$meets_original_support),
    complete_A5_donors=if(f=="A5")sum(a$A5_complete_donor) else NA_integer_,
    original_design_feasible=if(f=="A5")all(a$A5_complete_donor) else sum(a$meets_original_support)>=3L)
}
support_sum <- do.call(rbind,support_summary)
need(all(support_sum$original_design_feasible[support_sum$scenario=="baseline"]),"BASELINE_SUPPORT")
write_tsv(support,"P145_QC2_B_Donor_Programme_Support.tsv")
write_tsv(support_sum,"P145_QC2_B_Programme_Support_Summary.tsv")
cat("\n=== CAPTURE AND DONOR SUMMARIES ===\n")
print(groups[groups$group %in% c("capture","sample_id"),],row.names=FALSE)
cat("\n=== PRIMARY/ALTERNATIVE AGREEMENT ===\n"); print(agreement,row.names=FALSE)
cat("\n=== PROGRAMMES WITH REDUCED ORIGINAL SUPPORT ===\n")
print(support_sum[!support_sum$original_design_feasible,],row.names=FALSE)
status <- "PASS_P145_QC2_B_CAPTURE_AWARE_DOUBLET_EVIDENCE"
output_files <- sort(list.files(OUT,full.names=TRUE))
receipt <- c(paste0("FINAL_STATUS=",status),"SYNTHETIC_MODEL_FIT=PASS",paste0("QC1_REFERENCE_SHA256=",REF_SHA),
             "SOURCE_COUNT_MATRIX=AUTHENTICATED_QC_FILTERED_SPARSE_RDS",
             "CELL_IDS_TOTAL_COUNTS_MT_COUNTS_PARITY_WITH_QC1=PASS",
             "FULL_ELEMENTWISE_PARITY_TO_SEURAT_NOT_TESTED", "ADULT_NORMAL_CELLS=16688","CAPTURE_GROUPS=2","PRODUCTION_FITS=3",
             "CALLS_ARE_COMPUTATIONAL_PREDICTIONS","BD_RESIDUAL_MULTIPLET_RATE_UNKNOWN",
             "NO_SOURCE_OBJECTS_MODIFIED","APPROVED_ALIASES=0","SIGNATURE_REDERIVATIONS=0",
             "BULK_PROJECTION_RERUNS=0","FROZEN_SUBMISSION_FILES_MODIFIED=0",
             vapply(names(EXPECTED),function(p)paste("INPUT_SHA256",p,EXPECTED[[p]],sep="\t"),character(1)),
             vapply(output_files,function(p)paste("OUTPUT_SHA256",basename(p),hash(p),sep="\t"),character(1)))
writeLines(receipt,file.path(OUT,"P145_QC2_B_Receipt.txt"))
cat("OUTPUT_DIR=",OUT,"\n",sep="")
cat("FINAL_STATUS=",status,"\n",sep="")
