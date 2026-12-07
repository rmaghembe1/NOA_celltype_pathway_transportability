#!/usr/bin/env Rscript
# R2 M6: baseline replay and QC sensitivity, original A5_R3/A7 selection rules.
# Original symbols only. No reannotation, no alias approval, no source writes.
options(stringsAsFactors=FALSE, mc.cores=1)
  # Use the active R library paths.
ROOT <- normalizePath(Sys.getenv("NOA_PROJECT_ROOT", unset=getwd()), mustWork=TRUE)
R1 <- file.path(ROOT,'revision/PLOS_R1_20261020')
R2 <- file.path(ROOT,'revision/PLOS_R2_20261203')
QC1 <- file.path(R2,'P145_QC1_Mitochondrial_Fractions_20261203')
QC2 <- file.path(R2,'P145_QC2_B_Capture_Aware_Doublets_20261203')
OUT <- file.path(R2,'P145_QC3_A_Signature_Robustness_20261203')
REF <- file.path(ROOT,'data/processed/GSE149512_seurat/GSE149512_primary_qc_filtered_seurat_annotated_refined.rds')
MAT <- file.path(ROOT,'data/processed/GSE149512_primary_qc_filtered/GSE149512_primary_qc_filtered_sparse_matrix.rds')
Z5 <- file.path(R1,'R1_A5_normal_only_signatures_20261022T073450Z.zip')
Z7 <- file.path(R1,'R1_A7_normal_only_germ_maturation_20261022T103249Z.zip')
G216 <- file.path(ROOT,'data/processed/GSE216907/GSE216907_gene_symbol_tpm_matrix_gencode_v39.tsv')
G458 <- file.path(ROOT,'data/processed/GSE45885/GSE45885_gene_symbol_expression_matrix.tsv')
EXPECTED <- setNames(c('763e6294dfa75e86b2adf2abc4a05dc8ab70566116a1fde1ca815fe816479308',
 'cd795d392838e216ca1739b73c454759af71cfa70e1e1af442f5d411a9468a99',
 '0958cec13d09dbc37d9126462f43211fd1ae9b8b487a308567a76902ad326bc2',
 'e6dabb8a889463099d99fb184048df8d8187760ed57ab1a38a9aa7cd212e785c',
 '5b8de22cfff2c72d11246b0626756fbf4124ab9f395e499e18d810a85c31111f',
 'b7d45ad57eb1b73a648d36b6fd90c93324e30582968eafd8d353d061451b8ec7'),
 c(REF,MAT,Z5,Z7,G216,G458))
DONORS <- c('GSM4504182','GSM4504191','GSM4504192','GSM4504193')
A5 <- c('germ_cell','somatic_stromal','somatic_Sertoli','immune_myeloid','vascular_endothelial')
A7 <- c('elongating_late_spermatid','round_elongating_spermatid','spermatid_flagellar_germ_cell',
 'meiotic_postmeiotic_transition_germ_cell','spermatogonia_early_germ_cell','meiotic_spermatocyte')
PROGRAMMES <- c(A5,A7)
NORMAL <- 'adult_normal_spermatogenesis'
need <- function(ok,msg) if(!isTRUE(ok)) stop(paste0('STOP_',msg),call.=FALSE)
hash <- function(p) {
 need(file.exists(p) && !dir.exists(p) && identical(Sys.readlink(p),''),'INVALID_INPUT_FILE')
 ans <- system2('sha256sum',shQuote(p),stdout=TRUE,stderr=TRUE)
 need(length(ans)==1L && is.null(attr(ans,'status')),'HASH_FAILED')
 h <- strsplit(ans,'[[:space:]]+')[[1]][1]
 need(grepl('^[a-f0-9]{64}$',h),'HASH_FORMAT'); h
}
read_tsv <- function(p) read.delim(p,check.names=FALSE,quote='',comment.char='',stringsAsFactors=FALSE)
write_tsv <- function(x,name) {
 p <- file.path(OUT,name); need(!file.exists(p),'OUTPUT_FILE_EXISTS')
 write.table(x,p,sep='\t',quote=FALSE,row.names=FALSE,na='NA')
 need(file.info(p)$size>0,'EMPTY_OUTPUT')
}
zip_table <- function(z,name) {
 m <- unzip(z,list=TRUE)$Name
 m <- m[basename(m)==name]; need(length(m)==1L,paste0('ARCHIVE_MEMBER_',name))
 tmp <- tempfile('noa_qc3_zip_')
 need(dir.create(tmp,mode='0700'),'ZIP_TEMP_DIRECTORY')
 on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
 unzip(z,files=m,exdir=tmp,junkpaths=TRUE,overwrite=FALSE)
 p <- file.path(tmp,name)
 need(file.exists(p) && !dir.exists(p) && identical(Sys.readlink(p),''),'ZIP_MEMBER_EXTRACTION')
 read.delim(p,check.names=FALSE,stringsAsFactors=FALSE)
}
verify_receipt <- function(dir,name,marker) {
 p <- file.path(dir,name); ph <- hash(p); r <- readLines(p,warn=FALSE)
 need(marker %in% r,'PARENT_RECEIPT_STATUS')
 rows <- strsplit(r[startsWith(r,'OUTPUT_SHA256\t')],'\t',fixed=TRUE)
 need(length(rows)>0L && all(lengths(rows)==3L),'PARENT_HASH_SCHEMA')
 h <- vapply(rows,`[[`,character(1),3L); n <- vapply(rows,`[[`,character(1),2L)
 need(!anyDuplicated(n) && all(basename(n)==n) && all(grepl('^[a-f0-9]{64}$',h)),'PARENT_HASH_ROWS')
 f <- file.path(dir,n)
 for(i in seq_along(f)) need(hash(f[i])==h[i],paste0('PARENT_OUTPUT_HASH_',n[i]))
 c(setNames(ph,p),setNames(h,f))
}
cat('GATE=NOA_R2_P145_QC3_A\nMODE=BASELINE_REPLAY_AND_QC_SIGNATURE_SENSITIVITY\n')
need(dir.exists(R2) && !file.exists(OUT) && (is.na(Sys.readlink(OUT)) || !nzchar(Sys.readlink(OUT))),'OUTPUT_EXISTS_OR_R2_MISSING')
for(p in names(EXPECTED)) {need(hash(p)==EXPECTED[[p]],paste0('SOURCE_HASH_',basename(p))); cat('AUTHENTICATED=',p,'\n',sep='')}
qc1hash <- verify_receipt(QC1,'P145_QC1_Receipt.txt','FINAL_STATUS=PASS_P145_QC1_MITOCHONDRIAL_QC')
qc2hash <- verify_receipt(QC2,'P145_QC2_B_Receipt.txt','FINAL_STATUS=PASS_P145_QC2_B_CAPTURE_AWARE_DOUBLET_EVIDENCE')
need(length(qc1hash)==7L && length(qc2hash)==11L,'PARENT_OUTPUT_CENSUS')
need(requireNamespace('SeuratObject',quietly=TRUE) && requireNamespace('Matrix',quietly=TRUE),'PACKAGES')
need(as.character(packageVersion('SeuratObject'))=='5.4.0' && as.character(packageVersion('Matrix'))=='1.6.5','PACKAGE_VERSIONS')
q <- read_tsv(file.path(QC2,'P145_QC2_B_Adult_Normal_Combined_Calls_LOCAL_ONLY.tsv'))
req <- c('cell_id','sample_id','disease_group','cluster','major_compartment','refined_cell_type','total_counts','mitochondrial_counts','mitochondrial_percent','primary_call','alternative_call')
need(all(req %in% names(q)) && nrow(q)==16688L && !anyDuplicated(q$cell_id) && all(q$disease_group==NORMAL),'QC2_CELL_SCHEMA')
need(all(q$primary_call %in% c('singlet','doublet')) && all(q$alternative_call %in% c('singlet','doublet')) && all(is.finite(q$mitochondrial_percent)),'QC2_CELL_VALUES')
need(sum(q$primary_call=='doublet')==1155L && sum(q$alternative_call=='doublet')==1112L,'QC2_DOUBLET_CENSUS')
obj <- readRDS(REF)
need(inherits(obj,'Seurat') && 'RNA' %in% names(obj@assays),'REFERENCE_CLASS')
md <- obj@meta.data
allcounts <- SeuratObject::GetAssayData(obj,assay='RNA',layer='counts')
need(inherits(allcounts,'dgCMatrix') && identical(as.integer(dim(allcounts)),c(44453L,50685L)) && !anyDuplicated(rownames(allcounts)) && !anyDuplicated(colnames(allcounts)),'COUNTS_SCHEMA')
normal <- rownames(md)[md$disease_group_curated==NORMAL]
need(length(normal)==16688L && setequal(normal,q$cell_id),'NORMAL_CELL_SET')
q <- q[match(normal,q$cell_id),,drop=FALSE]; md <- md[normal,,drop=FALSE]
need(identical(q$cell_id,rownames(md)) && all(q$sample_id==as.character(md$sample_id)) && all(q$major_compartment==as.character(md$major_compartment)) && all(q$refined_cell_type==as.character(md$refined_cell_type)),'METADATA_PARITY')
counts <- allcounts[,normal,drop=FALSE]; rm(allcounts,obj,md); invisible(gc())
need(identical(colnames(counts),q$cell_id) && all(Matrix::colSums(counts)==q$total_counts),'NORMAL_COUNT_PARITY')
# Close the previously explicit count-matrix limitation on the exact analysis subset.
m <- readRDS(MAT)
need(inherits(m,'dgCMatrix') && identical(as.integer(dim(m)),c(44453L,50685L)) && setequal(rownames(m),rownames(counts)) && all(normal %in% colnames(m)),'SPARSE_REFERENCE_SCHEMA')
ri <- match(rownames(counts),rownames(m)); ci <- match(normal,colnames(m))
for(start in seq.int(1L,length(normal),by=256L)) {
 j <- start:min(start+255L,length(normal))
 need(Matrix::nnzero(counts[,j,drop=FALSE]-m[ri,ci[j],drop=FALSE])==0L,'ADULT_NORMAL_ELEMENTWISE_COUNT_PARITY')
}
rm(m,ri,ci); invisible(gc()); cat('ADULT_NORMAL_ELEMENTWISE_COUNT_PARITY=PASS\n')
need(sum(q$major_compartment %in% A5)==16622L && sum(q$major_compartment=='germ_cell')==14852L,'BASELINE_REFERENCE_COUNTS')
orig5 <- zip_table(Z5,'A5_normal_only_major_compartment_signatures.tsv')
orig7 <- zip_table(Z7,'A7_normal_only_germ_maturation_signatures.tsv')
orig <- setNames(lapply(PROGRAMMES,function(t) {
 x <- if(t %in% A5) orig5 else orig7
 x <- x[x$signature==t,,drop=FALSE]; x <- x[order(x$rank),,drop=FALSE]
 need(nrow(x)==100L && all(x$rank==seq_len(100L)) && !anyDuplicated(x$gene),'FROZEN_SIGNATURE_SCHEMA'); as.character(x$gene)
}),PROGRAMMES)
ref5 <- zip_table(Z5,'A5_normal_donor_by_supported_compartment_counts.tsv')
ref7 <- zip_table(Z7,'A7_normal_donor_target_cell_support.tsv')
obs5 <- table(factor(q$sample_id,levels=DONORS),factor(q$major_compartment,levels=A5))
need(all(obs5==as.matrix(ref5[match(DONORS,ref5$sample_id),A5])),'A5_BASELINE_DONOR_SUPPORT')
for(i in seq_len(nrow(ref7))) {
 a <- q$sample_id==ref7$donor[i] & q$major_compartment=='germ_cell'
 need(sum(a & q$refined_cell_type==ref7$signature[i])==ref7$target_cells[i] && sum(a & q$refined_cell_type!=ref7$signature[i])==ref7$other_germ_cells[i],'A7_BASELINE_DONOR_SUPPORT')
}
# Exact original rank hierarchy and cutoffs; no forced cross-programme disjointness.
select_genes <- function(spec,expr,nreq) {
 positive <- rowSums(spec>0); strong <- rowSums(spec>=0.5)
 med <- apply(spec,1,median); mn <- apply(spec,1,min); me <- apply(expr,1,median)
 eligible <- positive>=nreq & strong>=nreq & med>=0.5 & me>=1
 genes <- rownames(spec)
 o <- order(-eligible,-med,-mn,-me,genes)
 selected <- head(genes[o][eligible[o]],100L)
 list(genes=selected,eligible=genes[eligible],med=med,minimum=mn,expr=me,positive=positive,strong=strong)
}
empty <- function(why,donors=character()) list(genes=character(),eligible=character(),donors=donors,status=why)
logcpm <- function(v) {lib <- sum(v); need(is.finite(lib) && lib>0,'ZERO_PSEUDOBULK_LIBRARY'); log2(v/lib*1e6+1)}
derive <- function(keep) {
 ans <- setNames(vector('list',length(PROGRAMMES)),PROGRAMMES)
 # A5 original design requires all five compartments in each of all four donors.
 ix <- which(keep & q$major_compartment %in% A5)
 tab <- table(factor(q$sample_id[ix],levels=DONORS),factor(q$major_compartment[ix],levels=A5))
 if(any(tab==0)) {
  for(t in A5) ans[[t]] <- empty('HOLD_A5_DONOR_COMPARTMENT_ABSENT',DONORS[rowSums(tab>0)==length(A5)])
 } else {
  grp <- paste(q$sample_id[ix],q$major_compartment[ix],sep='__'); lev <- unique(grp)
  design <- Matrix::sparseMatrix(i=seq_along(ix),j=match(grp,lev),x=1,dims=c(length(ix),length(lev)),dimnames=list(q$cell_id[ix],lev))
  pb <- counts[,ix,drop=FALSE] %*% design; lib <- Matrix::colSums(pb)
  need(all(lib>0),'A5_ZERO_PSEUDOBULK_LIBRARY')
  lc <- log2(t(t(as.matrix(pb))/lib*1e6)+1)
  for(t in A5) {
   spec <- matrix(NA_real_,nrow=nrow(counts),ncol=length(DONORS),dimnames=list(rownames(counts),DONORS)); ex <- spec
   for(d in DONORS) {
    ex[,d] <- lc[,paste(d,t,sep='__')]
    spec[,d] <- ex[,d]-apply(lc[,paste(d,setdiff(A5,t),sep='__'),drop=FALSE],1,max)
   }
   a <- select_genes(spec,ex,3L); a$donors <- DONORS; a$status <- if(length(a$genes)>=20L) 'PASS' else 'HOLD_FEWER_THAN_20_MARKERS'; ans[[t]] <- a
  }
 }
 # A7 target versus all other germ cells, same donor. Reevaluate eligibility
 # using exactly the original >=100 target and >=100 comparator rule.
 for(t in A7) {
  g <- keep & q$major_compartment=='germ_cell'
  ok <- vapply(DONORS,function(d)sum(g & q$sample_id==d & q$refined_cell_type==t)>=100L && sum(g & q$sample_id==d & q$refined_cell_type!=t)>=100L,logical(1))
  ds <- DONORS[ok]
  if(length(ds)<3L) {ans[[t]] <- empty('HOLD_A7_FEWER_THAN_3_DONORS',ds); next}
  spec <- matrix(NA_real_,nrow=nrow(counts),ncol=length(ds),dimnames=list(rownames(counts),ds)); ex <- spec
  for(d in ds) {
   di <- g & q$sample_id==d
   ex[,d] <- logcpm(Matrix::rowSums(counts[,di & q$refined_cell_type==t,drop=FALSE]))
   other <- logcpm(Matrix::rowSums(counts[,di & q$refined_cell_type!=t,drop=FALSE]))
   spec[,d] <- ex[,d]-other
  }
  a <- select_genes(spec,ex,max(3L,ceiling(.75*length(ds)))); a$donors <- ds; a$status <- if(length(a$genes)>=20L) 'PASS' else 'HOLD_FEWER_THAN_20_MARKERS'; ans[[t]] <- a
 }
 ans
}
prepare_z <- function(p,logtpm) {
 x <- as.matrix(read.delim(p,check.names=FALSE,row.names=1)); storage.mode(x) <- 'double'
 need(!anyDuplicated(rownames(x)) && !anyDuplicated(colnames(x)) && all(is.finite(x)),'BULK_MATRIX_SCHEMA')
 if(logtpm) {need(all(x>=0),'NEGATIVE_TPM'); x <- log2(x+1)}
 mu <- rowMeans(x); sdv <- apply(x,1,stats::sd); z <- sweep(x,1,mu,'-'); good <- is.finite(sdv)&sdv>0
 z[good,] <- z[good,,drop=FALSE]/sdv[good]; z[!good,] <- 0; z
}
Z <- list(GSE216907=prepare_z(G216,TRUE),GSE45885=prepare_z(G458,FALSE))
archive_scores <- list(); meta <- list()
for(ds in names(Z)) {
 b5 <- zip_table(Z5,paste0('A5_',ds,'_normal_only_scores_wide.tsv'))
 b7 <- zip_table(Z7,paste0('A7_',ds,'_normal_only_maturation_scores_wide.tsv'))
 ids <- colnames(Z[[ds]])
 need(!anyDuplicated(b5$sample_id) && !anyDuplicated(b7$sample_id) && setequal(ids,b5$sample_id) && setequal(ids,b7$sample_id),'ARCHIVED_BULK_SAMPLE_IDS')
 b5 <- b5[match(ids,b5$sample_id),,drop=FALSE]; b7 <- b7[match(ids,b7$sample_id),,drop=FALSE]
 need(max(abs(b5$germ_cell-b7$broad_normal_only_germ_cell))<1e-10,'ARCHIVED_A5_A7_GERM_SCORE_PARITY')
 if(ds=='GSE216907') need(all(b5$disease_group_curated==b7$disease_group_curated),'ARCHIVED_DISEASE_LABELS') else need(all(b5$histology_group_curated==b7$histology_group_curated) && all(b5$spermatogenic_failure_severity==b7$spermatogenic_failure_severity),'ARCHIVED_HISTOLOGY_LABELS')
 archive_scores[[ds]] <- t(as.matrix(cbind(b5[,A5,drop=FALSE],b7[,A7,drop=FALSE])))
 colnames(archive_scores[[ds]]) <- ids; meta[[ds]] <- b5
}
score <- function(a,z) {
 mat <- matrix(NA_real_,nrow=length(PROGRAMMES),ncol=ncol(z),dimnames=list(PROGRAMMES,colnames(z)))
 coverage <- setNames(integer(length(PROGRAMMES)),PROGRAMMES)
 for(t in PROGRAMMES) {
  g <- intersect(a[[t]]$genes,rownames(z)); coverage[t] <- length(g)
  if(a[[t]]$status=='PASS' && length(g)>=5L) mat[t,] <- colMeans(z[g,,drop=FALSE])
 }
 list(scores=mat,coverage=coverage)
}
scenarios <- list(baseline=rep(TRUE,nrow(q)),mt_lt_10=q$mitochondrial_percent<10,
 mt_lt_20=q$mitochondrial_percent<20,mt_lt_40=q$mitochondrial_percent<40,
 primary_singlet=q$primary_call=='singlet',primary_singlet_mt_lt_20=q$primary_call=='singlet' & q$mitochondrial_percent<20,
 alternative_singlet=q$alternative_call=='singlet',alternative_singlet_mt_lt_20=q$alternative_call=='singlet' & q$mitochondrial_percent<20)
need(all(vapply(scenarios,sum,integer(1))==c(16688L,15467L,16515L,16672L,15533L,15361L,15576L,15404L)),'SCENARIO_RETENTION')
need(dir.create(OUT,recursive=FALSE,showWarnings=FALSE),'CREATE_OUTPUT')
# Replay baseline before running any altered-reference analysis.
base <- derive(scenarios$baseline)
replay <- do.call(rbind,lapply(PROGRAMMES,function(t) data.frame(family=if(t %in% A5)'A5' else 'A7',programme=t,
 n_rederived=length(base[[t]]$genes),shared_genes=length(intersect(base[[t]]$genes,orig[[t]])),
 membership_equal=setequal(base[[t]]$genes,orig[[t]]),rank_order_equal=identical(base[[t]]$genes,orig[[t]]),status=base[[t]]$status)))
write_tsv(replay,'P145_QC3_A_Baseline_Signature_Replay.tsv')
print(replay,row.names=FALSE)
need(all(replay$membership_equal & replay$status=='PASS'),'BASELINE_SIGNATURE_MEMBERSHIP_MISMATCH')
base_scores <- lapply(Z,function(z)score(base,z)); replay_scores <- do.call(rbind,lapply(names(Z),function(ds)do.call(rbind,lapply(PROGRAMMES,function(t){
 x <- base_scores[[ds]]$scores[t,]; y <- archive_scores[[ds]][t,]
 data.frame(dataset=ds,programme=t,n=length(x),max_abs_difference=max(abs(x-y)),all_finite=all(is.finite(x)&is.finite(y)))
}))))
write_tsv(replay_scores,'P145_QC3_A_Baseline_Projection_Replay.tsv')
need(all(replay_scores$all_finite & replay_scores$max_abs_difference<=1e-10),'BASELINE_SCORE_MISMATCH')
cat('BASELINE_SIGNATURE_MEMBERSHIP=11/11_PASS\nBASELINE_RANK_ORDER_EQUAL=',sum(replay$rank_order_equal),'/11\nBASELINE_SCORE_REPLAY=22/22_PASS\n',sep='')
# Rank-only changes are recorded, not concealed; membership and numeric score
# equality are mandatory. The rank order itself is not used for projection.
safe_cor <- function(x,y,method='pearson') if(length(x)>1L && all(is.finite(x)) && all(is.finite(y)) && stats::sd(x)>0 && stats::sd(y)>0) unname(cor(x,y,method=method)) else NA_real_
coef_term <- function(y,x,g) {
 if(!all(is.finite(c(y,x,g)))) return(c(beta=NA_real_,se=NA_real_,p=NA_real_))
 f <- lm(y~x+g); co <- summary(f)$coefficients
 if(!'x' %in% rownames(co) || f$rank<3L) return(c(beta=NA_real_,se=NA_real_,p=NA_real_))
 c(beta=co['x','Estimate'],se=co['x','Std. Error'],p=co['x','Pr(>|t|)'])
}
sigrows <- list(); gene_rows <- list(); projrows <- list(); sample_rows <- list(); statrows <- list(); overlaps <- list(); support_rows <- list()
for(sc in names(scenarios)) {
 keep <- scenarios[[sc]]; a <- if(sc=='baseline') base else derive(keep)
 for(t in PROGRAMMES) {
  x <- a[[t]]; g <- x$genes; old <- orig[[t]]; shared <- intersect(old,g); fam <- if(t %in% A5)'A5' else 'A7'
  sigrows[[length(sigrows)+1L]] <- data.frame(scenario=sc,family=fam,programme=t,retained_reference_cells=sum(keep),status=x$status,
   eligible_donor_count=length(x$donors),eligible_donors=paste(x$donors,collapse='|'),eligible_genes=length(x$eligible),selected_genes=length(g),
   shared_with_frozen=length(shared),frozen_genes_still_eligible=sum(old %in% x$eligible),jaccard=length(shared)/length(union(old,g)),
   shared_gene_rank_spearman=safe_cor(match(shared,old),match(shared,g),'spearman'))
  if(length(g)) gene_rows[[length(gene_rows)+1L]] <- data.frame(scenario=sc,family=fam,programme=t,rank=seq_along(g),gene=g,frozen_rank=match(g,old),selection_status=x$status)
  for(d in DONORS) {
   di <- keep & q$sample_id==d
   n <- if(fam=='A5')sum(di & q$major_compartment==t) else sum(di & q$major_compartment=='germ_cell' & q$refined_cell_type==t)
   other <- if(fam=='A7')sum(di & q$major_compartment=='germ_cell' & q$refined_cell_type!=t) else NA_integer_
   support_rows[[length(support_rows)+1L]] <- data.frame(scenario=sc,family=fam,programme=t,donor=d,target_cells=n,other_germ_cells=other,donor_used=d %in% x$donors)
  }
 }
 for(fam in c('A5','A7')) {
  pp <- if(fam=='A5') A5 else A7; gg <- unlist(lapply(a[pp],`[[`,'genes'),use.names=FALSE)
  overlaps[[length(overlaps)+1L]] <- data.frame(scenario=sc,family=fam,entries=length(gg),unique_genes=length(unique(gg)),shared_gene_count=sum(table(gg)>1L))
 }
 for(ds in names(Z)) {
  s <- if(sc=='baseline')base_scores[[ds]] else score(a,Z[[ds]])
  md <- meta[[ds]]; origscore <- archive_scores[[ds]]
  for(t in PROGRAMMES) {
   x <- s$scores[t,]; y <- origscore[t,]; fam <- if(t %in% A5)'A5' else 'A7'; valid <- all(is.finite(x))
   projrows[[length(projrows)+1L]] <- data.frame(scenario=sc,dataset=ds,family=fam,programme=t,selection_status=a[[t]]$status,matched_genes=unname(s$coverage[t]),baseline_matched_genes=unname(base_scores[[ds]]$coverage[t]),
    pearson_vs_frozen=safe_cor(x,y),spearman_vs_frozen=safe_cor(x,y,'spearman'),rmse_vs_frozen=if(valid)sqrt(mean((x-y)^2)) else NA_real_,max_abs_delta=if(valid)max(abs(x-y)) else NA_real_)
   sample_rows[[length(sample_rows)+1L]] <- data.frame(scenario=sc,dataset=ds,family=fam,programme=t,sample_id=md$sample_id,score=as.numeric(x),frozen_score=as.numeric(y))
   if(ds=='GSE216907') {
    noa <- md$disease_group_curated=='non_obstructive_azoospermia'; need(sum(noa)==8L && sum(!noa)==6L && all(md$disease_group_curated %in% c('non_obstructive_azoospermia','obstructive_azoospermia','varicocele','commercial_normal_testis')),'G216_GROUPS')
    delta <- if(valid)mean(x[noa])-mean(x[!noa]) else NA_real_
    wp <- if(valid) suppressWarnings(wilcox.test(x[noa],x[!noa],exact=FALSE,correct=TRUE)$p.value) else NA_real_
    adj <- if(fam=='A7' && valid)coef_term(x,as.integer(noa),s$scores['germ_cell',]) else c(beta=NA_real_,se=NA_real_,p=NA_real_)
    statrows[[length(statrows)+1L]] <- data.frame(scenario=sc,dataset=ds,family=fam,programme=t,subset='NOA8_comparator6',n=length(x),effect_type='mean_difference_NOA_minus_comparator',effect=delta,raw_p=wp,adjusted_beta=adj['beta'],adjusted_se=adj['se'],adjusted_p=adj['p'],separation=if(valid)(max(x[noa])<min(x[!noa]) || min(x[noa])>max(x[!noa])) else NA)
   } else {
    hist <- md$histology_group_curated; sev <- md$spermatogenic_failure_severity
    sets <- list(full_31=rep(TRUE,length(x)),exclude_SCOS_24=hist!='NOA_Sertoli_cell_only_syndrome',arrest_only_20=hist %in% c('NOA_postmeiotic_arrest','NOA_meiotic_arrest','NOA_premeiotic_arrest'))
    need(all(vapply(sets,sum,integer(1))==c(31L,24L,20L)),'G458_SUBSETS')
    for(sub in names(sets)) {
     if(fam=='A5' && sub=='arrest_only_20') next # preserve original A5 subsets
     k <- sets[[sub]]; rho <- safe_cor(x[k],sev[k],'spearman')
     p <- if(is.finite(rho))suppressWarnings(cor.test(x[k],sev[k],method='spearman',exact=FALSE)$p.value) else NA_real_
     adj <- if(fam=='A7' && valid)coef_term(x[k],sev[k],s$scores['germ_cell',k]) else c(beta=NA_real_,se=NA_real_,p=NA_real_)
     statrows[[length(statrows)+1L]] <- data.frame(scenario=sc,dataset=ds,family=fam,programme=t,subset=sub,n=sum(k),effect_type='Spearman_rho',effect=rho,raw_p=p,adjusted_beta=adj['beta'],adjusted_se=adj['se'],adjusted_p=adj['p'],separation=NA)
    }
   }
  }
 }
 cat('SCENARIO=',sc,' RETAINED=',sum(keep),' PROGRAMMES_PASS=',sum(vapply(a,function(x)x$status=='PASS',logical(1))),'/11\n',sep='')
 if(sc!='baseline') rm(a)
 invisible(gc())
}
sig <- do.call(rbind,sigrows); proj <- do.call(rbind,projrows); stats <- do.call(rbind,statrows)
stats$BH_within_family_subset <- NA_real_; stats$adjusted_BH_within_family_subset <- NA_real_
for(k in unique(paste(stats$scenario,stats$dataset,stats$family,stats$subset,sep='|'))) {
 i <- which(paste(stats$scenario,stats$dataset,stats$family,stats$subset,sep='|')==k)
 stats$BH_within_family_subset[i] <- p.adjust(stats$raw_p[i],method='BH',n=length(i))
 stats$adjusted_BH_within_family_subset[i] <- p.adjust(stats$adjusted_p[i],method='BH',n=length(i))
}
need(nrow(sig)==88L && nrow(proj)==176L && nrow(stats)==312L,'OUTPUT_CENSUS')
write_tsv(sig,'P145_QC3_A_Signature_Robustness.tsv')
write_tsv(do.call(rbind,gene_rows),'P145_QC3_A_Sensitivity_Signatures.tsv')
write_tsv(proj,'P145_QC3_A_Projection_Robustness.tsv')
write_tsv(do.call(rbind,sample_rows),'P145_QC3_A_Bulk_Sample_Scores.tsv')
write_tsv(stats,'P145_QC3_A_Statistical_Sensitivity.tsv')
write_tsv(do.call(rbind,support_rows),'P145_QC3_A_Donor_Programme_Support.tsv')
write_tsv(do.call(rbind,overlaps),'P145_QC3_A_Within_Family_Overlap.tsv')
writeLines(capture.output(sessionInfo()),file.path(OUT,'P145_QC3_A_Session_Info.txt'))
cat('\n=== PRINCIPAL COMBINED QC SIGNATURE ROBUSTNESS ===\n'); print(sig[sig$scenario=='primary_singlet_mt_lt_20',c('family','programme','status','eligible_donor_count','selected_genes','shared_with_frozen','jaccard')],row.names=FALSE)
cat('\n=== PRINCIPAL COMBINED QC BULK PROJECTION ROBUSTNESS ===\n'); print(proj[proj$scenario=='primary_singlet_mt_lt_20',c('dataset','programme','matched_genes','pearson_vs_frozen','spearman_vs_frozen','rmse_vs_frozen')],row.names=FALSE)
status <- 'PASS_P145_QC3_A_BASELINE_REPLAY_AND_SIGNATURE_SENSITIVITY'
inputs <- c(EXPECTED,qc1hash,qc2hash); files <- sort(list.files(OUT,full.names=TRUE))
receipt <- c(paste0('FINAL_STATUS=',status),'BASELINE_SIGNATURE_MEMBERSHIP=11/11_PASS',paste0('BASELINE_RANK_ORDER_EQUAL=',sum(replay$rank_order_equal),'/11'),
 'BASELINE_SCORE_REPLAY=22/22_PASS','ADULT_NORMAL_ELEMENTWISE_COUNT_PARITY=PASS','SCENARIOS=8',paste0('PROGRAMME_OBSERVATIONS=',nrow(sig)),
 paste0('PROGRAMMES_WITH_SUPPORT_OR_SELECTION_HOLD=',sum(sig$status!='PASS')),'GENE_MAPPING=ORIGINAL_EXACT_IDENTIFIERS_ONLY',
 'STATISTICS=ORIGINAL_METHOD_SENSITIVITY_NOT_FINAL_R2_INFERENCE','ADJUSTMENT=SCENARIO_SPECIFIC_A5_GERM_CELL_SCORE','NO_CELL_LEVEL_EXPORT',
 'SOURCE_OBJECTS_MODIFIED=0','APPROVED_ALIASES=0','FROZEN_SUBMISSION_FILES_MODIFIED=0',
 vapply(names(inputs),function(p)paste('INPUT_SHA256',p,inputs[[p]],sep='\t'),character(1)),
 vapply(files,function(p)paste('OUTPUT_SHA256',basename(p),hash(p),sep='\t'),character(1)))
writeLines(receipt,file.path(OUT,'P145_QC3_A_Receipt.txt'))
cat('OUTPUT_DIR=',OUT,'\nFINAL_STATUS=',status,'\n',sep='')
