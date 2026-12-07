
options(stringsAsFactors=FALSE,mc.cores=1)
  # Use the active R library paths.
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==4L)
REF <- a[1]; S5 <- a[2]; S7 <- a[3]; OUT <- a[4]
need <- function(ok,msg) if(!isTRUE(ok)) stop(paste0('STOP_',msg),call.=FALSE)
need(requireNamespace('SeuratObject',quietly=TRUE) && requireNamespace('Matrix',quietly=TRUE),'PACKAGES')
need(as.character(packageVersion('SeuratObject'))=='5.4.0' && as.character(packageVersion('Matrix'))=='1.6.5','PACKAGE_VERSION')
A5 <- c('germ_cell','somatic_stromal','somatic_Sertoli','immune_myeloid','vascular_endothelial')
A7 <- c('elongating_late_spermatid','round_elongating_spermatid','spermatid_flagellar_germ_cell','meiotic_postmeiotic_transition_germ_cell','spermatogonia_early_germ_cell','meiotic_spermatocyte')
DONORS <- c('GSM4504182','GSM4504191','GSM4504192','GSM4504193')
read_tsv <- function(p) read.delim(p,check.names=FALSE,quote='',comment.char='',stringsAsFactors=FALSE)
write_tsv <- function(x,n) write.table(x,file.path(OUT,n),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
s5 <- read_tsv(S5); s7 <- read_tsv(S7)
ss <- setNames(lapply(c(A5,A7),function(p) {
  x <- if(p %in% A5) s5 else s7
  x <- x[x$signature==p,,drop=FALSE]; x <- x[order(x$rank),,drop=FALSE]
  need(nrow(x)==100L && all(x$rank==seq_len(100L)) && !anyDuplicated(x$gene),'SIGNATURE_SCHEMA')
  as.character(x$gene)
}),c(A5,A7))
obj <- readRDS(REF)
md <- obj@meta.data
cts <- SeuratObject::GetAssayData(obj,assay='RNA',layer='counts')
need(inherits(cts,'dgCMatrix') && identical(as.integer(dim(cts)),c(44453L,50685L)),'REFERENCE_COUNTS')
need(identical(rownames(md),colnames(cts)) && !anyDuplicated(rownames(cts)) && !anyDuplicated(colnames(cts)),'REFERENCE_IDENTITIES')
need(all(c('sample_id','disease_group_curated','major_compartment','refined_cell_type') %in% names(md)),'METADATA_COLUMNS')
for(k in c('sample_id','disease_group_curated','major_compartment','refined_cell_type')) {
 md[[k]] <- as.character(md[[k]])
 need(!anyNA(md[[k]]) && all(nzchar(md[[k]])),paste0('MISSING_METADATA_',k))
}
major <- sort(unique(md$major_compartment)); refined <- sort(unique(md$refined_cell_type))
need(length(major)==10L && length(refined)==29L && length(unique(md$sample_id))==11L,'REFERENCE_LABEL_CENSUS')
# Exact captured-cell counts for the original full-reference composition plots.
tab <- as.data.frame(table(sample_id=factor(md$sample_id,levels=sort(unique(md$sample_id))),major_compartment=factor(md$major_compartment,levels=major)),stringsAsFactors=FALSE)
bygroup <- unique(md[,c('sample_id','disease_group_curated')]); need(nrow(bygroup)==11L,'SAMPLE_GROUP_PARITY')
tab$disease_group <- bygroup$disease_group_curated[match(tab$sample_id,bygroup$sample_id)]
names(tab)[names(tab)=='Freq'] <- 'cells'
tab$sample_total <- ave(tab$cells,tab$sample_id,FUN=sum)
tab$captured_cell_pct <- 100*tab$cells/tab$sample_total
need(nrow(tab)==110L && sum(tab$cells)==50685L,'COMPOSITION_CENSUS')
write_tsv(tab,'P148_B_Full_Reference_Compartment_Counts.tsv')
normal <- which(md$disease_group_curated=='adult_normal_spermatogenesis')
need(length(normal)==16688L && identical(as.integer(table(factor(md$sample_id[normal],levels=DONORS))),c(6447L,3217L,3476L,3548L)),'ADULT_NORMAL_DONOR_CENSUS')
need(all(md$sample_id[normal] %in% DONORS),'ADULT_NORMAL_IDENTITY')
lib <- Matrix::colSums(cts[,normal,drop=FALSE])
need(all(is.finite(lib) & lib>0),'LIBRARY_TOTALS')
features <- unique(unlist(ss,use.names=FALSE)); need(length(features)==1074L && all(features %in% rownames(cts)),'FROZEN_FEATURE_NAMESPACE')
sub <- cts[features,normal,drop=FALSE]; q <- md[normal,,drop=FALSE]
rm(cts,obj,md); invisible(gc())
# Descriptive in-reference analogue of bulk score: normalize by total RNA counts,
# log1p, sample-SD gene-wise standardize across ALL adult-normal cells, mean
# across 100 exact source features; constant genes contribute zero.
all_d <- list(); all_g <- list(); all_p <- list(); ix <- 0L; jx <- 0L
for(p in names(ss)) {
 x <- as.matrix(sub[ss[[p]],,drop=FALSE]); need(all(is.finite(x) & x>=0),'COUNT_VALUES')
 x <- log1p(sweep(x,2,lib,'/')*10000)
 centered <- sweep(x,1,rowMeans(x),'-')
 sdv <- sqrt(rowSums(centered^2)/(ncol(centered)-1L))
 varies <- apply(x,1,function(v) any(v!=v[1]))
 nz <- varies & sdv>0 & is.finite(sdv)
 if(any(nz)) centered[nz,] <- sweep(centered[nz,,drop=FALSE],1,sdv[nz],'/')
 centered[!nz,] <- 0
 scores <- colMeans(centered); need(length(scores)==16688L && all(is.finite(scores)) && abs(mean(scores))<1e-10,'SCORE_FINITE_CENTERED')
 family <- if(p %in% A5) 'A5' else 'A7'
 all_p[[p]] <- data.frame(family=family,programme=p,features=100L,constant_features=sum(!nz),min_score=min(scores),max_score=max(scores),mean_score=mean(scores))
 for(level in c('major_compartment','refined_cell_type')) {
  labs <- if(level=='major_compartment') major else refined
  for(l in labs) {
   means <- rep(NA_real_,length(DONORS)); nn <- integer(length(DONORS)); cell_sum <- 0
   for(k in seq_along(DONORS)) {
    ids <- which(q[[level]]==l & q$sample_id==DONORS[k]); nn[k] <- length(ids)
    if(nn[k]>0L) {means[k] <- mean(scores[ids]); cell_sum <- cell_sum+sum(scores[ids])}
    ix <- ix+1L; all_d[[ix]] <- data.frame(family=family,programme=p,annotation_level=level,cell_type=l,donor=DONORS[k],cells=nn[k],mean_score=means[k])
   }
   ok <- nn>0L; nt <- sum(nn)
   jx <- jx+1L; all_g[[jx]] <- data.frame(family=family,programme=p,annotation_level=level,cell_type=l,total_cells=nt,represented_donors=sum(ok),minimum_cells_per_represented_donor=if(nt>0L) min(nn[ok]) else NA_integer_,maximum_cells_per_represented_donor=if(nt>0L) max(nn[ok]) else NA_integer_,donor_equal_mean=if(nt>0L) mean(means[ok]) else NA_real_,cell_weighted_mean=if(nt>0L) cell_sum/nt else NA_real_,min_donor_mean=if(nt>0L) min(means[ok]) else NA_real_,max_donor_mean=if(nt>0L) max(means[ok]) else NA_real_)
  }
 }
 cat('PROGRAMME=',p,' FEATURES=100 CONSTANT=',sum(!nz),'\n',sep='')
 rm(x,centered,sdv,scores); invisible(gc())
}
d <- do.call(rbind,all_d); g <- do.call(rbind,all_g); pp <- do.call(rbind,all_p)
need(nrow(d)==1716L && nrow(g)==429L && nrow(pp)==11L,'OUTPUT_CENSUS')
need(all(aggregate(total_cells~programme+annotation_level,g,sum)$total_cells==16688L),'GROUP_CELL_RECONCILIATION')
write_tsv(d,'P148_B_Donor_CellType_Scores.tsv'); write_tsv(g,'P148_B_CellType_Specificity.tsv'); write_tsv(pp,'P148_B_Programme_Score_QC.tsv')
writeLines(capture.output(sessionInfo()),file.path(OUT,'P148_B_R_Session.txt'))
cat('FINAL_R_STATUS=PASS_P148_B_REFERENCE_SPECIFICITY\n')
