#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(jsonlite)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
out <- file.path(root, "results", "arterial-projection-negative-controls")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(260803)

module_table <- fread(file.path(root,"gene-modules","modules-v1.0.0.csv"),encoding="UTF-8")
modules <- setNames(strsplit(module_table$genes_pipe,"\\|"),module_table$machine_id)
disc_counts <- readRDS(file.path(root,"data","processed","GSE159677-strict-endothelial-pseudobulk.rds"))
ext_list <- readRDS(file.path(root,"data","processed","GSE155512-strict-endothelial-pseudobulk-list.rds"))
coverage <- fread(file.path(root,"results","GSE155512-arterial-projection","donor-coverage.csv"))
eligible <- coverage[qc_marker_strict_cells>=30,donor_id]
ext_list <- ext_list[eligible]
common <- Reduce(intersect,c(list(rownames(disc_counts)),lapply(ext_list,names)))
disc_counts <- disc_counts[common,,drop=FALSE]
ext_mat <- do.call(cbind,lapply(ext_list,function(x)x[common]));rownames(ext_mat)<-common

logcpm <- function(x){lib<-Matrix::colSums(x);log1p(t(t(x)/lib)*1e6)}
disc_log <- logcpm(disc_counts);ext_log <- logcpm(ext_mat)
mean_expr <- Matrix::rowMeans(disc_log)
# Restrict null genes to detectably expressed genes and exclude all frozen module members.
frozen_genes <- unique(unlist(modules)); universe <- names(mean_expr)[mean_expr>0.05 & !names(mean_expr)%in%frozen_genes]
quant <- unique(quantile(mean_expr[universe],probs=seq(0,1,0.1),na.rm=TRUE)); bins <- cut(mean_expr[universe],breaks=quant,include.lowest=TRUE,labels=FALSE)
bin_map <- split(universe,bins)

score_library <- function(module_list){
  ds <- sapply(module_list,function(g) Matrix::colMeans(disc_log[intersect(g,rownames(disc_log)),,drop=FALSE]))
  es <- sapply(module_list,function(g) Matrix::colMeans(ext_log[intersect(g,rownames(ext_log)),,drop=FALSE]))
  colnames(ds)<-names(module_list);colnames(es)<-names(module_list)
  list(discovery=ds,external=es)
}

projection_delta <- function(scored,regions){
  ds<-scored$discovery;es<-scored$external
  z<-apply(ds,2,function(x)as.numeric(scale(x)))
  core<-colMeans(z[regions=="calcified_core",,drop=FALSE]);adj<-colMeans(z[regions=="proximal_adjacent",,drop=FALSE])
  sapply(seq_len(nrow(es)),function(i){x<-rank(es[i,]);cor(x,rank(core))-cor(x,rank(adj))})
}

regions <- sub(".*__","",colnames(disc_counts))
observed <- projection_delta(score_library(modules),regions)

sample_matched_module <- function(genes){
  present<-intersect(genes,names(mean_expr)); target_bins<-cut(mean_expr[present],breaks=quant,include.lowest=TRUE,labels=FALSE)
  chosen<-character()
  for(b in target_bins){pool<-bin_map[[as.character(b)]];available<-setdiff(pool,chosen);if(!length(available))available<-pool;chosen<-c(chosen,sample(available,1))}
  chosen
}

iterations <- 500L
null_rows <- vector("list",iterations)
for(i in seq_len(iterations)){
  random_modules<-lapply(modules,sample_matched_module);names(random_modules)<-names(modules)
  delta<-projection_delta(score_library(random_modules),regions)
  stopifnot(length(delta) == ncol(ext_log))
  null_rows[[i]]<-data.table(iteration=i,donor_id=colnames(ext_log),delta=as.numeric(delta),mean_delta=mean(delta),all_positive=all(delta>0))
}
null<-rbindlist(null_rows)
stopifnot(length(observed) == ncol(ext_log))
observed_table<-data.table(donor_id=colnames(ext_log),observed_delta=as.numeric(observed))
observed_mean<-mean(observed)
summary<-data.table(
  iterations=iterations,eligible_donors=length(eligible),observed_mean_delta=observed_mean,
  empirical_p_mean_greater=(1+sum(unique(null[,.(iteration,mean_delta)])$mean_delta>=observed_mean))/(iterations+1),
  null_mean=mean(unique(null[,.(iteration,mean_delta)])$mean_delta),null_sd=sd(unique(null[,.(iteration,mean_delta)])$mean_delta),
  observed_all_positive=all(observed>0),null_all_positive_fraction=mean(unique(null[,.(iteration,all_positive)])$all_positive)
)

# Exact paired-label permutations in discovery: swap core/adjacent within each of three donors.
orig_ids<-colnames(disc_counts);donors<-sub("__.*","",orig_ids);swap_patterns<-expand.grid(rep(list(c(FALSE,TRUE)),length(unique(donors))))
perm<-rbindlist(lapply(seq_len(nrow(swap_patterns)),function(i){r<-regions;for(j in seq_along(unique(donors))){if(as.logical(swap_patterns[i,j])){idx<-which(donors==unique(donors)[j]);r[idx]<-rev(r[idx])}};d<-projection_delta(score_library(modules),r);stopifnot(length(d)==ncol(ext_log));data.table(permutation=i,donor_id=colnames(ext_log),delta=as.numeric(d),mean_delta=mean(d),observed_labeling=i==1)}))

fwrite(observed_table,file.path(out,"observed-projection.csv"));fwrite(null,file.path(out,"expression-matched-null.csv.gz"));fwrite(summary,file.path(out,"negative-control-summary.csv"));fwrite(perm,file.path(out,"paired-label-permutations.csv"))
write_json(list(status="complete",iterations=iterations,seed=260803,eligible_donors=eligible,
  null_design="Each frozen module replaced by a same-size random set matched gene-by-gene on discovery pseudobulk mean-expression decile; frozen genes excluded from null universe.",
  paired_permutations=8,claim_boundary="Negative-control calibration of multivariate portability only."),file.path(out,"audit.json"),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,"session-info.txt"))
