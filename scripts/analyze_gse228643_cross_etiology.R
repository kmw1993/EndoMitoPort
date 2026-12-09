#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(jsonlite)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
archive <- file.path(root, "data", "raw", "GSE228643", "GSE228643_RAW.tar")
processed <- file.path(root, "data", "processed")
out <- file.path(root, "results", "GSE228643-cross-etiology")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

module_table <- fread(file.path(root, "gene-modules", "modules-v1.0.0.csv"), encoding = "UTF-8")
modules <- setNames(strsplit(module_table$genes_pipe, "\\|"), module_table$machine_id)
module_names <- setNames(module_table$natural_name, module_table$machine_id)
markers <- list(
  positive=c("PECAM1","VWF","CDH5","KDR","EMCN","ENG","ESAM","PLVAP","RAMP2","EPAS1"),
  anchor=c("PECAM1","CDH5","CLDN5","ESAM","KDR","EMCN","ENG"),
  leukocyte=c("PTPRC","LST1","TYROBP","FCER1G","AIF1"),
  fibroblast=c("COL1A1","COL1A2","DCN","LUM","COL3A1"),
  mural=c("ACTA2","TAGLN","MYL9","RGS5","CSPG4"),
  epithelial=c("EPCAM","KRT8","KRT18","KRT19","KRT7")
)

detected <- function(x,g){g<-intersect(g,rownames(x)); if(!length(g)) return(rep(0L,ncol(x))); Matrix::colSums(x[g,,drop=FALSE]>0)}
strict_gate <- function(x){nf<-Matrix::colSums(x>0); nc<-Matrix::colSums(x); mt<-grep("^MT-",rownames(x)); pm<-if(length(mt)) Matrix::colSums(x[mt,,drop=FALSE])/nc*100 else rep(0,ncol(x));
  keep<-nf>=200&nf<=7500&nc<=50000&pm<=30&detected(x,markers$positive)>=2&detected(x,markers$anchor)>=1&detected(x,markers$leukocyte)<=1&detected(x,markers$fibroblast)<=1&detected(x,markers$mural)<=1&detected(x,markers$epithelial)<=1;
  list(keep=keep,nfeature=nf,ncount=nc,percent_mito=pm)}
score_pb <- function(v,id){lib<-sum(v); z<-log1p(v/lib*1e6); rbindlist(lapply(names(modules),function(m){g<-intersect(modules[[m]],names(z)); data.table(donor_id=id,module_id=m,module_name=unname(module_names[[m]]),score_log_cpm_mean=mean(z[g]),genes_present=length(g),detection_fraction=mean(v[g]>0),library_size=lib)}))}

members <- utils::untar(archive,list=TRUE); matrix_members<-members[grepl("matrix[.]mtx[.]gz$",members)]
temp<-tempfile("gse228643_");dir.create(temp);on.exit(unlink(temp,recursive=TRUE),add=TRUE);utils::untar(archive,exdir=temp)
scores<-list(); coverage<-list(); pb_list<-list()
for(mm in matrix_members){prefix<-sub("_matrix[.]mtx[.]gz$","",basename(mm)); donor<-sub("^GSM[0-9]+_","",prefix); dir_files<-list.files(temp,pattern=paste0("^",prefix,"_"),full.names=TRUE); work<-file.path(temp,prefix);dir.create(work)
  file.copy(dir_files[grepl("matrix",dir_files)],file.path(work,"matrix.mtx.gz"));file.copy(dir_files[grepl("features",dir_files)],file.path(work,"features.tsv.gz"));file.copy(dir_files[grepl("barcodes",dir_files)],file.path(work,"barcodes.tsv.gz"));
  x<-Read10X(work,gene.column=2);if(is.list(x))x<-x[["Gene Expression"]];gate<-strict_gate(x);sel<-x[,gate$keep,drop=FALSE];pb<-Matrix::rowSums(sel);names(pb)<-rownames(sel);pb_list[[donor]]<-pb;scores[[donor]]<-score_pb(pb,donor);coverage[[donor]]<-data.table(donor_id=donor,condition=ifelse(grepl("^PHPF",donor),"PHPF","control"),total_cells=ncol(x),strict_cells=ncol(sel),median_features=median(gate$nfeature[gate$keep]),median_mito=median(gate$percent_mito[gate$keep]));rm(x,sel,pb,gate);gc()}
scores<-rbindlist(scores);coverage<-rbindlist(coverage);fwrite(scores,file.path(out,"donor-module-scores.csv"));fwrite(coverage,file.path(out,"donor-coverage.csv"));saveRDS(pb_list,file.path(processed,"GSE228643-strict-endothelial-pseudobulk-list.rds"),compress=TRUE)

effect_one <- function(min_cells,label){x<-merge(scores,coverage[,.(donor_id,condition,strict_cells)],by="donor_id")[strict_cells>=min_cells]; result<-x[,{ca<-score_log_cpm_mean[condition=="PHPF"];co<-score_log_cpm_mean[condition=="control"]; if(length(ca)<2||length(co)<2)return(list(n_case=length(ca),n_control=length(co),mean_difference=NA_real_,hedges_g=NA_real_,wilcoxon_p=NA_real_));pool<-sqrt(((length(ca)-1)*var(ca)+(length(co)-1)*var(co))/(length(ca)+length(co)-2));d<-ifelse(is.finite(pool)&&pool>0,(mean(ca)-mean(co))/pool,NA_real_);j<-1-3/(4*(length(ca)+length(co))-9);list(n_case=length(ca),n_control=length(co),mean_difference=mean(ca)-mean(co),hedges_g=d*j,wilcoxon_p=wilcox.test(ca,co,exact=FALSE)$p.value)},by=.(module_id,module_name)];result[,analysis_set:=label];setcolorder(result,"analysis_set");result}
effects<-rbindlist(list(effect_one(30,"primary_minimum_30_cells"),effect_one(10,"sensitivity_minimum_10_cells")));effects[,fdr:=p.adjust(wilcoxon_p,"BH"),by=analysis_set]

disc<-fread(file.path(root,"results","strict-endothelial-module-scoring","GSE169471-strict-effects.csv"))[analysis_set=="primary_minimum_50_cells",.(module_id,discovery_effect=mean_difference,discovery_g=hedges_g)]
rep<-fread(file.path(root,"results","GSE210248-replication","replication-effects.csv"))[cell_set=="primary_author_and_strict"&analysis_set=="all_donors_minimum_10",.(module_id,replication_effect=mean_difference,replication_g=hedges_g)]
effects<-merge(merge(effects,disc,by="module_id"),rep,by="module_id");effects[,concordant_discovery:=sign(mean_difference)==sign(discovery_effect)];effects[,concordant_replication:=sign(mean_difference)==sign(replication_effect)];effects[,three_way_same_direction:=sign(mean_difference)==sign(discovery_effect)&sign(mean_difference)==sign(replication_effect)]
fwrite(effects,file.path(out,"cross-etiology-effects.csv"))
summary<-effects[,.(modules_tested=sum(is.finite(mean_difference)),concordance_discovery=mean(concordant_discovery,na.rm=TRUE),concordance_replication=mean(concordant_replication,na.rm=TRUE),three_way_same_direction=sum(three_way_same_direction,na.rm=TRUE),spearman_discovery=cor(mean_difference,discovery_effect,use="complete.obs",method="spearman"),spearman_replication=cor(mean_difference,replication_effect,use="complete.obs",method="spearman")),by=analysis_set];fwrite(summary,file.path(out,"cross-etiology-summary.csv"))
write_json(list(status="complete",donors=nrow(coverage),strict_cells=as.list(setNames(coverage$strict_cells,coverage$donor_id)),freeze="protocol/GSE228643-cross-etiology-freeze.json",claim_boundary="Cross-etiology transcriptomic consistency only"),file.path(out,"analysis-audit.json"),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,"session-info.txt"))
