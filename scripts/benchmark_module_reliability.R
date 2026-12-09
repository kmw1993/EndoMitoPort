#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(Matrix);library(data.table);library(jsonlite)})
script_arg<-commandArgs()[grep("--file=",commandArgs())];root<-normalizePath(file.path(dirname(sub("--file=","",script_arg)),".."),mustWork=TRUE)
out<-file.path(root,"results","module-reliability-benchmark");dir.create(out,recursive=TRUE,showWarnings=FALSE)
set.seed(260803)
mods_dt<-fread(file.path(root,"gene-modules","modules-v1.0.0.csv"),encoding="UTF-8")
modules<-setNames(strsplit(mods_dt$genes_pipe,"\\|"),mods_dt$machine_id); module_names<-setNames(mods_dt$natural_name,mods_dt$machine_id)
all_members<-unlist(modules,use.names=FALSE); shared_genes<-names(which(table(all_members)>1))

list_to_matrix<-function(x){genes<-Reduce(union,lapply(x,names));m<-matrix(0,nrow=length(genes),ncol=length(x),dimnames=list(genes,names(x)));for(i in seq_along(x))m[names(x[[i]]),i]<-x[[i]];as(m,"dgCMatrix")}
load_datasets<-function(){
  a<-readRDS(file.path(root,"data","processed","GSE159677-strict-endothelial-pseudobulk.rds"));am<-data.table(sample_id=colnames(a),donor_id=sub("__.*","",colnames(a)),condition=sub(".*__","",colnames(a)))
  b<-readRDS(file.path(root,"data","processed","GSE169471-strict-endothelial-pseudobulk.rds"));keep<-c("SC17","SC161","SC207","SC31","SC56","SC59","SC156");b<-b[,keep,drop=FALSE];bm<-data.table(sample_id=colnames(b),donor_id=colnames(b),condition=ifelse(colnames(b)%in%c("SC17","SC161","SC207"),"case","control"))
  c<-readRDS(file.path(root,"data","processed","GSE210248-primary_author_and_strict-pseudobulk.rds"));cm<-data.table(sample_id=colnames(c),donor_id=colnames(c),condition=ifelse(grepl("^PAH",colnames(c)),"case","control"))
  d<-list_to_matrix(readRDS(file.path(root,"data","processed","GSE228643-strict-endothelial-pseudobulk-list.rds")));dm<-data.table(sample_id=colnames(d),donor_id=colnames(d),condition=ifelse(grepl("^PHPF",colnames(d)),"case","control"))
  list(GSE159677=list(counts=a,meta=am,design="paired"),GSE169471=list(counts=b,meta=bm,design="unpaired"),GSE210248=list(counts=c,meta=cm,design="unpaired"),GSE228643=list(counts=d,meta=dm,design="unpaired"))
}

datasets<-load_datasets()
transform_counts<-function(counts){lib<-Matrix::colSums(counts);logcpm<-log1p(t(t(counts)/lib)*1e6); gene_z<-t(scale(t(as.matrix(logcpm))));gene_z[!is.finite(gene_z)]<-0; pct<-apply(logcpm,2,function(v)rank(v,ties.method="average")/length(v));rownames(pct)<-rownames(logcpm);list(mean_log_cpm=logcpm,mean_gene_z=gene_z,mean_expression_percentile=pct)}
score_sets<-function(transformed,module_list){rbindlist(lapply(names(transformed),function(method){mat<-transformed[[method]];rbindlist(lapply(names(module_list),function(id){g<-intersect(module_list[[id]],rownames(mat));data.table(method=method,sample_id=colnames(mat),module_id=id,module_name=unname(module_names[[id]]),score=as.numeric(Matrix::colMeans(mat[g,,drop=FALSE])),genes_used=length(g))}))}))}
contrast<-function(x,meta,design){z<-merge(x,meta,by="sample_id");if(design=="paired"){w<-dcast(z,donor_id+module_id+module_name+method~condition,value.var="score");w[,effect:=calcified_core-proximal_adjacent];return(w[,.(effect=mean(effect)),by=.(module_id,module_name,method)])};z[,.(effect=mean(score[condition=="case"])-mean(score[condition=="control"])),by=.(module_id,module_name,method)]}

all_scores<-list();all_effects<-list();transforms<-list()
for(id in names(datasets)){tr<-transform_counts(datasets[[id]]$counts);transforms[[id]]<-tr;s<-score_sets(tr,modules);s[,cohort_id:=id];e<-contrast(s,datasets[[id]]$meta,datasets[[id]]$design);e[,cohort_id:=id];all_scores[[id]]<-s;all_effects[[id]]<-e}
scores<-rbindlist(all_scores);effects<-rbindlist(all_effects);fwrite(scores,file.path(out,"module-scores-three-methods.csv.gz"));fwrite(effects,file.path(out,"module-effects-three-methods.csv"))

# Bootstrap donor-level contrasts from fixed module scores.
boot_rows<-list();B<-1000L
for(id in names(datasets)){
 s<-all_scores[[id]];meta<-datasets[[id]]$meta;design<-datasets[[id]]$design
 for(method_i in unique(s$method))for(module_i in unique(s$module_id)){
  x<-merge(s[method==method_i&module_id==module_i],meta,by="sample_id")
  vals<-numeric(B)
  if(design=="paired"){
   w<-dcast(x,donor_id~condition,value.var="score");dif<-w$calcified_core-w$proximal_adjacent
   for(i in seq_len(B))vals[i]<-mean(sample(dif,length(dif),replace=TRUE))
  } else {
   ca<-x[condition=="case",score];co<-x[condition=="control",score]
   for(i in seq_len(B))vals[i]<-mean(sample(ca,length(ca),replace=TRUE))-mean(sample(co,length(co),replace=TRUE))
  }
  obs<-effects[cohort_id==id&method==method_i&module_id==module_i,effect]
  boot_rows[[length(boot_rows)+1]]<-data.table(cohort_id=id,method=method_i,module_id=module_i,observed_effect=obs,bootstrap_median=median(vals),bootstrap_q025=quantile(vals,.025),bootstrap_q975=quantile(vals,.975),bootstrap_direction_stability=mean(sign(vals)==sign(obs)),bootstrap_crosses_zero=min(vals)<=0&max(vals)>=0)
 }
}
bootstrap<-rbindlist(boot_rows);fwrite(bootstrap,file.path(out,"donor-bootstrap-reliability.csv"))

# Gene jackknife and shared-gene deletion use the primary mean-log-CPM method.
jack_rows<-list();shared_rows<-list()
for(id in names(datasets)){
 mat<-transforms[[id]]$mean_log_cpm;meta<-datasets[[id]]$meta;design<-datasets[[id]]$design
 for(module_i in names(modules)){
  genes<-intersect(modules[[module_i]],rownames(mat));base_scores<-data.table(sample_id=colnames(mat),module_id=module_i,module_name=unname(module_names[[module_i]]),method="mean_log_cpm",score=as.numeric(Matrix::colMeans(mat[genes,,drop=FALSE])))
  base_effect<-contrast(base_scores,meta,design)$effect
  if(length(genes)>1)for(gene in genes){remain<-setdiff(genes,gene);s<-data.table(sample_id=colnames(mat),module_id=module_i,module_name=unname(module_names[[module_i]]),method="mean_log_cpm",score=as.numeric(Matrix::colMeans(mat[remain,,drop=FALSE])));eff<-contrast(s,meta,design)$effect;jack_rows[[length(jack_rows)+1]]<-data.table(cohort_id=id,module_id=module_i,removed_gene=gene,base_effect=base_effect,jackknife_effect=eff,effect_drift=eff-base_effect,direction_preserved=sign(eff)==sign(base_effect))}
  independent<-setdiff(genes,shared_genes)
  if(length(independent)>=5){s<-data.table(sample_id=colnames(mat),module_id=module_i,module_name=unname(module_names[[module_i]]),method="mean_log_cpm",score=as.numeric(Matrix::colMeans(mat[independent,,drop=FALSE])));eff<-contrast(s,meta,design)$effect;shared_rows[[length(shared_rows)+1]]<-data.table(cohort_id=id,module_id=module_i,base_genes=length(genes),independent_genes=length(independent),base_effect=base_effect,independent_effect=eff,effect_drift=eff-base_effect,direction_preserved=sign(eff)==sign(base_effect))}else shared_rows[[length(shared_rows)+1]]<-data.table(cohort_id=id,module_id=module_i,base_genes=length(genes),independent_genes=length(independent),base_effect=base_effect,independent_effect=NA_real_,effect_drift=NA_real_,direction_preserved=NA)
 }
}
jack<-rbindlist(jack_rows);shared<-rbindlist(shared_rows);fwrite(jack,file.path(out,"gene-jackknife-results.csv.gz"));fwrite(shared,file.path(out,"shared-gene-deletion-results.csv"))
jack_summary<-jack[,.(gene_jackknife_direction_stability=mean(direction_preserved),max_abs_effect_drift=max(abs(effect_drift)),median_abs_effect_drift=median(abs(effect_drift)),most_influential_gene=removed_gene[which.max(abs(effect_drift))],most_influential_drift=effect_drift[which.max(abs(effect_drift))]),by=.(cohort_id,module_id)]
method_summary<-effects[,.(methods_same_direction=uniqueN(sign(effect))==1,method_effect_range=max(effect)-min(effect),method_effect_sd=sd(effect)),by=.(cohort_id,module_id)]
boot_summary<-bootstrap[,.(bootstrap_direction_stability_min=min(bootstrap_direction_stability),bootstrap_direction_stability_primary=bootstrap_direction_stability[method=="mean_log_cpm"],bootstrap_primary_q025=bootstrap_q025[method=="mean_log_cpm"],bootstrap_primary_q975=bootstrap_q975[method=="mean_log_cpm"]),by=.(cohort_id,module_id)]
reliability<-Reduce(function(a,b)merge(a,b,by=c("cohort_id","module_id"),all=TRUE),list(jack_summary,method_summary,boot_summary,shared[,.(cohort_id,module_id,independent_genes,shared_gene_direction_preserved=direction_preserved,shared_gene_abs_drift=abs(effect_drift))]))
reliability[,technically_stable:=bootstrap_direction_stability_min>=.80&gene_jackknife_direction_stability>=.90&methods_same_direction]
reliability[,highly_stable:=technically_stable&!is.na(shared_gene_direction_preserved)&shared_gene_direction_preserved]
fwrite(reliability,file.path(out,"cohort-module-reliability.csv"))
module_summary<-reliability[,.(cohorts_evaluable=.N,cohorts_technically_stable=sum(technically_stable),cohorts_highly_stable=sum(highly_stable),median_bootstrap_stability=median(bootstrap_direction_stability_primary),minimum_bootstrap_stability=min(bootstrap_direction_stability_primary),minimum_jackknife_stability=min(gene_jackknife_direction_stability),all_methods_same_direction_cohorts=sum(methods_same_direction),shared_gene_direction_preserved_cohorts=sum(shared_gene_direction_preserved,na.rm=TRUE)),by=module_id]
module_summary<-merge(mods_dt[,.(module_id=machine_id,module_name=natural_name,gene_count)],module_summary,by="module_id");fwrite(module_summary,file.path(out,"module-reliability-summary.csv"))
write_json(list(status="complete",freeze="protocol/module-reliability-benchmark-freeze.json",cohorts=names(datasets),modules=length(modules),bootstrap_iterations=B,jackknife_rows=nrow(jack),shared_genes=shared_genes,interpretation="Technical stability only; not biological truth or cross-cohort portability."),file.path(out,"analysis-audit.json"),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,"session-info.txt"))
