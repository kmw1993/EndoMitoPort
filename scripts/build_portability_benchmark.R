#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(data.table);library(jsonlite)})
script_arg<-commandArgs()[grep("--file=",commandArgs())];root<-normalizePath(file.path(dirname(sub("--file=","",script_arg)),".."),mustWork=TRUE)
out<-file.path(root,"results","portability-benchmark");dir.create(out,recursive=TRUE,showWarnings=FALSE)

mod<-fread(file.path(root,"gene-modules","modules-v1.0.0.csv"),encoding="UTF-8")[,.(module_id=machine_id,module_name=natural_name,gene_count,scoring_role)]
disc<-fread(file.path(root,"results","strict-endothelial-module-scoring","GSE169471-strict-effects.csv"))[analysis_set=="primary_minimum_50_cells",.(module_id,pah_discovery_g=hedges_g,pah_discovery_diff=mean_difference)]
perm<-fread(file.path(root,"results","discovery-module-scoring","GSE169471-case-control-module-effects.csv"))[,.(module_id,pah_permissive_g=hedges_g)]
rep<-fread(file.path(root,"results","GSE210248-replication","replication-effects.csv"))[cell_set=="primary_author_and_strict"&analysis_set=="all_donors_minimum_10",.(module_id,pah_replication_g=hedges_g,pah_replication_diff=mean_difference,pah_replication_fdr=fdr)]
phpf<-fread(file.path(root,"results","GSE228643-cross-etiology","cross-etiology-effects.csv"))[analysis_set=="primary_minimum_30_cells",.(module_id,phpf_g=hedges_g,phpf_diff=mean_difference,phpf_fdr=fdr,three_way_same_direction)]
art<-fread(file.path(root,"results","strict-endothelial-module-scoring","GSE159677-strict-paired-effects.csv"))[,.(module_id,arterial_paired_diff=mean_difference,arterial_direction_consistency=direction_consistency)]
lomo<-fread(file.path(root,"results","GSE155512-arterial-projection","leave-one-module-out-projection.csv"))
lomo_impact<-lomo[,.(arterial_projection_delta_when_omitted=mean(delta_core_minus_adjacent),arterial_projection_nonpositive_when_omitted=any(delta_core_minus_adjacent<=0)),by=.(module_id=omitted_module)]

x<-Reduce(function(a,b)merge(a,b,by="module_id",all=TRUE),list(mod,disc,perm,rep,phpf,art,lomo_impact))
x[,gate_sensitivity_abs_g_change:=abs(pah_discovery_g-pah_permissive_g)]
x[,pah_discovery_replication_same_direction:=sign(pah_discovery_g)==sign(pah_replication_g)]
x[,pah_replication_phpf_same_direction:=sign(pah_replication_g)==sign(phpf_g)]
x[,all_pulmonary_same_direction:=sign(pah_discovery_g)==sign(pah_replication_g)&sign(pah_replication_g)==sign(phpf_g)]
x[,robustness_flags:=paste0(
  fifelse(gate_sensitivity_abs_g_change<=0.5,"gate_stable;","gate_sensitive;"),
  fifelse(pah_discovery_replication_same_direction,"pah_direction_replicated;","pah_direction_failed;"),
  fifelse(all_pulmonary_same_direction,"three_way_direction;","three_way_failed;"),
  fifelse(arterial_projection_nonpositive_when_omitted,"arterial_projection_influential;","arterial_projection_not_influential;"))]
setorder(x,-all_pulmonary_same_direction,gate_sensitivity_abs_g_change)
fwrite(x,file.path(out,"module-portability-benchmark.csv"))

cohort_summary<-data.table(
  test=c("PAH discovery versus replication","PHPF versus PAH replication","PHPF versus PAH discovery","Arterial observed versus matched random modules","Arterial all-external-positive versus random"),
  metric=c("Spearman effect correlation","Spearman effect correlation","Spearman effect correlation","empirical one-sided P","null fraction"),
  value=c(
    fread(file.path(root,"results","GSE210248-replication","replication-summary.csv"))[cell_set=="primary_author_and_strict"&analysis_set=="all_donors_minimum_10",effect_correlation],
    fread(file.path(root,"results","GSE228643-cross-etiology","cross-etiology-summary.csv"))[analysis_set=="primary_minimum_30_cells",spearman_replication],
    fread(file.path(root,"results","GSE228643-cross-etiology","cross-etiology-summary.csv"))[analysis_set=="primary_minimum_30_cells",spearman_discovery],
    fread(file.path(root,"results","arterial-projection-negative-controls","negative-control-summary.csv"))$empirical_p_mean_greater,
    fread(file.path(root,"results","arterial-projection-negative-controls","negative-control-summary.csv"))$null_all_positive_fraction))
fwrite(cohort_summary,file.path(out,"benchmark-summary.csv"))

write_json(list(status="complete",modules=nrow(x),headline="Frozen endothelial mitochondrial modules show limited cross-cohort disease-direction portability under donor-level validation and matched negative controls.",
  primary_failures=list(pah_effect_correlation=cohort_summary$value[1],phpf_vs_replication_correlation=cohort_summary$value[2],arterial_matched_null_p=cohort_summary$value[4]),
  claim_boundary="Benchmark of transcriptomic portability and analysis sensitivity; no claim that mitochondrial biology is absent."),file.path(out,"benchmark-audit.json"),pretty=TRUE,auto_unbox=TRUE)
