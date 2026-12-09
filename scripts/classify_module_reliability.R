#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(jsonlite)})
script_arg<-commandArgs()[grep("--file=",commandArgs())];root<-normalizePath(file.path(dirname(sub("--file=","",script_arg)),".."),mustWork=TRUE)
out<-file.path(root,"results","module-reliability-benchmark")
m<-fread(file.path(out,"module-reliability-summary.csv"));p<-fread(file.path(root,"results","portability-benchmark","module-portability-benchmark.csv"))
x<-merge(m,p[,.(module_id,pah_discovery_replication_same_direction,all_pulmonary_same_direction,gate_sensitivity_abs_g_change,pah_discovery_g,pah_replication_g,phpf_g)],by="module_id")
x[,internal_reliability_score:=cohorts_highly_stable/4]
x[,external_portability_score:=(as.integer(pah_discovery_replication_same_direction)+as.integer(all_pulmonary_same_direction))/2]
x[,gate_stable:=gate_sensitivity_abs_g_change<=0.5]
x[,reliability_class:=fcase(
  cohorts_highly_stable>=2 & !pah_discovery_replication_same_direction,"Internally stable, externally non-portable",
  cohorts_highly_stable>=2 & pah_discovery_replication_same_direction & gate_stable,"Internally stable, direction-replicated",
  pah_discovery_replication_same_direction & cohorts_highly_stable<2,"Direction-replicated, internally fragile",
  default="Internally fragile, externally non-portable")]
x[,three_way_qualified:=all_pulmonary_same_direction&gate_stable&cohorts_highly_stable>=2]
setorder(x,-internal_reliability_score,-external_portability_score,gate_sensitivity_abs_g_change)
fwrite(x,file.path(out,"module-reliability-portability-classification.csv"))
write_json(list(status="complete",class_counts=as.list(table(x$reliability_class)),three_way_qualified_modules=x[three_way_qualified==TRUE,module_id],interpretation="Internal reliability and external portability are separate axes; no class implies functional validity."),file.path(out,"classification-audit.json"),pretty=TRUE,auto_unbox=TRUE)
