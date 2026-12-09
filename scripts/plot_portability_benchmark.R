#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
script_arg<-commandArgs()[grep("--file=",commandArgs())];root<-normalizePath(file.path(dirname(sub("--file=","",script_arg)),".."),mustWork=TRUE)
res<-file.path(root,"results","portability-benchmark");fig<-file.path(root,"figures","portability-benchmark");dir.create(fig,recursive=TRUE,showWarnings=FALSE)
x<-fread(file.path(res,"module-portability-benchmark.csv"))
short<-c(
EMMA_OXPHOS_RC_V1="OXPHOS",EMMA_TCA_CARBON_V1="TCA/carbon",EMMA_MITO_CA_HOMEOSTASIS_V1="Mito Ca2+",EMMA_ROS_GENERATION_V1="ROS generation",EMMA_ROS_DETOX_V1="ROS detox",EMMA_GSH_COQ_DEFENSE_V1="GSH/CoQ defence",EMMA_LIPID_PEROX_SUSCEPTIBILITY_V1="Lipid-perox susceptibility",EMMA_CRISTAE_MICOS_V1="OPA1-MICOS",EMMA_PHB_COMPLEX_AXIS_V1="PHB axis",EMMA_MTDNA_NUCLEOID_V1="mtDNA nucleoid",EMMA_MTDNA_MAINTENANCE_V1="mtDNA maintenance",EMMA_MOMP_PERMEABILITY_V1="MOMP/permeability",EMMA_MITO_DYNAMICS_TRANSPORT_V1="Dynamics/transport",EMMA_MITOPHAGY_QC_V1="Mitophagy QC",EMMA_AUTOPHAGY_LYSOSOME_V1="Autophagy/lysosome",EMMA_INNATE_MTDNA_IMMUNITY_V1="Innate mtDNA immunity",EMMA_ENDOTHELIAL_BARRIER_V1="Endothelial barrier",EMMA_ENDOTHELIAL_PROCOAG_ACTIVATION_V1="Procoagulant activation",EMMA_ENDOTHELIAL_ANTITHROMBOTIC_V1="Antithrombotic protection")
x[,label:=unname(short[module_id])]
ord<-x[order(pah_discovery_g),label]
x[,label:=factor(label,levels=ord)]

heat<-melt(x,id.vars=c("module_id","label"),measure.vars=c("pah_discovery_g","pah_replication_g","phpf_g"),variable.name="cohort",value.name="hedges_g")
heat[,cohort:=factor(cohort,levels=c("pah_discovery_g","pah_replication_g","phpf_g"),labels=c("IPAH discovery\nGSE169471","PAH replication\nGSE210248","PHPF cross-etiology\nGSE228643"))]
fwrite(heat,file.path(res,"figure1-effect-heatmap-source.csv"))

p1<-ggplot(heat,aes(cohort,label,fill=pmax(pmin(hedges_g,2.5),-2.5)))+geom_tile(color="white",linewidth=.35)+geom_text(aes(label=sprintf("%.2f",hedges_g)),size=2.6)+scale_fill_gradient2(low="#3B6FB6",mid="white",high="#C44536",midpoint=0,limits=c(-2.5,2.5),name="Hedges g\n(clipped)")+labs(x=NULL,y=NULL,title="A  Pulmonary effect directions do not transport across cohorts")+theme_minimal(base_size=10)+theme(panel.grid=element_blank(),axis.text.x=element_text(face="bold"),plot.title=element_text(face="bold"))

x[,replication_status:=factor(ifelse(pah_discovery_replication_same_direction,"Same direction","Opposite direction"),levels=c("Same direction","Opposite direction"))]
p2<-ggplot(x,aes(gate_sensitivity_abs_g_change,abs(pah_replication_g),color=replication_status,label=label))+geom_hline(yintercept=0,color="grey80")+geom_vline(xintercept=.5,linetype=2,color="grey50")+geom_point(size=2.8)+geom_text(check_overlap=TRUE,nudge_y=.06,size=2.4)+scale_color_manual(values=c("Same direction"="#2A8C82","Opposite direction"="#C44536"))+labs(x="Absolute change in Hedges g after endothelial-gate refinement",y="Absolute external PAH effect",color=NULL,title="B  Apparent effects are sensitive to cell definition")+theme_minimal(base_size=10)+theme(plot.title=element_text(face="bold"),legend.position="bottom")

null<-fread(file.path(root,"results","arterial-projection-negative-controls","expression-matched-null.csv.gz"));obs<-fread(file.path(root,"results","arterial-projection-negative-controls","negative-control-summary.csv"))
nullmean<-unique(null[,.(iteration,mean_delta)])
fwrite(nullmean,file.path(res,"figure1-arterial-null-source.csv"))
p3<-ggplot(nullmean,aes(mean_delta))+geom_histogram(bins=35,fill="#7A8FA6",color="white")+geom_vline(xintercept=obs$observed_mean_delta,color="#C44536",linewidth=1.1)+annotate("text",x=obs$observed_mean_delta,y=Inf,label=sprintf("Observed\nP = %.3f",obs$empirical_p_mean_greater),vjust=1.3,hjust=-.1,color="#C44536",size=3)+labs(x="Mean core-minus-adjacent projection delta",y="Random module libraries",title="C  Arterial portability does not exceed matched random modules")+theme_minimal(base_size=10)+theme(plot.title=element_text(face="bold"))

combined<-p1/(p2|p3)+plot_annotation(title="Endothelial mitochondrial module portability benchmark",subtitle="Donor-level validation, frozen cell gates and expression-matched negative controls",theme=theme(plot.title=element_text(size=15,face="bold"),plot.subtitle=element_text(size=10)))
ggsave(file.path(fig,"figure1-portability-benchmark.png"),combined,width=14,height=13,dpi=220,bg="white")
ggsave(file.path(fig,"figure1-portability-benchmark.pdf"),combined,width=14,height=13,device=cairo_pdf,bg="white")
