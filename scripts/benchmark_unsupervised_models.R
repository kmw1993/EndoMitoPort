#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(data.table);library(jsonlite)})
script_arg<-commandArgs()[grep("--file=",commandArgs())];root<-normalizePath(file.path(dirname(sub("--file=","",script_arg)),".."),mustWork=TRUE)
out<-file.path(root,"results","unsupervised-model-benchmark");dir.create(out,recursive=TRUE,showWarnings=FALSE)
set.seed(260803)

scores<-fread(file.path(root,"results","module-reliability-benchmark","module-scores-three-methods.csv.gz"))[method=="mean_log_cpm"]
meta<-unique(scores[,.(cohort_id,sample_id)])
meta[,donor_id:=sample_id]
meta[cohort_id=="GSE159677",donor_id:=sub("__.*","",sample_id)]
wide<-dcast(scores,cohort_id+sample_id~module_id,value.var="score")
wide<-merge(wide,meta,by=c("cohort_id","sample_id"))
feature_cols<-sort(setdiff(colnames(wide),c("cohort_id","sample_id","donor_id")))
stopifnot(length(feature_cols)==19,!anyNA(wide[,..feature_cols]))

standardizer<-function(train){mu<-colMeans(train);sdv<-apply(train,2,sd);sdv[!is.finite(sdv)|sdv<1e-8]<-1;list(mu=mu,sd=sdv,train=scale(train,center=mu,scale=sdv))}
nrmse_rows<-function(obs,pred){sqrt(rowMeans((obs-pred)^2))/pmax(sqrt(rowMeans(obs^2)),1e-8)}
spearman_rows<-function(obs,pred){vapply(seq_len(nrow(obs)),function(i){if(sd(obs[i,])<1e-12||sd(pred[i,])<1e-12)return(NA_real_);cor(obs[i,],pred[i,],method="spearman")},numeric(1))}

pca_fit<-function(train_z,k){sv<-svd(train_z,nu=0,nv=min(k,ncol(train_z)));list(basis=sv$v[,seq_len(k),drop=FALSE])}
pca_predict<-function(test_z,fit){test_z%*%fit$basis%*%t(fit$basis)}

nmf_fit<-function(train_raw,k,iterations=500,seed=260803){
  shift<-apply(train_raw,2,min);x<-sweep(train_raw,2,shift,"-");global<-max(x);if(!is.finite(global)||global<=0)global<-1;x<-x/global
  set.seed(seed+k+nrow(x));sv<-svd(x,nu=min(k,nrow(x)),nv=min(k,ncol(x)));h<-abs(sv$u[,seq_len(k),drop=FALSE]%*%diag(sqrt(sv$d[seq_len(k)]),nrow=k));w<-abs(diag(sqrt(sv$d[seq_len(k)]),nrow=k)%*%t(sv$v[,seq_len(k),drop=FALSE]));h<-pmax(h,1e-6);w<-pmax(w,1e-6);eps<-1e-9
  for(i in seq_len(iterations)){h<-h*((x%*%t(w))/pmax(h%*%w%*%t(w),eps));w<-w*((t(h)%*%x)/pmax(t(h)%*%h%*%w,eps))}
  list(shift=shift,global=global,w=w)
}
nmf_predict_raw<-function(test_raw,fit,iterations=300){x<-sweep(test_raw,2,fit$shift,"-")/fit$global;x<-pmax(x,0);h<-matrix(1,nrow=nrow(x),ncol=nrow(fit$w));eps<-1e-9;for(i in seq_len(iterations))h<-h*((x%*%t(fit$w))/pmax(h%*%fit$w%*%t(fit$w),eps));sweep(h%*%fit$w*fit$global,2,fit$shift,"+")}

inner_ranks<-function(train_raw,train_donors,model){ranks<-1:6;rows<-list();for(k in ranks){errs<-numeric();for(d in unique(train_donors)){tr<-train_donors!=d;va<-train_donors==d;if(sum(tr)<=k)next
  st<-standardizer(train_raw[tr,,drop=FALSE]);obs<-scale(train_raw[va,,drop=FALSE],center=st$mu,scale=st$sd)
  if(model=="pca"){fit<-pca_fit(st$train,k);pred<-pca_predict(obs,fit)}else{fit<-nmf_fit(train_raw[tr,,drop=FALSE],k,iterations=500,seed=260803+k);pr<-nmf_predict_raw(train_raw[va,,drop=FALSE],fit);pred<-scale(pr,center=st$mu,scale=st$sd)}
  errs<-c(errs,nrmse_rows(obs,pred))};rows[[k]]<-data.table(model=model,rank=k,inner_mean_nrmse=mean(errs),inner_samples=length(errs))};tab<-rbindlist(rows);tab[order(inner_mean_nrmse,rank)][1]}

outer_rows<-list();inner_rows<-list();random_rows<-list();prediction_rows<-list()
for(held in unique(wide$cohort_id)){
  train_dt<-wide[cohort_id!=held];test_dt<-wide[cohort_id==held];train_raw<-as.matrix(train_dt[,..feature_cols]);test_raw<-as.matrix(test_dt[,..feature_cols]);rownames(test_raw)<-test_dt$sample_id
  st<-standardizer(train_raw);test_z<-scale(test_raw,center=st$mu,scale=st$sd);mean_pred<-matrix(0,nrow=nrow(test_z),ncol=ncol(test_z));colnames(mean_pred)<-feature_cols
  psel<-inner_ranks(train_raw,train_dt$donor_id,"pca");nsel<-inner_ranks(train_raw,train_dt$donor_id,"nmf");psel[,held_out_cohort:=held];nsel[,held_out_cohort:=held];inner_rows[[length(inner_rows)+1]]<-rbind(psel,nsel)
  pfit<-pca_fit(st$train,psel$rank);pca_pred<-pca_predict(test_z,pfit)
  nfit<-nmf_fit(train_raw,nsel$rank,iterations=500,seed=260803);nmf_raw<-nmf_predict_raw(test_raw,nfit);nmf_pred<-scale(nmf_raw,center=st$mu,scale=st$sd)
  preds<-list(training_mean=mean_pred,pca=pca_pred,nmf=nmf_pred)
  for(model in names(preds)){
    nr<-nrmse_rows(test_z,preds[[model]]);sp<-spearman_rows(test_z,preds[[model]])
    outer_rows[[length(outer_rows)+1]]<-data.table(held_out_cohort=held,model=model,selected_rank=if(model=="pca")psel$rank else if(model=="nmf")nsel$rank else 0,samples=nrow(test_z),mean_normalized_rmse=mean(nr),median_normalized_rmse=median(nr),mean_sample_spearman=mean(sp),median_sample_spearman=median(sp))
    prediction_rows[[length(prediction_rows)+1]]<-rbindlist(lapply(seq_len(nrow(test_z)),function(i)data.table(held_out_cohort=held,sample_id=rownames(test_z)[i],model=model,module_id=feature_cols,observed_z=as.numeric(test_z[i,]),reconstructed_z=as.numeric(preds[[model]][i,]))))
  }
  mean_error<-mean(nrmse_rows(test_z,mean_pred));pca_improvement<-mean_error-mean(nrmse_rows(test_z,pca_pred))
  for(iter in 1:500){set.seed(260803+iter+match(held,unique(wide$cohort_id))*10000);g<-matrix(rnorm(length(feature_cols)*psel$rank),nrow=length(feature_cols));q<-qr.Q(qr(g))[,seq_len(psel$rank),drop=FALSE];pred<-test_z%*%q%*%t(q);imp<-mean_error-mean(nrmse_rows(test_z,pred));random_rows[[length(random_rows)+1]]<-data.table(held_out_cohort=held,iteration=iter,rank=psel$rank,random_improvement_over_mean=imp,observed_pca_improvement=pca_improvement)}
}
outer<-rbindlist(outer_rows);inner<-rbindlist(inner_rows);random<-rbindlist(random_rows);predictions<-rbindlist(prediction_rows)
mean_ref<-outer[model=="training_mean",.(held_out_cohort,mean_baseline_nrmse=mean_normalized_rmse)]
outer<-merge(outer,mean_ref,by="held_out_cohort");outer[,improvement_over_mean:=mean_baseline_nrmse-mean_normalized_rmse]
random_summary<-random[,.(random_q95=quantile(random_improvement_over_mean,.95),random_mean=mean(random_improvement_over_mean),empirical_p=(1+sum(random_improvement_over_mean>=unique(observed_pca_improvement)))/501,observed_pca_improvement=unique(observed_pca_improvement)),by=held_out_cohort]
feature_perf<-predictions[,.(feature_correlation=if(sd(observed_z)>1e-12&&sd(reconstructed_z)>1e-12)cor(observed_z,reconstructed_z) else NA_real_,feature_rmse=sqrt(mean((observed_z-reconstructed_z)^2))),by=.(held_out_cohort,model,module_id)]

fwrite(outer,file.path(out,"outer-cohort-performance.csv"));fwrite(inner,file.path(out,"inner-rank-selection.csv"));fwrite(random,file.path(out,"random-subspace-null.csv.gz"));fwrite(random_summary,file.path(out,"random-subspace-summary.csv"));fwrite(predictions,file.path(out,"external-predictions.csv.gz"));fwrite(feature_perf,file.path(out,"feature-reconstruction.csv"))
summary<-data.table(model=c("pca","nmf"),cohorts_improved_over_mean=c(sum(outer[model=="pca",improvement_over_mean>0]),sum(outer[model=="nmf",improvement_over_mean>0])),cohorts_total=4)
summary[,complex_model_value:=ifelse(model=="nmf",sum(outer[model=="nmf",mean_normalized_rmse]<outer[model=="pca",mean_normalized_rmse]),NA_integer_)]
fwrite(summary,file.path(out,"model-benchmark-summary.csv"))
write_json(list(status="complete",freeze="protocol/unsupervised-model-benchmark-freeze.json",outer_folds=unique(wide$cohort_id),samples=nrow(wide),features=length(feature_cols),random_subspaces_per_fold=500,pca_cohorts_beating_random_95=sum(random_summary$observed_pca_improvement>random_summary$random_q95),interpretation="Unsupervised reconstruction transport only; not disease prediction or causal validity."),file.path(out,"analysis-audit.json"),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,"session-info.txt"))
