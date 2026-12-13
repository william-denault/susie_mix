# Optional cheap control: vary selection while keeping the same frozen matrix.
# No gene refits. Run after the main experiment has completed.
.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6","C:/Users/willi/AppData/Local/R/win-library/4.5",.libPaths()))
options(prior_recovery.filter_run=FALSE)
.control_src<-vapply(sys.frames(),function(f)if(is.null(f$ofile))""else f$ofile,"")
.control_src<-.control_src[nzchar(.control_src)]
if(!length(.control_src)).control_src<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
.control_dir<-if(length(.control_src))dirname(normalizePath(tail(.control_src,1),winslash="/"))else getwd()
source(file.path(.control_dir,"run_small_tail_filters.R"))
out<-getOption("prior_recovery.control_output",CONFIG$output_dir);r<-readRDS(file.path(out,"result.rds"))
frozen<-readRDS(file.path(out,"frozen_likelihoods.rds"))
stopifnot(r$complete)
priors<-list()
for(start in c("NPMLE","Unimodal0")) {
  id<-paste("All",start,sep="__")
  ll<-frozen$likelihoods[[id]];genes<-frozen$row_metadata[[id]]$gene
  for(filter in names(r$selection$masks)) {
    retained<-r$design$gene[r$selection$masks[[filter]]];use<-genes%in%retained
    for(method in c("NPMLE","Unimodal0")) {
      message("Common frozen matrix: ",filter," / ",start," / ",method)
      if(filter=="All")z<-r$priors[[paste(id,"Frozen",method,sep="__")]]
      else {
        fitted<-psf_mix(ll[use,,drop=FALSE],method=="Unimodal0")
        z<-list(prior=fitted$prior,kkt_gap=fitted$kkt_gap,filter=filter,stage="Frozen",method=method,start=start)
      }
      priors[[paste(filter,start,method,sep="__")]]<-z
    }
  }
}
metrics<-psf_metrics(priors,r$truth,r$realized,r$selection$selected_truth)
psim_save(list(priors=priors,metrics=metrics,
  description="Every threshold uses subsets of the unfiltered fixed-prior L4 matrices; no gene refitting."),file.path(out,"common_frozen_filter_control.rds"))
write.csv(metrics,file.path(out,"common_frozen_filter_control.csv"),row.names=FALSE)
matched<-metrics[metrics$start==metrics$method,]
main<-r$metrics[r$metrics$stage=="Frozen"&r$metrics$start==r$metrics$method,]
comp<-merge(matched[,c("filter","method","tv_generating")],main[,c("filter","method","tv_generating")],
  by=c("filter","method"),suffixes=c("_common_start","_filter_specific_start"))
write.csv(comp,file.path(out,"common_vs_specific_start.csv"),row.names=FALSE)
print(comp,row.names=FALSE)
