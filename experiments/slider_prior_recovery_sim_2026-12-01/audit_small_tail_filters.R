# Read-only audit of completed results and saved likelihoods; no gene refits.
.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6","C:/Users/willi/AppData/Local/R/win-library/4.5",.libPaths()))
options(prior_recovery.filter_run=FALSE)
.audit_src<-vapply(sys.frames(),function(f)if(is.null(f$ofile))""else f$ofile,"")
.audit_src<-.audit_src[nzchar(.audit_src)]
if(!length(.audit_src)).audit_src<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
.audit_dir<-if(length(.audit_src))dirname(normalizePath(tail(.audit_src,1),winslash="/"))else getwd()
source(file.path(.audit_dir,"run_small_tail_filters.R"))
out<-getOption("prior_recovery.audit_output",CONFIG$output_dir);r<-readRDS(file.path(out,"result.rds"))
stopifnot(r$complete,nrow(r$design)==r$config$n_genes,length(r$priors)==24,
  sum(r$design$is_null)==round(r$config$n_genes*r$config$null_fraction),
  identical(sort(r$design$gene[r$design$is_null]),r$config$null_gene_ids),
  !any(c("rho","n_updates")%in%names(r$config)),
  all(r$truth>0),all(abs(r$truth[c(1,17)]-.001)<1e-12))
l1<-readRDS(file.path(out,"l1_likelihoods.rds"))
fr<-readRDS(file.path(out,"frozen_likelihoods.rds"))
stopifnot(identical(l1$gene,r$design$gene),!anyDuplicated(l1$gene))
for(k in names(r$selection$masks)[-1]) {
  cutoff<-as.numeric(sub("p_lt_","",k))
  stopifnot(identical(r$selection$masks[[k]],r$design$log_min_additive_p<log(cutoff)))
}
checks<-lapply(r$priors,function(x){
  if(x$stage=="L1")ll<-l1$logL[r$selection$masks[[x$filter]],,drop=FALSE]
  else {
    id<-paste(x$filter,x$start,sep="__");ll<-fr$likelihoods[[id]]
    allowed<-r$design$gene[r$selection$masks[[x$filter]]]
    stopifnot(nrow(ll)==nrow(fr$row_metadata[[id]]),all(fr$row_metadata[[id]]$gene%in%allowed))
  }
  p<-x$prior;stopifnot(all(p>=0),abs(sum(p)-1)<1e-10)
  L<-exp(ll-apply(ll,1,max));q<-drop(L%*%p)
  gradient<-colMeans(L/q);B<-psim_basis(x$method=="Unimodal0")
  gap<-max(drop(crossprod(B,gradient)))-1
  improvement_over_truth<-sum(log(q)-log(drop(L%*%r$truth)))
  stopifnot(gap<1e-6,improvement_over_truth>=-1e-6)
  if(x$method=="Unimodal0")stopifnot(all(diff(p[1:9])>=-1e-10),all(diff(p[9:17])<=1e-10))
  data.frame(filter=x$filter,stage=x$stage,method=x$method,start=x$start,
    rows=nrow(ll),independent_kkt_gap=gap,objective_above_generating=improvement_over_truth)
})
audit<-do.call(rbind,checks)
write.csv(audit,file.path(out,"optimization_audit.csv"),row.names=FALSE)
width<-apply(l1$logL,1,function(v)diff(range(v)))
information<-do.call(rbind,lapply(c(FALSE,TRUE),function(null){
  z<-width[r$design$is_null==null]
  data.frame(is_null=null,n=length(z),median_loglik_range=median(z),
    q90_loglik_range=unname(quantile(z,.9)),mean_loglik_range=mean(z))
}))
write.csv(information,file.path(out,"l1_likelihood_information.csv"),row.names=FALSE)
sources<-file.path(filter_dir,c("run_simulation.R","run_fast.R","run_null20.R","run_flat_middle.R",
  "run_small_tail_filters.R","small_tail_filter_functions.R","report_small_tail_filters.R","fast_slider.cpp"))
if(r$config$null_fraction==.5)sources<-c(sources,file.path(filter_dir,"run_small_tail_filters_null50.R"))
write.csv(data.frame(file=basename(sources),md5=unname(tools::md5sum(sources))),file.path(out,"source_checksums.csv"),row.names=FALSE)
summary<-c(sprintf("PASS: %s genes, exactly %s%% null, strict nested p-value filters.",r$config$n_genes,100*r$config$null_fraction),
  "PASS: all 24 saved prior fits satisfy simplex constraints and independent KKT checks.",
  "PASS: zero-mode estimates satisfy both monotonicity constraints, including zero.",
  "PASS: each optimized objective is at least that of the generating prior on the same saved matrix.",
  "PASS: saved frozen rows match their selected cohorts and effect metadata.",
  "PASS: configuration contains no online prior-update parameters.",
  sprintf("L1 fits: %s; needing >200 iterations: %s; maximum: %s.",nrow(r$diagnostics_l1),sum(r$diagnostics_l1$niter>200),max(r$diagnostics_l1$niter)),
  sprintf("Fixed-prior L4 fits: %s; needing >200 iterations: %s; maximum: %s.",nrow(r$diagnostics_multi),sum(r$diagnostics_multi$niter>200),max(r$diagnostics_multi$niter)),
  sprintf("Maximum independent KKT gap: %.9g.",max(audit$independent_kkt_gap)))
writeLines(summary,file.path(out,"validation.txt"));cat(paste(summary,collapse="\n"),"\n")
print(information)
