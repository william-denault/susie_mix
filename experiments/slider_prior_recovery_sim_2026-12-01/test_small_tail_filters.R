.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6","C:/Users/willi/AppData/Local/R/win-library/4.5",.libPaths()))
options(prior_recovery.filter_run=FALSE)
source("experiments/slider_prior_recovery_sim_2026-12-01/run_small_tail_filters.R")
cfg<-CONFIG
stopifnot(all(psim_true(cfg)>0),abs(sum(psim_true(cfg))-1)<1e-12)
errors<-numeric()
for(i in c(1L,2L,cfg$null_gene_ids[1])) {
  g<-psim_gene(i,cfg);st<-psim_stats(g)
  directp<-min(vapply(seq_len(ncol(g$X)),function(j)
    summary(lm(g$y~g$X[,j]))$coefficients[2,4],0))
  stopifnot(abs(psf_additive_logp(g$fast_stats)-log(directp))<1e-9)
  for(prior in list(rep(1/17,17),psim_floor(psim_true(cfg),.001))) {
    f<-psim_fit(g,prior,4L,cfg,cfg$inner_tol)
    co<-rbind(t(f$alpha*f$mu),t(f$alpha*f$mu_delta))
    other<-matrix(rowSums(co),nrow(co),ncol(co))-co
    partial<-matrix(g$fast_stats$xy,nrow(co),ncol(co))-g$fast_stats$gram%*%other
    contributions<-st$X%*%t(f$alpha*f$mu)+st$H%*%t(f$alpha*f$mu_delta)
    residual<-st$y-rowSums(contributions)
    for(l in seq_len(4))errors<-c(errors,max(abs(
      psf_loglik(g$fast_stats,partial[,l],f$sigma2,f$V[l])-
      psim_likelihood(st,residual+contributions[,l],f$sigma2,f$V[l]))))
  }
}
stopifnot(max(errors)<1e-9)
cat("PASS: additive p-values match lm; frozen Gram likelihoods match direct partial residuals. Max error:",max(errors),"\n")
d<-data.frame(gene=1:5,is_null=FALSE,n_causal=1L,log_min_additive_p=log(c(1e-8,1e-6,1e-4,1e-2,1)))
cs<-data.frame(gene=1:5,delta_index=9L)
selection<-psf_selection(d,cs,cfg)
stopifnot(identical(as.integer(vapply(selection$masks,sum,0)),c(5L,3L,2L,1L)))
cat("PASS: strict p < threshold filtering, nested cohorts, includes p=1e-8 at all thresholds.\n")
cfg$n_genes<-60L;cfg$workers<-1L;cfg$chunk_size<-20L
set.seed(cfg$null_seed);cfg$null_gene_ids<-sort(sample.int(cfg$n_genes,12L))
cfg$output_dir<-tempfile("small_tail_filter_test_",tmpdir="tmp")
first<-psf_run(cfg,stage="l1")
fit<-psf_run(cfg,stage="all")
stopifnot(fit$complete,length(fit$priors)==24L,
  identical(fit$priors[seq_len(8)],first$priors),
  all(fit$metrics$kkt_gap<1e-6),
  all(vapply(fit$priors,function(x)abs(sum(x$prior)-1)<1e-10,TRUE)))
for(x in fit$priors)if(x$method=="Unimodal0")
  stopifnot(all(diff(x$prior[1:9])>=-1e-10),all(diff(x$prior[9:17])<=1e-10))
frozen<-readRDS(file.path(cfg$output_dir,"frozen_likelihoods.rds"))
for(id in names(fit$cases)) {
  allowed<-fit$design$gene[fit$selection$masks[[fit$cases[[id]]$filter]]]
  stopifnot(all(frozen$row_metadata[[id]]$gene%in%allowed),
    nrow(frozen$likelihoods[[id]])==nrow(frozen$row_metadata[[id]]))
}
cat("PASS: all 24 fits, resume from L1 checkpoints, constraints and cohort membership.\n")
