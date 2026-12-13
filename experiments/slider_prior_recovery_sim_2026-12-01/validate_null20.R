.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6","C:/Users/willi/AppData/Local/R/win-library/4.5",.libPaths()))
options(prior_recovery.null_run=FALSE)
source("experiments/slider_prior_recovery_sim_2026-12-01/run_null20.R")
cfg<-CONFIG
stopifnot(length(cfg$null_gene_ids)==3600,anyDuplicated(cfg$null_gene_ids)==0)
null_ids<-head(cfg$null_gene_ids,8)
signal_ids<-head(setdiff(seq_len(cfg$n_genes),cfg$null_gene_ids),8)
rows<-list()
for(i in c(null_ids,signal_ids)) {
  g<-psim_gene(i,cfg);original<-psim_gene_original(i,cfg)
  stopifnot(identical(g$X,original$X))
  if(i%in%null_ids)stopifnot(nrow(g$truth)==0,g$design$target_pve==0,g$design$n_causal==0)
  else stopifnot(identical(g$y,original$y),identical(g$truth,original$truth))
  for(L in c(1L,4L)) {
    tol<-if(L==1)cfg$l1_tol else cfg$inner_tol
    f<-suppressMessages(susieRSlidePrior::susie(X=g$X,y=g$y,L=L,standardize=FALSE,
      delta_grid=psim_grid(),delta_prior=psim_true(cfg),min_obs=5,
      estimate_prior_variance=TRUE,estimate_residual_variance=TRUE,estimate_prior_method="EM",
      max_iter=2000L,tol=tol,coverage=NULL))
    z<-psim_fit(g,psim_true(cfg),L,cfg,tol)
    e<-c(count=max(abs(f$delta_prior_counts-z$delta_prior_counts)),
         V=max(abs(f$V-z$V)),sigma=abs(f$sigma2-z$sigma2),elbo=abs(tail(f$elbo,1)-tail(z$elbo,1)))
    stopifnot(f$converged,f$niter==z$niter,max(e)<1e-6)
    rows[[length(rows)+1L]]<-data.frame(gene=i,is_null=i%in%null_ids,L,t(e))
  }
}
write.csv(do.call(rbind,rows),file.path(null_dir,"null20_backend_validation.csv"),row.names=FALSE)
cat("PASS: exact null fraction; paired genotype/noise construction; 32 native/fast null and signal fits agree.\n")
