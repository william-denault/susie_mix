.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6","C:/Users/willi/AppData/Local/R/win-library/4.5",.libPaths()))
options(prior_recovery.flat_run=FALSE)
source("experiments/slider_prior_recovery_sim_2026-12-01/run_flat_middle.R")
cfg<-CONFIG;flat_truth<-psim_true(cfg);flat_true_fun<-psim_true
stopifnot(all(flat_truth[8:11]==.175),all(flat_truth[c(1,17)]==.01),abs(sum(flat_truth)-1)<1e-12,
  length(cfg$null_gene_ids)==3600L)
signal_ids<-head(setdiff(seq_len(cfg$n_genes),cfg$null_gene_ids),10)
null_ids<-head(cfg$null_gene_ids,10)
signal_part<-function(g) {
  if(!nrow(g$truth))return(rep(0,length(g$y)))
  Z<-g$X[,g$truth$snp,drop=FALSE]
  Z<-Z+sweep(1*(Z==1),2,g$truth$delta,`*`)
  drop(scale(Z)%*%g$truth$beta_standardized)
}
rows<-list()
for(i in c(signal_ids,null_ids)) {
  psim_true<-flat_true_fun;flat<-psim_gene(i,cfg)
  psim_true<-function(cfg)c(.2*(1:8)/36,.5,.3*(8:1)/36)
  spike<-psim_gene(i,cfg)
  stopifnot(identical(flat$X,spike$X),identical(flat$design$n_causal,spike$design$n_causal),
    identical(flat$design$target_pve,spike$design$target_pve),identical(flat$truth$snp,spike$truth$snp))
  noise_error<-max(abs((flat$y-signal_part(flat))-(spike$y-signal_part(spike))))
  stopifnot(noise_error<1e-12)
  rows[[length(rows)+1L]]<-data.frame(gene=i,is_null=i%in%null_ids,noise_pairing_error=noise_error)
}
psim_true<-flat_true_fun
write.csv(do.call(rbind,rows),file.path(flat_dir,"flat_middle_pairing_validation.csv"),row.names=FALSE)
cat("PASS: normalized flat-middle truth; 1% endpoints; exact null fraction; paired genotypes, causal SNPs, PVE and random errors.\n")
