.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6","C:/Users/willi/AppData/Local/R/win-library/4.5",.libPaths()))
options(prior_recovery.filter_run=FALSE,prior_recovery.null50_run=FALSE)
source("experiments/slider_prior_recovery_sim_2026-12-01/run_small_tail_filters.R")
old<-CONFIG
source("experiments/slider_prior_recovery_sim_2026-12-01/run_small_tail_filters_null50.R")
stopifnot(length(CONFIG$null_gene_ids)==9000L,all(old$null_gene_ids%in%CONFIG$null_gene_ids),
  identical(old$truth_probabilities,CONFIG$truth_probabilities),
  !identical(old$output_dir,CONFIG$output_dir))
same<-setdiff(names(old),c("null_fraction","null_gene_ids","output_dir"))
stopifnot(identical(old[same],CONFIG[same]))
new_nulls<-setdiff(CONFIG$null_gene_ids,old$null_gene_ids)
remaining_signals<-setdiff(seq_len(CONFIG$n_genes),CONFIG$null_gene_ids)
for(i in c(old$null_gene_ids[1:2],remaining_signals[1:2],new_nulls[1:2])) {
  a<-psim_gene(i,old);b<-psim_gene(i,CONFIG)
  stopifnot(identical(a$X,b$X))
  if(i%in%new_nulls)stopifnot(!isTRUE(all.equal(a$y,b$y)),b$design$n_causal==0,b$design$target_pve==0,nrow(b$truth)==0)
  else stopifnot(identical(a$y,b$y),identical(a$truth,b$truth))
}
cat("PASS: exactly 9,000 null genes; prior and all other scientific settings unchanged; paired genotypes and unchanged-gene phenotypes.\n")
