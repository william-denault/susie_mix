options(slider_experiment.run=FALSE)
.libPaths(c('C:/Users/willi/AppData/Local/R/win-library/4.6',.libPaths()))
base <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/experiments_squarem_minibatch'
out <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/susie_mix/tmp/slider_implementation_audit'
source(file.path(out,'experiment_source.R'))
saved <- readRDS(file.path(out,'original_comparison.rds'))
genes <- readRDS(file.path(out,'original_genes.rds'))
anchors <- readRDS(file.path(out,'anchors.rds'))
cfg <- saved$config; cfg$inner_tol <- 1e-7; cfg$inner_max_iter <- 2000L
w <- saved$fits$SQUAREM_uniform$prior
rows <- list()
for(mode in c('tight_anchor','tight_cold')) {
  ff <- lapply(seq_along(genes),function(i) {
    args <- list(X=genes[[i]]$X,y=genes[[i]]$y,L=cfg$fit_L,
      delta_grid=DELTA_GRID,delta_prior=w,standardize=FALSE,min_obs=cfg$min_obs,
      estimate_prior_method='EM',max_iter=cfg$inner_max_iter,tol=cfg$inner_tol,
      coverage=NULL,cache_heterozygotes=TRUE)
    if(mode=='tight_anchor') args$model_init <- anchors[[i]]
    suppressWarnings(suppressMessages(do.call(susieRSlidePrior::susie,args)))
  })
  counts <- Reduce('+',lapply(ff,slider_counts,prior=w)); mapped <- counts/sum(counts)
  rows[[mode]] <- data.frame(mode=mode,elbo=sum(vapply(ff,function(f) tail(f$elbo,1),0)),
    residual=max(abs(mapped-w)),mapped_p0=mapped[9],
    mean_causal_pip=mean(unlist(lapply(seq_along(ff),function(i) ff[[i]]$pip[genes[[i]]$causal$index]))),
    n_effects=sum(vapply(ff,function(f) sum(f$V>0),0)),
    unconverged=sum(!vapply(ff,function(f) isTRUE(f$converged),TRUE)))
  print(rows[[mode]])
  per_gene <- do.call(rbind,lapply(seq_along(ff),function(i) {
    f <- ff[[i]]
    data.frame(gene=genes[[i]]$id,niter=f$niter,converged=isTRUE(f$converged),
      elbo=tail(f$elbo,1),last_change=tail(diff(f$elbo),1),
      min_variance=min(f$V),mean_causal_pip=mean(f$pip[genes[[i]]$causal$index]))
  }))
  write.csv(per_gene,file.path(out,paste0(mode,'_genes.csv')),row.names=FALSE)
}
write.csv(do.call(rbind,rows),file.path(out,'sensitivity.csv'),row.names=FALSE)

# Saved performance quantities that are obscured by the full-range ELBO plot.
summary <- saved$summary
summary$central_mass <- vapply(saved$fits,function(f) sum(f$prior[abs(DELTA_GRID)<=.25]),0)
summary$zero_neighbours_mass <- vapply(saved$fits,function(f) sum(f$prior[abs(DELTA_GRID)<=.125]),0)
print(summary[c('run','probability_at_zero','zero_neighbours_mass','central_mass','residual')])
write.csv(summary,file.path(out,'metrics.csv'),row.names=FALSE)
cat('Truth central mass:',sum(saved$true_prior[abs(DELTA_GRID)<=.25]),'\n')
cat('Truth zero-neighbour mass:',sum(saved$true_prior[abs(DELTA_GRID)<=.125]),'\n')
