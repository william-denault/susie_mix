options(slider_experiment.run=FALSE)
.libPaths(c('C:/Users/willi/AppData/Local/R/win-library/4.6',.libPaths()))
base <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/experiments_squarem_minibatch'
out <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/susie_mix/tmp/slider_implementation_audit'
source(file.path(out,'experiment_source.R'))
saved <- readRDS(file.path(out,'original_comparison.rds'))
genes <- readRDS(file.path(out,'original_genes.rds'))
anchors <- readRDS(file.path(out,'anchors.rds'))
cfg <- saved$config; cfg$inner_tol <- 1e-9; cfg$inner_max_iter <- 10000L
w <- saved$fits$SQUAREM_uniform$prior
rows <- list()
for (i in c(1,2,10,50,100)) {
  g <- genes[[i]]; f <- fit_slider_gene(g,w,cfg,anchors[[i]])
  X <- scale(g$X,TRUE,FALSE); H <- scale(1*(g$X==1),TRUE,FALSE)
  y <- g$y-mean(g$y); n <- length(y); p <- ncol(X); L <- nrow(f$alpha)
  # Heterozygote expectation sums over grid for each SNP.
  contributions <- sapply(seq_len(L),function(l) drop(X%*%(f$alpha[l,]*f$mu[l,])+
      H%*%rowSums(sweep(f$alpha_delta[l,,]*f$mu_grid[l,,],2,DELTA_GRID,'*'))))
  zss <- sapply(DELTA_GRID,function(d) colSums((X+d*H)^2))
  ER2 <- sum((y-rowSums(contributions))^2)
  KL <- 0
  for(l in seq_len(L)) {
    if(f$V[l]==0) next
    A <- f$alpha_delta[l,,]; M <- f$mu_grid[l,,]; M2 <- f$mu2_grid[l,,]
    ER2 <- ER2+sum(A*M2*zss)-sum(contributions[,l]^2)
    variance <- M2-M^2
    log_prior <- matrix(rep(log(w),each=p),p)-log(p)
    keep <- A>0
    KL <- KL+sum(A[keep]*(log(A[keep])-log_prior[keep]+
      .5*(M2[keep]/f$V[l]-1+log(f$V[l]/variance[keep]))))
  }
  direct <- -n/2*log(2*pi*f$sigma2)-ER2/(2*f$sigma2)-KL
  direct_counts <- colSums(apply(f$alpha_delta,c(1,3),sum)[f$V>0,,drop=FALSE])
  rows[[length(rows)+1]] <- data.frame(gene=g$id,elbo_error=abs(direct-tail(f$elbo,1)),
    count_error=max(abs(direct_counts-slider_counts(f,w))),active_effects=sum(f$V>0),
    true_causal_pip=mean(f$pip[g$causal$index]))
}
ans <- do.call(rbind,rows); print(ans)
stopifnot(max(ans$elbo_error)<1e-6,max(ans$count_error)<1e-10)
write.csv(ans,file.path(out,'multieffect_checks.csv'),row.names=FALSE)
cat('PASS: four-effect ELBO reconstructed independently from joint posterior moments and KL.\n')
