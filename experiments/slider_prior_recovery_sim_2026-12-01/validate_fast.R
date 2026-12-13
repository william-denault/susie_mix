.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6","C:/Users/willi/AppData/Local/R/win-library/4.5",.libPaths()))
options(prior_recovery.run=FALSE)
source("experiments/slider_prior_recovery_sim_2026-12-01/run_simulation.R")
Rcpp::sourceCpp("experiments/slider_prior_recovery_sim_2026-12-01/fast_slider.cpp",cacheDir="tmp/fast_slider_cache")
cfg <- CONFIG
rows <- list()
for(i in 1:24) {
  g <- psim_gene(i,cfg)
  stats_time <- system.time(st <- fast_slider_stats_cpp(g$X,g$y))["elapsed"]
  for(L in c(1L,4L)) for(prior_name in c("uniform","truth","sparse_floor")) {
    prior <- switch(prior_name,uniform=rep(1/17,17),truth=psim_true(cfg),sparse_floor=psim_floor(c(rep(0,8),1,rep(0,8)),.001))
    tol <- if(L==1L) cfg$l1_tol else cfg$inner_tol
    native_time <- system.time(a <- psim_fit(g,prior,L,cfg,tol))["elapsed"]
    fast_time <- system.time(b <- fast_slider_fit_cpp(st$gram,st$xy,st$yy,st$n,prior,L,2000L,tol))["elapsed"]
    errors <- c(alpha=max(abs(a$alpha-b$alpha)),mu=max(abs(a$mu-b$mu)),mud=max(abs(a$mu_delta-b$mu_delta)),
      V=max(abs(a$V-b$V)),sigma=abs(a$sigma2-b$sigma2),counts=max(abs(a$delta_prior_counts-b$delta_prior_counts)),
      objective=abs(tail(a$elbo,1)-tail(b$elbo,1)))
    rows[[length(rows)+1]] <- data.frame(gene=i,L,prior=prior_name,native_seconds=unname(native_time),fast_seconds=unname(fast_time),
      stats_seconds=unname(stats_time),native_niter=a$niter,fast_niter=b$niter,t(errors))
    if(any(errors>1e-6) || a$niter!=b$niter || !b$converged) {
      print(tail(rows,1)); stop("Fast/native mismatch")
    }
  }
  cat("Matched gene",i,"/24\n");flush.console()
}
tab <- do.call(rbind,rows)
write.csv(tab,"experiments/slider_prior_recovery_sim_2026-12-01/fast_validation.csv",row.names=FALSE)
print(aggregate(cbind(native_seconds,fast_seconds)~L,tab,mean))
cat("PASS: 144 native/fast fits agree in iterations, posterior moments/counts, variances and ELBO within 1e-6.\n")
