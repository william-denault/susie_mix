.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6", "C:/Users/willi/AppData/Local/R/win-library/4.5", .libPaths()))
options(prior_recovery.run=FALSE)
source("experiments/slider_prior_recovery_sim_2026-12-01/run_simulation.R")
cfg <- CONFIG; cfg$n_genes <- 120L; cfg$n_updates <- 4L; cfg$workers <- 4L
cfg$plot_every <- 2L; cfg$display_plots <- FALSE
cfg$output_dir <- Sys.getenv("PSIM_TEST_DIR",file.path("tmp",paste0("prior_recovery_validation_",format(Sys.time(),"%Y%m%d_%H%M%S"))))
truth <- psim_true(cfg)
stopifnot(all(truth>0),sum(truth)==1,truth[9]==.5,abs(sum(truth[1:8])-.2)<1e-12)
g <- psim_gene(1L,cfg); st <- psim_stats(g)
stopifnot(identical(g,psim_gene(1L,cfg)),abs(g$design$genetic_variance-g$design$target_pve)<1e-12)
f <- susieRSlidePrior::susie(X=g$X,y=g$y,L=1,standardize=FALSE,min_obs=5,
  delta_grid=psim_grid(),delta_prior=truth,estimate_prior_variance=FALSE,
  estimate_residual_variance=FALSE,scaled_prior_variance=.2,residual_variance=.8,
  coverage=NULL,tol=1e-8,max_iter=100)
ell <- psim_likelihood(st,st$y,f$sigma2,f$V)
posterior <- exp(ell+log(truth)-psim_lse(ell+log(truth)))
stopifnot(max(abs(posterior-colSums(matrix(f$alpha_delta[1,,],nrow=ncol(g$X)))))<1e-8)
f <- psim_fit(g,truth,4L,cfg,cfg$inner_tol)
contribution <- st$X %*% t(f$alpha*f$mu)+st$H %*% t(f$alpha*f$mu_delta)
stopifnot(max(abs(rowSums(contribution)-(f$fitted-mean(f$fitted))))<1e-7)
# A categorical likelihood has a known unrestricted and monotone optimum.
counts <- c(1:8,30,8:1)
ll <- matrix(-80,nrow=sum(counts),ncol=17)
ll[cbind(seq_len(nrow(ll)),rep(1:17,counts))] <- 0
for(u in c(FALSE,TRUE)) stopifnot(max(abs(psim_mix(ll,u)$prior-counts/sum(counts)))<1e-6)
result <- psim_run(cfg)
stopifnot(result$complete,nrow(result$design)==120L,result$completed_updates==4L,
  nrow(result$diagnostics_multi)==240L,
  all(result$design$n_causal %in% 1:4), all(result$design$target_pve>=.15 & result$design$target_pve<=.25),
  all(vapply(result$priors,function(p) all(is.finite(p)) && all(p>=0) && abs(sum(p)-1)<1e-8,logical(1))))
for(method in names(result$starts)) {
  checkpoints <- lapply(1:4,function(b) readRDS(file.path(cfg$output_dir,"checkpoints",sprintf("multi_%03d.rds",b))))
  S <- 4*result$starts[[method]]; allC <- rep(0,17)
  for(b in 1:4) {
    C <- Reduce(`+`,lapply(checkpoints[[b]]$results,function(z) z$methods[[method]]$counts))
    S <- .2*S+.8*C/30; allC <- allC+C
    stopifnot(max(abs(S/sum(S)-result$trajectories[[method]][b,]))<1e-12)
  }
  stopifnot(max(abs(allC/sum(allC)-result$priors[[paste0(method,": Pooled")]]))<1e-12)
}
again <- psim_run(cfg)
stopifnot(identical(result$priors,again$priors),identical(result$history,again$history))
cat("PASS: native fixed-variance likelihood equivalence, component predictions, known mixture optimum,\n",
  "paired native simulations, rho/count updates, pooled counts, resume reproducibility, and plots.\n",cfg$output_dir,"\n")
