options(slider_experiment.run = FALSE)
.libPaths(c('C:/Users/willi/AppData/Local/R/win-library/4.6', .libPaths()))
base <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/experiments_squarem_minibatch'
out <- 'C:/Document/Serieux/Travail/Data_analysis_and_papers/susie_mix/tmp/slider_implementation_audit'
source(file.path(out, 'experiment_source.R'))
saved <- readRDS(file.path(out, 'original_comparison.rds'))
sim <- list(config=saved$config,genes=readRDS(file.path(out,'original_genes.rds')))
cfg <- saved$config; cfg$workers <- 1L; cfg$output_dir <- out
genes <- sim$genes
cat('Saved settings\n'); print(cfg)
stopifnot(identical(genes, simulate_slider_genes(cfg)))
cat('Reproduced saved simulation exactly.\n')
anchors <- lapply(genes, fit_slider_gene, prior = saved$initial_priors$uniform, config = cfg)
saveRDS(anchors, file.path(out, 'anchors.rds'))
eval <- make_slider_evaluator(genes, anchors, cfg)
rows <- list()
for (nm in c('uniform', 'truth', names(saved$fits))) {
  w <- switch(nm, uniform = saved$initial_priors$uniform, truth = saved$true_prior,
              saved$fits[[nm]]$prior)
  a <- eval(w)
  rows[[nm]] <- data.frame(prior = nm, elbo = a$objective, residual = a$residual,
    count_mass = sum(a$counts), p0 = w[9], mapped_p0 = a$next_prior[9],
    l1 = sum(abs(w - saved$true_prior)))
  cat(nm, 'ELBO', a$objective, 'residual', a$residual, 'p0', w[9], '\n')
}
write.csv(do.call(rbind,rows), file.path(out,'reevaluation.csv'), row.names=FALSE)

# Independent Gaussian integration for a single-effect fit with fixed variances.
# This calculation does not call the package's posterior/count routines.
g <- genes[[1]]; w <- saved$initial_priors$step; V <- .13; sigma2 <- .8
f <- susieRSlidePrior::susie(g$X,g$y,L=1,delta_grid=DELTA_GRID,delta_prior=w,
  standardize=FALSE,estimate_prior_variance=FALSE,scaled_prior_variance=V/var(g$y),
  residual_variance=sigma2,estimate_residual_variance=FALSE,min_obs=5,
  max_iter=100,tol=1e-10,coverage=NULL)
V <- f$V[1]
xc <- scale(g$X,center=TRUE,scale=FALSE)
hc <- scale(1*(g$X==1),center=TRUE,scale=FALSE); yc <- g$y-mean(g$y)
logbf <- sapply(DELTA_GRID,function(d) {
  z <- xc+d*hc; ss <- colSums(z*z); tt <- drop(crossprod(z,yc))
  -.5*log1p(V*ss/sigma2)+.5*V*tt^2/(sigma2*(sigma2+V*ss))
})
logmass <- sweep(logbf,2,log(w),'+')-log(ncol(g$X))
mass <- exp(logmass-max(logmass)); joint <- mass/sum(mass)
exact_log_evidence <- -length(yc)/2*log(2*pi*sigma2)-sum(yc^2)/(2*sigma2)+
  max(logmass)+log(sum(mass))
checks <- data.frame(check=c('single_effect_joint_posterior_max_error',
                             'single_effect_counts_max_error','single_effect_elbo_error'),
  error=c(max(abs(joint-f$alpha_delta[1,,])),
          max(abs(colSums(joint)-slider_counts(f,w))),
          abs(exact_log_evidence-tail(f$elbo,1))))
print(checks); stopifnot(all(checks$error < 1e-8))
write.csv(checks,file.path(out,'analytic_checks.csv'),row.names=FALSE)

# Approximate local slider precision with known causal SNPs; account for all
# four unknown additive coefficients and the other three slider coefficients.
precision <- do.call(rbind,lapply(genes,function(g) {
  X <- g$X[,g$causal$index,drop=FALSE]; H <- 1*(X==1)
  Z <- X+sweep(H,2,g$causal$delta,'*')
  raw_beta <- g$causal$beta_standardized/apply(Z,2,sd)
  jacobian <- cbind(1,Z,sweep(H,2,raw_beta,'*'))
  covariance <- (1-cfg$pve)*solve(crossprod(jacobian))
  data.frame(gene=g$id,delta=g$causal$delta,raw_beta=raw_beta,
             local_se_delta=sqrt(diag(covariance)[6:9]))
}))
print(summary(precision$local_se_delta))
write.csv(precision,file.path(out,'slider_precision.csv'),row.names=FALSE)

# Confirm saved records describe the returned probabilities and paired batches.
for (f in saved$fits) {
  stopifnot(max(abs(tail(f$weights$probability,17)-f$prior))<1e-12)
  stopifnot(abs(tail(f$history$l1_truth,1)-sum(abs(f$prior-saved$true_prior)))<1e-12)
}
stopifnot(identical(saved$fits$Online_EM_uniform$batches[c('size','rho','genes')],
                    saved$fits$Online_EM_step$batches[c('size','rho','genes')]))
saveRDS(list(config=cfg, reevaluation=rows, checks=checks, precision=precision),
        file.path(out,'audit.rds'))
cat('PASS: exact simulation, saved summaries, paired batches, independent one-effect integration.\n')
