args <- commandArgs(TRUE)
bundle <- if(length(args))args[1]else"experiments/slider_l1_initialization/dist/slider_l1_susie_resume_midway3_2026-11-19"
.libPaths(c("tmp/package_restore_source_20261116/library","tmp/slider_prior_impl/library",.libPaths()))
loadNamespace("susieRSlidePrior")
cat("Actual slider package:",getNamespaceInfo("susieRSlidePrior","path"),"\n")
source(file.path(bundle,"l1_core.R"));source(file.path(bundle,"susie_fit.R"))
l1_fit_variances <- function(...)stop("Separate optimizer must NEVER run")
for(seed in 1:12) {
  set.seed(seed+500);n <- 90L;p <- 15L
  X <- matrix(rbinom(n*p,2,.25),n,p);colnames(X) <- paste0("s",1:p)
  y <- (seed%%4)*.4*(X[,1]+.25*(X[,1]==1))+rnorm(n)
  z <- suppressMessages(l1_scan(X,y))
  stopifnot(z$row$fit_converged,is.na(z$row$nuisance_max_gradient),all(is.finite(unlist(z$row[l1_columns("log_BF_")]))))
  # The same slider kernel evaluated at frozen fitted variances agrees with export.
  frozen <- suppressMessages(susieRSlidePrior::susie(X,y,L=1,standardize=FALSE,min_obs=0,
    scaled_prior_variance=z$row$V/var(y),residual_variance=z$row$sigma2,
    estimate_prior_variance=FALSE,estimate_residual_variance=FALSE,
    delta_grid=l1_grid(),delta_prior=rep(1/17,17),max_iter=20,tol=1e-8,coverage=NULL))
  stats <- l1_statistics(X,y);ev <- l1_evaluate(stats,z$row$sigma2,z$row$V)
  expected_lbf <- apply(ev$logBF,1,function(a)l1_lse(a)-log(17))
  stopifnot(max(abs(as.numeric(frozen$lbf_variable)-expected_lbf))<1e-8,
    abs(as.numeric(frozen$lbf)-z$row$lBF_uniform)<1e-8,
    abs(sum(unlist(z$row[l1_columns("delta_prob_")]))-1)<1e-9)
}
# Rare genotype classes retain all deltas (same initialization-scan model).
X[,1] <- rep(c(0,1),length.out=n)
y <- .6*X[,1]+rnorm(n)
rare <- suppressMessages(l1_scan(X,y));stopifnot(rare$row$fit_converged)
short <- suppressWarnings(suppressMessages(susieRSlidePrior::susie(X,y,L=1,standardize=FALSE,min_obs=0,
  estimate_prior_method="EM",max_iter=1,tol=1e-12,coverage=NULL)))
stopifnot(!isTRUE(short$converged))
warm <- suppressMessages(l1_scan(X,y,model_init=short));stopifnot(warm$row$fit_converged,warm$row$fit_warm_retry)
# An unconverged fitter result is never converted to a valid likelihood row.
e <- new.env(parent=globalenv());sys.source(file.path(bundle,"susie_fit.R"),e)
e$do.call <- function(...)short
failure <- tryCatch(e$l1_scan(X,y),error=identity)
short$call <- NULL
stopifnot(inherits(failure,"l1_susie_failure"),identical(failure$fit,short))
cat("PASS: real slider L=1 fits; 12 frozen-kernel export checks; no separate optimizer; rare-class handling; warm retry; unconverged-fit rejection.\n")
