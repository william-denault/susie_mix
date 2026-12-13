# RStudio: Source this file for the validated sufficient-statistic backend.
# Keep run_simulation.R and fast_slider.cpp in the same directory.
# Needs Rcpp, RcppArmadillo and a working C++ compiler (Rtools on Windows).
.source_files <- vapply(sys.frames(),function(f) if(is.null(f$ofile)) "" else f$ofile, "")
.source_files <- .source_files[nzchar(.source_files)]
if(!length(.source_files)) .source_files <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
psim_dir <- if(length(.source_files)) dirname(normalizePath(tail(.source_files,1),winslash="/")) else getwd()
old_option <- getOption("prior_recovery.run")
options(prior_recovery.run=FALSE)
source(file.path(psim_dir,"run_simulation.R"))
options(prior_recovery.run=old_option)
CONFIG$backend <- "validated_sufficient_statistics"
CONFIG$fast_cpp <- file.path(psim_dir,"fast_slider.cpp")
CONFIG$fast_cache <- file.path(psim_dir,"compiled_cache")
CONFIG$output_dir <- file.path(psim_dir,"results_18000_fast")
CONFIG$display_plots <- interactive()
Rcpp::sourceCpp(CONFIG$fast_cpp,cacheDir=CONFIG$fast_cache)

psim_gene_original <- psim_gene
psim_gene <- function(i,cfg) {
  g <- psim_gene_original(i,cfg)
  g$fast_stats <- fast_slider_stats_cpp(g$X,g$y)
  g
}
psim_fit <- function(gene,prior,L,cfg,tol) {
  st <- gene$fast_stats
  if(is.null(st)) st <- fast_slider_stats_cpp(gene$X,gene$y)
  # Cold-start continuation is computed in a single compiled loop, avoiding
  # loss of sufficient statistics. Same stopping test and 2,000-iteration budget.
  f <- fast_slider_fit_cpp(st$gram,st$xy,st$yy,st$n,prior,L,cfg$retry_max_iter,tol)
  f$V <- as.numeric(f$V)
  if(!isTRUE(f$converged)) stop("Fast fit did not converge.")
  if(any(!is.finite(f$V)) || any(f$V<0) || !is.finite(f$sigma2) || f$sigma2<=0) stop("Invalid fast variance.")
  attr(f,"retried") <- f$niter>cfg$max_iter; attr(f,"warnings") <- character()
  f
}
if(isTRUE(getOption("prior_recovery.fast_run",TRUE))) prior_recovery_result <- psim_run(CONFIG)
