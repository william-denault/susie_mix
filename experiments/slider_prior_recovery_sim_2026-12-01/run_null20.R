# RStudio: Source this file. Same experiment, with exactly 20% null genes.
# Keep beside run_fast.R, run_simulation.R and fast_slider.cpp.
.src <- vapply(sys.frames(),function(f) if(is.null(f$ofile)) "" else f$ofile, "")
.src <- .src[nzchar(.src)]
if(!length(.src)) .src <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
null_dir <- if(length(.src)) dirname(normalizePath(tail(.src,1),winslash="/")) else getwd()
.old_fast_option <- getOption("prior_recovery.fast_run")
options(prior_recovery.fast_run=FALSE)
source(file.path(null_dir,"run_fast.R"))
options(prior_recovery.fast_run=.old_fast_option)
CONFIG$null_fraction <- .20
CONFIG$null_seed <- 20261203L
set.seed(CONFIG$null_seed)
CONFIG$null_gene_ids <- sort(sample.int(CONFIG$n_genes,round(CONFIG$null_fraction*CONFIG$n_genes)))
CONFIG$output_dir <- file.path(null_dir,"results_18000_null20")

# Preserve the original genotypes, causal draws and random errors for pairing.
# For selected null genes remove the genetic signal and set error variance to 1.
psim_gene <- function(i,cfg) {
  g <- psim_gene_original(i,cfg)
  is_null <- i %in% cfg$null_gene_ids
  if(is_null) {
    z <- g$X[,g$truth$snp,drop=FALSE]
    z <- z+sweep(1*(z==1),2,g$truth$delta,`*`)
    signal <- drop(scale(z) %*% g$truth$beta_standardized)
    g$y <- (g$y-signal)/sqrt(1-g$design$target_pve)
    g$truth <- g$truth[FALSE,,drop=FALSE]
    g$design$n_causal <- 0L
    g$design$target_pve <- 0
    g$design$genetic_variance <- 0
    g$design$noise_variance <- var(g$y)
    g$design$phenotype_variance <- var(g$y)
  }
  g$design$is_null <- is_null
  g$fast_stats <- fast_slider_stats_cpp(g$X,g$y)
  g
}
if(isTRUE(getOption("prior_recovery.null_run",TRUE))) prior_recovery_null20 <- psim_run(CONFIG)
