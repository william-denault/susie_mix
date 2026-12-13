# RStudio: Source this file for the flat-middle prior with 20% null genes.
# Keep beside run_null20.R, run_fast.R, run_simulation.R and fast_slider.cpp.
.flat_src <- vapply(sys.frames(),function(f) if(is.null(f$ofile)) "" else f$ofile, "")
.flat_src <- .flat_src[nzchar(.flat_src)]
if(!length(.flat_src)) .flat_src <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
flat_dir <- if(length(.flat_src)) dirname(normalizePath(tail(.flat_src,1),winslash="/")) else getwd()
.old_null_option <- getOption("prior_recovery.null_run")
options(prior_recovery.null_run=FALSE)
source(file.path(flat_dir,"run_null20.R"))
options(prior_recovery.null_run=.old_null_option)
CONFIG$truth_shape <- "flat_middle_2026-12-02"
CONFIG$truth_probabilities <- c(.010,.0125,.0175,.020,.025,.035,.060,
                               .175,.175,.175,.175,
                               .035,.025,.020,.0175,.0125,.010)
CONFIG$p_zero <- CONFIG$truth_probabilities[9]
CONFIG$left_tail_mass <- sum(CONFIG$truth_probabilities[1:8])
CONFIG$output_dir <- file.path(flat_dir,"results_18000_flat_middle_null20")
psim_true <- function(cfg) {
  p <- cfg$truth_probabilities
  stopifnot(length(p)==17L,all(is.finite(p)),all(p>0),abs(sum(p)-1)<1e-12,
    all(diff(p[1:9])>=0),all(diff(p[9:17])<=0),
    all(p[8:11]==.175),all(p[c(1,17)]==.01))
  p
}
if(isTRUE(getOption("prior_recovery.flat_run",TRUE))) prior_recovery_flat_middle <- psim_run(CONFIG)
