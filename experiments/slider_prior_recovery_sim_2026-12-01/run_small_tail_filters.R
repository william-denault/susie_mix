# RStudio: Source for L1 and frozen-likelihood refits; NO minibatch EM.
.filter_src<-vapply(sys.frames(),function(f)if(is.null(f$ofile))""else f$ofile,"")
.filter_src<-.filter_src[nzchar(.filter_src)]
if(!length(.filter_src)).filter_src<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
filter_dir<-if(length(.filter_src))dirname(normalizePath(tail(.filter_src,1),winslash="/"))else getwd()
.old_flat_option<-getOption("prior_recovery.flat_run")
options(prior_recovery.flat_run=FALSE)
source(file.path(filter_dir,"run_flat_middle.R"))
options(prior_recovery.flat_run=.old_flat_option)
CONFIG$truth_shape<-"small_tails_plateau_filtering_2026-12-02"
CONFIG$truth_probabilities[-(8:11)]<-CONFIG$truth_probabilities[-(8:11)]*.1
CONFIG$truth_probabilities[8:11]<-(1-sum(CONFIG$truth_probabilities[-(8:11)]))/4
CONFIG$p_zero<-CONFIG$truth_probabilities[9];CONFIG$left_tail_mass<-sum(CONFIG$truth_probabilities[1:8])
CONFIG$rho<-CONFIG$n_updates<-CONFIG$average_last<-CONFIG$plot_every<-CONFIG$batch_seed<-NULL
CONFIG$chunk_size<-300L;CONFIG$chunk_seed<-20261202L
CONFIG$p_cutoffs<-c(1e-2,1e-4,1e-6);CONFIG$filter_direction<-"keep_below"
CONFIG$output_dir<-file.path(filter_dir,"results_small_tail_pfilters")
psim_true<-function(cfg) {
  p<-cfg$truth_probabilities
  stopifnot(length(p)==17,all(p>0),abs(sum(p)-1)<1e-12,all(abs(p[8:11]-.2425)<1e-12),
    all(abs(p[c(1,17)]-.001)<1e-12),all(diff(p[1:9])>=0),all(diff(p[9:17])<=0))
  p
}
source(file.path(filter_dir,"small_tail_filter_functions.R"))
if(isTRUE(getOption("prior_recovery.filter_run",TRUE))) {
  small_tail_filter_result<-psf_run(CONFIG)
  source(file.path(filter_dir,"report_small_tail_filters.R"))
}
