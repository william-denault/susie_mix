# RStudio/RCC: Source this file. Same experiment with exactly 50% null genes.
# Null means no causal QTL; it does not force a particular credible-set count.
.null50_src<-vapply(sys.frames(),function(f)if(is.null(f$ofile))""else f$ofile,"")
.null50_src<-.null50_src[nzchar(.null50_src)]
if(!length(.null50_src)).null50_src<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
null50_dir<-if(length(.null50_src))dirname(normalizePath(tail(.null50_src,1),winslash="/"))else getwd()
.old_filter_option<-getOption("prior_recovery.filter_run")
options(prior_recovery.filter_run=FALSE)
source(file.path(null50_dir,"run_small_tail_filters.R"))
options(prior_recovery.filter_run=.old_filter_option)
CONFIG$null_fraction<-.50
set.seed(CONFIG$null_seed)
CONFIG$null_gene_ids<-sort(sample.int(CONFIG$n_genes,round(CONFIG$null_fraction*CONFIG$n_genes)))
CONFIG$output_dir<-file.path(null50_dir,"results_small_tail_pfilters_null50")
if(isTRUE(getOption("prior_recovery.null50_run",TRUE))) {
  small_tail_null50_result<-psf_run(CONFIG)
  .old_report_option<-getOption("prior_recovery.filter_report")
  options(prior_recovery.filter_report=FALSE)
  source(file.path(null50_dir,"report_small_tail_filters.R"))
  options(prior_recovery.filter_report=.old_report_option)
  psf_report(CONFIG$output_dir)
}
