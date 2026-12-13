# Audit, common-matrix control, and 20%-versus-50% comparison after completion.
.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6","C:/Users/willi/AppData/Local/R/win-library/4.5",.libPaths()))
.finish_src<-vapply(sys.frames(),function(f)if(is.null(f$ofile))""else f$ofile,"")
.finish_src<-.finish_src[nzchar(.finish_src)]
if(!length(.finish_src)).finish_src<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
finish_dir<-if(length(.finish_src))dirname(normalizePath(tail(.finish_src,1),winslash="/"))else getwd()
finish_out<-file.path(finish_dir,"results_small_tail_pfilters_null50")
options(prior_recovery.audit_output=finish_out,prior_recovery.control_output=finish_out)
source(file.path(finish_dir,"audit_small_tail_filters.R"))
source(file.path(finish_dir,"common_frozen_filter_control.R"))
source(file.path(finish_dir,"compare_null_fractions.R"))
