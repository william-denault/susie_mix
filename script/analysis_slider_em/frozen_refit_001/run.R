# RStudio: edit settings.R, then Source this file. RCC: use the bundled job.
.fr_src<-vapply(sys.frames(),function(f)if(is.null(f$ofile))""else f$ofile,"")
.fr_src<-.fr_src[nzchar(.fr_src)]
if(!length(.fr_src)).fr_src<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
fr_code_dir<-if(length(.fr_src))dirname(normalizePath(tail(.fr_src,1),winslash="/"))else getwd()
source(file.path(fr_code_dir,"settings.R"))
fr_args<-if(sys.nframe()==0L)commandArgs(TRUE)else character()
if(length(fr_args)>2L)stop("Usage: Rscript run.R [PROJECT_DIR] [OUTPUT_DIR]")
if(length(fr_args)>=1L)frozen_settings$project_dir<-fr_args[1]
if(length(fr_args)>=2L)frozen_settings$output_dir<-fr_args[2]
frozen_settings$code_dir<-fr_code_dir
source(file.path(fr_code_dir,"support/slider_em_utils.R"))
source(file.path(fr_code_dir,"support/frozen_prior_refit_functions.R"))
source(file.path(fr_code_dir,"pipeline.R"))
if(isTRUE(getOption("frozen_001.run",TRUE)))frozen_001_result<-fr_run(frozen_settings)
