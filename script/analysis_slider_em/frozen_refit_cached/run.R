# RStudio: edit settings.R, then Source this file.
.fc_src<-vapply(sys.frames(),function(f)if(is.null(f$ofile))""else f$ofile,"")
.fc_src<-.fc_src[nzchar(.fc_src)]
if(!length(.fc_src)).fc_src<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
fc_code_dir<-if(length(.fc_src))dirname(normalizePath(tail(.fc_src,1),winslash="/"))else getwd()
source(file.path(fc_code_dir,"settings.R"))
fc_args<-if(sys.nframe()==0L)commandArgs(TRUE)else character()
if(length(fc_args)>2L)stop("Usage: Rscript run.R [PROJECT_DIR] [OUTPUT_DIR]")
if(length(fc_args)>=1L)cached_settings$project_dir<-fc_args[1]
if(length(fc_args)>=2L)cached_settings$output_dir<-fc_args[2]
cached_settings$code_dir<-fc_code_dir
source(file.path(fc_code_dir,"helpers.R"))
source(file.path(fc_code_dir,"optimizer.R"))
source(file.path(fc_code_dir,"plots.R"))
source(file.path(fc_code_dir,"pipeline.R"))
if(isTRUE(getOption("frozen_cached.run",TRUE)))frozen_cached_result<-fc_run(cached_settings)
