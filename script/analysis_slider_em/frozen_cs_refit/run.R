# RCC RStudio: edit settings.R, then Source this file.
.hp_src<-vapply(sys.frames(),function(f)if(is.null(f$ofile))""else f$ofile,"")
.hp_src<-.hp_src[nzchar(.hp_src)]
if(!length(.hp_src)).hp_src<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
hp_code_dir<-if(length(.hp_src))dirname(normalizePath(tail(.hp_src,1),winslash="/"))else getwd()
source(file.path(hp_code_dir,"settings.R"))
hp_args<-if(sys.nframe()==0L)commandArgs(TRUE)else character()
if(length(hp_args)>3L)stop("Usage: Rscript run.R [PROJECT] [OUTPUT] [STAGE]")
if(length(hp_args)>=1L)cs_settings$project_dir<-hp_args[1]
if(length(hp_args)>=2L)cs_settings$output_dir<-hp_args[2]
if(length(hp_args)>=3L)cs_settings$stage<-hp_args[3]
cs_settings$code_dir<-hp_code_dir
for(f in c("support/helpers.R","support/optimizer.R","support/bootstrap_engine.R","selection.R","pipeline.R"))
  source(file.path(hp_code_dir,f))
if(isTRUE(getOption("frozen_cs.run",TRUE)))frozen_cs_result<-hp_run(cs_settings)
