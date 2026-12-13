source(file.path(slider_analysis_dir,"settings.R"),local=TRUE)
if(length(slider_cli_args)>2L)stop("Usage: Rscript SCRIPT [PROJECT_DIR] [ITERATION]")
if(length(slider_cli_args)>=1L)slider_settings$project_dir<-slider_cli_args[1]
if(length(slider_cli_args)>=2L)slider_settings$iteration<-slider_cli_args[2]
for(f in c("slider_em_utils.R","checkpoint_utils.R","summary_functions.R"))source(file.path(slider_analysis_dir,f),local=TRUE)
slider_context<-sem_context(slider_settings)
# Single-scan output paths do not need an extra iteration folder in summaries.
slider_context$output_dir<-slider_settings$summary_root
slider_context$plot_dir<-file.path(slider_context$output_dir,"plot")
ns_primary_summary<-slider_context$output_dir
if(identical(Sys.getenv("NS_BASELINE","0"),"1")) {
  slider_context$output_dir<-file.path(ns_primary_summary,"vs_susie1.0")
  slider_context$plot_dir<-file.path(slider_context$output_dir,"plot")
  ns_load_summary_original<-sem_load_summary
  sem_load_summary<-function(s,name,required=TRUE) {
    if(name%in%c("delta_summary","cross_tissue_summary")) {
      s$output_dir<-dirname(s$output_dir);s$plot_dir<-file.path(s$output_dir,"plot")
    }
    ns_load_summary_original(s,name,required)
  }
}
