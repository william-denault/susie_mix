source(file.path(slider_analysis_dir,"scan/settings.R"),local=TRUE)
source(file.path(slider_analysis_dir,"scan/common.R"),local=TRUE)
ns_settings$project_dir<-slider_project
ns_config<-ns_resolve(ns_settings)
ns_method<-Sys.getenv("NS_METHOD","npmle")
if(!ns_method%in%c("npmle","unimodal"))stop("NS_METHOD must be npmle or unimodal.")
slider_settings<-list(project_dir=ns_config$project_dir,iteration="iteration_001",
  results_root=file.path(ns_config$output_root,ns_method),baseline_dir=ns_config$baseline_dir,
  summary_root=file.path(ns_config$summary_root,ns_method),high_purity=.5,lfsr_threshold=.05,
  resume=TRUE,refresh_inputs=FALSE,publish_every_genes=100L,publish_every_seconds=300,tissues=NULL,
  datadir=readRDS(file.path(ns_config$output_root,"manifest.rds"))$ready$datadir,
  prior_file=file.path(ns_config$output_root,ns_method,"priors.csv"),slider_library=Sys.getenv("SLIDER_R_LIBRARY",""),
  exclude_forced=FALSE,association_threshold=NULL,expression_plots=ns_config$expression_plots,
  max_cases=Inf,regression_max_iter=ns_config$max_iter,regression_tol=ns_config$tol,cis_window=5e5,min_maf_plink=0,
  min_maf=.05,hwe_thresh=1e-8,min_n_rec=5L)
