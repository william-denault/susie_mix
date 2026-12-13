# RCC entry: Rscript --vanilla SCRIPT PROJECT TASK (1-8).
# Tasks 1/2 summarize each new scan; 3-8 compare all six pairs of four scans.
a<-commandArgs(TRUE);stopifnot(length(a)==2L)
project<-normalizePath(a[1],winslash="/",mustWork=TRUE);task<-as.integer(a[2])
stopifnot(task%in%1:8)
Sys.setenv(SUSIE_MIX_PROJECT_DIR=project)
code<-file.path(project,"script/analysis_slider_npmle_unimod_reuse100_20261206")
for(f in c("settings.R","common.R","scan_core.R","slide_prior_em_utils.R","fit_helpers.R","worker.R"))source(file.path(code,"scan",f))
ns_settings$project_dir<-project;s<-ns_resolve(ns_settings);m<-ns_model(s)
ns_load_environment(s,analysis=TRUE)
gate<-readRDS(file.path(s$output_root,"SCAN_COMPLETE.rds"))
stopifnot(isTRUE(gate$complete),identical(gate$run_id,m$run_id),gate$n_genes==s$expected_genes)
if(task<=2L) {
  method<-c("npmle","unimodal")[task];Sys.setenv(NS_METHOD=method,NS_BASELINE="0")
  stages<-c("01_summarize_delta.R","02_summarize_cross_tissue.R","04_explore_summaries.R","06_plot_clustered_correlations.R",
    "03_summarize_comparisons.R","07_summarize_agreement.R","08_explore_agreement.R","05_plot_cases.R")
  problems<-list()
  for(f in stages) {
    Sys.setenv(NS_BASELINE=if(substr(f,1,2)%in%c("03","05","07","08"))"1"else"0")
    message("Analysis ",method," / ",f)
    e<-tryCatch({sys.source(file.path(code,f),envir=new.env(parent=globalenv()));NULL},error=identity)
    if(inherits(e,"error")) {
      problems[[length(problems)+1L]]<-data.frame(script=f,error=conditionMessage(e))
      message("Stage failed (remaining stages will be attempted): ",conditionMessage(e))
    }
    gc(FALSE)
  }
  ns_csv(if(length(problems))do.call(rbind,problems)else data.frame(script=character(),error=character()),file.path(s$summary_root,method,"analysis_stage_errors.csv"))
  if(length(problems))stop("Some summary stages failed; inspect analysis_stage_errors.csv. Resubmission reuses existing checkpoints.")
  writeLines("All analysis stages completed; inspect per-fit and plot audit CSVs.",file.path(s$summary_root,method,"ANALYSIS_COMPLETE.txt"))
} else {
  source(file.path(code,"slider_em_utils.R"));source(file.path(code,"prior_sensitivity_functions.R"))
  runs<-list(npmle=list(root=file.path(s$output_root,"npmle"),it=1L,label="Bootstrap mean NPMLE"),
    unimodal=list(root=file.path(s$output_root,"unimodal"),it=1L,label="Bootstrap mean unimodal at zero"),
    smooth001=list(root=s$smooth_root,it=1L,label="Smooth initialization: iteration 001"),
    em025=list(root=s$em_root,it=s$em_iteration,label="Stopped EM: iteration 025"))
  pair<-combn(names(runs),2,simplify=FALSE)[[task-2L]];x<-runs[[pair[1]]];y<-runs[[pair[2]]]
  cfg<-list(project_dir=project,root_a=x$root,iteration_a=x$it,root_b=y$root,iteration_b=y$it,
    label_a=x$label,label_b=y$label,output_dir=file.path(s$summary_root,"prior_sensitivity",paste(pair,collapse="_vs_")),
    tissues=NULL,cs_purity_min=NULL,converged_only=FALSE,pip_threshold=.5,top_snps_per_pair=5L,
    plot_zero_tol=s$plot_zero_tol,lfsr_threshold=s$lfsr_threshold,resume=TRUE,publish_every_genes=250L,display_plots=FALSE,
    extraction_cache=file.path(s$summary_root,"prior_sensitivity","extracted"))
  ans<-ps_run(cfg)
  if(any(grepl("invalid_fit:|file.*error",paste(ans$tables$audit$status_a,ans$tables$audit$status_b))))
    warning("Some pairs failed extraction; inspect audit.csv.")
  writeLines("Compared the available matched files; inspect input_inventory.csv and audit.csv for missing older fits.",file.path(cfg$output_dir,"ANALYSIS_COMPLETE.txt"))
}
ns_csv(data.frame(run_id=m$run_id,job_id=Sys.getenv("SLURM_JOB_ID"),task=task,complete=TRUE),
  file.path(s$output_root,"scheduler",sprintf("analysis_%d_complete.csv",task)))
