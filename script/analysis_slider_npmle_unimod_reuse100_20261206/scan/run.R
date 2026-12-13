a<-commandArgs(TRUE)
if(length(a)<2L)stop("Expected PROJECT COMMAND [method index scratch]")
project<-normalizePath(a[1],winslash="/",mustWork=TRUE)
code<-file.path(project,"script/analysis_slider_npmle_unimod_reuse100_20261206/scan")
for(n in c("settings.R","common.R","scan_core.R","slide_prior_em_utils.R","fit_helpers.R","prepare.R","worker.R","reuse.R"))source(file.path(code,n))
ns_settings$project_dir<-project;s<-ns_resolve(ns_settings)
switch(a[2],prepare=ns_prepare(s),
  worker={stopifnot(length(a)==5L);ns_worker(s,as.integer(a[3]),as.integer(a[4]),a[5])},
  gene={stopifnot(length(a)==5L);ns_single_worker(s,a[3],as.integer(a[4]),a[5])},
  inventory=ns_scheduler_inventory(s),
  check=ns_check_complete(s),stop("Unknown command: ",a[2]))
