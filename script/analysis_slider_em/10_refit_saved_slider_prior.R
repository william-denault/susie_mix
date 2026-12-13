# RStudio: edit SETTINGS then Source. Reads full saved per-gene fits; no gene refit.
# Keep slider_em_utils.R and frozen_prior_refit_functions.R beside this file.
SETTINGS <- list(
  project_dir=Sys.getenv("SUSIE_MIX_PROJECT_DIR",if(dir.exists("script/analysis_slider_em"))getwd()else "/project2/mstephens/wdenault/susie_mix"),
  results_root="results_slide_prior_smooth_em_2026-11-19",
  iteration=1L,
  output_dir=file.path("summary_slider_em",paste0("saved_coordinate_refit_001_",format(Sys.time(),"%Y%m%d_%H%M%S"))),
  tissues=NULL,
  converged_only=FALSE, # Includes finite iteration-cap fits, explicitly audited.
  zero_pseudocount=0L,  # 0 matches the simulation; set 10 to add 10*log(pi_zero).
  display_plots=interactive()
)
.files<-vapply(sys.frames(),function(f)if(is.null(f$ofile))""else f$ofile,"")
.files<-.files[nzchar(.files)]
if(!length(.files)).files<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
.code<-if(length(.files))dirname(normalizePath(tail(.files,1),winslash="/"))else file.path(SETTINGS$project_dir,"script/analysis_slider_em")
source(file.path(.code,"slider_em_utils.R"))
source(file.path(.code,"frozen_prior_refit_functions.R"))
if(isTRUE(getOption("frozen_prior_refit.run",TRUE))) frozen_prior_refit_result<-fpr_run(SETTINGS)
