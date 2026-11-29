# Run on complete or partial output from 07; no rereading original model fits.
keep_tissues <- NULL
converged_only <- FALSE
slider_cli_args <- if (sys.nframe() == 0L) commandArgs(TRUE) else character()
slider_project <- if (length(slider_cli_args)) slider_cli_args[1] else Sys.getenv("SUSIE_MIX_PROJECT_DIR",
  if (dir.exists("script/analysis_slider_em")) getwd() else "/project2/mstephens/wdenault/susie_mix")
slider_analysis_dir <- file.path(slider_project, "script/analysis_slider_em")
source(file.path(slider_analysis_dir, "bootstrap.R"), local = TRUE)
source(file.path(slider_analysis_dir, "plot_functions.R"), local = TRUE)
source(file.path(slider_analysis_dir, "agreement_plot_functions.R"), local = TRUE)
agreement_summary <- sem_load_summary(slider_context, "agreement_summary")
agreement <- sem_explore_agreement(slider_context, agreement_summary, keep_tissues, converged_only)
if (interactive() && !is.null(agreement)) { print(agreement$P_counts); print(agreement$P_tss) }
