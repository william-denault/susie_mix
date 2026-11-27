# Run after 03. Edit settings.R; expression_plots=FALSE skips GTEx and refitting.
slider_cli_args <- if (sys.nframe() == 0L) commandArgs(TRUE) else character()
slider_project <- if (length(slider_cli_args)) slider_cli_args[1] else Sys.getenv("SUSIE_MIX_PROJECT_DIR",
  if (dir.exists("script/analysis_slider_em")) getwd() else "/project2/mstephens/wdenault/susie_mix")
slider_analysis_dir <- file.path(slider_project, "script/analysis_slider_em")
source(file.path(slider_analysis_dir, "bootstrap.R"), local = TRUE)
source(file.path(slider_analysis_dir, "plot_functions.R"), local = TRUE)
source(file.path(slider_analysis_dir, "expression_functions.R"), local = TRUE)
plot_audit <- sem_plot_cases(slider_context)
