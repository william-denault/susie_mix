# Run after 01. Select all changed 1-vs-1 leads and all additive-1/slider-2 cases.
slider_cli_args <- if (sys.nframe() == 0L) commandArgs(TRUE) else character()
slider_project <- if (length(slider_cli_args)) slider_cli_args[1] else Sys.getenv("SUSIE_MIX_PROJECT_DIR",
  if (dir.exists("script/analysis_slider_npmle_unimod_reuse100_20261206")) getwd() else "/project2/mstephens/wdenault/susie_mix")
slider_analysis_dir <- file.path(slider_project, "script/analysis_slider_npmle_unimod_reuse100_20261206")
source(file.path(slider_analysis_dir, "bootstrap.R"), local = TRUE)
comparison_summary <- sem_comparisons(slider_context)
message("Saved comparison_summary and compact case data in ", slider_context$output_dir)
