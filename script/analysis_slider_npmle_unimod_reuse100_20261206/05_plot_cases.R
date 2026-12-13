# Plot available 03 cases, including partial summaries. expression_plots=FALSE skips GTEx/refitting.

# EDIT THIS before running: colour slider dots when lfsr is strictly below this value.
case_lfsr_threshold <- 0.05                 # For example: 0.05, 0.10 or 0.20.

slider_cli_args <- if (sys.nframe() == 0L) commandArgs(TRUE) else character()
slider_project <- if (length(slider_cli_args)) slider_cli_args[1] else Sys.getenv("SUSIE_MIX_PROJECT_DIR",
  if (dir.exists("script/analysis_slider_npmle_unimod_reuse100_20261206")) getwd() else "/project2/mstephens/wdenault/susie_mix")
slider_analysis_dir <- file.path(slider_project, "script/analysis_slider_npmle_unimod_reuse100_20261206")
source(file.path(slider_analysis_dir, "bootstrap.R"), local = TRUE)
source(file.path(slider_analysis_dir, "plot_functions.R"), local = TRUE)
source(file.path(slider_analysis_dir, "expression_functions.R"), local = TRUE)
# Plot-only setting; does not change or invalidate saved summary checkpoints.
slider_context$case_lfsr_threshold <- case_lfsr_threshold
plot_audit <- sem_plot_cases(slider_context)
