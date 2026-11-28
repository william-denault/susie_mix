# Loaded by the numbered entry scripts. slider_cli_args is set by the caller.
source(file.path(slider_analysis_dir, "settings.R"), local = TRUE)
if (length(slider_cli_args) > 2L) stop("Usage: Rscript SCRIPT [PROJECT_DIR] [ITERATION]")
if (length(slider_cli_args) >= 1L) slider_settings$project_dir <- slider_cli_args[1]
if (length(slider_cli_args) >= 2L) slider_settings$iteration <- slider_cli_args[2]
source(file.path(slider_analysis_dir, "slider_em_utils.R"), local = TRUE)
source(file.path(slider_analysis_dir, "checkpoint_utils.R"), local = TRUE)
source(file.path(slider_analysis_dir, "summary_functions.R"), local = TRUE)
slider_context <- sem_context(slider_settings)
