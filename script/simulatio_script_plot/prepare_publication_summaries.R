# Cache summaries derived from the requested raw checkpoints, never from the
# previous publication snapshots. Changes to inputs or aggregation code rebuild.
prepare_publication_summaries <- function(project_dir, input_dir, summary_dir,
                                           rebuild = FALSE, checkpoint_parts = NULL) {
  input_dir <- normalizePath(input_dir, winslash = "/", mustWork = TRUE)
  files <- sort(list.files(input_dir, pattern = "\\.RData$", full.names = TRUE))
  if (!length(files)) stop("No raw .RData checkpoints found in: ", input_dir)
  script_dir <- file.path(project_dir, "script/simulatio_script_plot")
  source(file.path(script_dir, "simulation_design.R"), local = TRUE)
  info <- sim_parse_checkpoints(files)
  if (any(info$n != 500L | info$fit_L != 10L))
    stop("The publication input directory must contain n=500, fitted-L=10 checkpoints.")
  stat <- file.info(files)
  code <- file.path(script_dir, c("prepare_publication_summaries.R",
    "rebuild_publication_summaries.R", "simulation_design.R",
    "simulation_plot_helpers.R", "simulation_metric_helpers.R"))
  signature <- list(input_dir = input_dir,
    files = data.frame(file = basename(files), bytes = unname(stat$size),
                       modified = as.numeric(stat$mtime), row.names = NULL),
    code_md5 = tools::md5sum(code))
  paths <- file.path(summary_dir, c("metric_summary.csv", "roc_counts.rds",
                                   "pip_calibration_seed_counts.rds"))
  manifest_path <- file.path(summary_dir, "checkpoint_sources.rds")
  if (!rebuild && file.exists(manifest_path) && all(file.exists(paths))) {
    saved <- readRDS(manifest_path)
    if (identical(saved$signature, signature) &&
        identical(saved$summary_md5, tools::md5sum(paths))) {
      message("Reusing verified summaries from: ", input_dir)
      return(normalizePath(summary_dir, winslash = "/", mustWork = TRUE))
    }
  }
  source(file.path(script_dir, "rebuild_publication_summaries.R"), local = TRUE)
  message("Rebuilding summaries from ", length(files), " raw checkpoints in: ", input_dir)
  if (is.null(checkpoint_parts)) {
    rebuild_publication_summaries(project_dir, input_dir, summary_dir)
  } else {
    combine_publication_summary_parts(project_dir, input_dir, summary_dir, checkpoint_parts)
  }
  after <- file.info(files)
  if (!identical(unname(stat$size), unname(after$size)) ||
      !identical(as.numeric(stat$mtime), as.numeric(after$mtime)) ||
      !identical(files, sort(list.files(input_dir, pattern = "\\.RData$", full.names = TRUE))))
    stop("Raw checkpoints changed during aggregation; run again after inputs are stable.")
  if (!all(file.exists(paths))) stop("Summary rebuild did not produce all required files.")
  saveRDS(list(signature = signature, summary_md5 = tools::md5sum(paths)), manifest_path)
  normalizePath(summary_dir, winslash = "/", mustWork = TRUE)
}
