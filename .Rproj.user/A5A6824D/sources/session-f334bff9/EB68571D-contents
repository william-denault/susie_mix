# Source this file in RStudio, or run it with Rscript from any directory.
# Read n=500 checkpoints in simulation_results; write plots to plot/sim_plot.
# No simulation results are moved and no models are fitted.

.publication_script_file <- local({
  files <- Filter(function(x) !is.null(x) && length(x) == 1L,
                  lapply(sys.frames(), function(frame) frame$ofile))
  path <- if (length(files)) tail(files, 1L)[[1L]] else {
    arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(arg)) sub("^--file=", "", arg[1]) else NA_character_
  }
  if (!is.na(path) && !file.exists(path) && file.exists(basename(path)))
    path <- basename(path)
  if (!is.na(path)) normalizePath(path, winslash = "/", mustWork = TRUE) else path
})

generate_publication_figures <- function(
    project_dir = if (!is.na(.publication_script_file))
      dirname(dirname(dirname(.publication_script_file))) else getwd(),
    input_dir = file.path(project_dir, "simulation_results"),
    output_dir = file.path(project_dir, "plot/sim_plot"),
    max_causal = 4L,
    rebuild_summaries = FALSE) {
  project_dir <- normalizePath(project_dir, winslash = "/", mustWork = TRUE)
  previous_options <- options(susie.manuscript.autorun = FALSE)
  on.exit(options(previous_options), add = TRUE)
  script_dir <- file.path(project_dir, "script/simulatio_script_plot")
  source(file.path(script_dir, "plot_publication_simulations.R"), local = TRUE)
  source(file.path(script_dir, "main_manuscript_fig1.R"), local = TRUE)
  source(file.path(script_dir, "prepare_publication_summaries.R"), local = TRUE)
  missing <- c("ggplot2", "patchwork")[!vapply(c("ggplot2", "patchwork"),
    requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install the missing packages: install.packages(c(",
    paste(sprintf('"%s"', missing), collapse = ", "), "))")
  summary_dir <- prepare_publication_summaries(project_dir, input_dir,
    file.path(output_dir, "summary_cache"), rebuild = rebuild_summaries)
  panels <- make_publication_simulation_figures(project_dir, summary_dir, output_dir,
                                                max_causal = max_causal)
  figure1 <- make_manuscript_simulation_figure(project_dir, summary_dir,
    output_dir = file.path(output_dir, "figure1"), max_causal = max_causal)
  invisible(list(panels = panels, figure1 = figure1))
}

if (isTRUE(getOption("susie.publication.autorun", TRUE))) {
  publication_figures <- generate_publication_figures()
}
