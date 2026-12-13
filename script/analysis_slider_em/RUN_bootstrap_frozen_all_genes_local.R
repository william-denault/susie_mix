# LOCAL RSTUDIO: open this script and click Source.
# This bootstraps ONLY the ALL-GENE Adipose example, using frozen likelihoods.
# Both methods use the SAME sampled genes within each replicate.

# RUN SETTINGS --------------------------------------------------------------
project_dir <- "C:/Document/Serieux/Travail/Data_analysis_and_papers/susie_mix"
input_file <- file.path(project_dir, "temp_frozen_prior/likelihoods/tissue_001.rds")
n_boot <- 100L
update_every <- 10L
zero_pseudocount <- 2L     # Fixed in every fit; pseudo-observations are NOT resampled.
conf_level <- 0.95        # Pointwise percentile intervals for each prior weight.
seed <- 20261203L
plot_zero_tol <- 1e-3     # Display only: dots below this, triangles otherwise.
show_plots <- interactive()
output_dir <- NULL        # New output folder. For resume, paste the printed folder.
retry_failed <- TRUE      # Resume retries failed fits on the SAME resampled genes.

# No p-value filter; no CS filter; no gene refitting or variance optimization.
# Packages, if needed:
# install.packages(c("mixsqp", "ggplot2"), repos="https://cloud.r-project.org")

# ANALYSIS ------------------------------------------------------------------
frozen_bootstrap_result <- local({
  if (.Platform$OS.type=="windows" && nzchar(Sys.getenv("LOCALAPPDATA"))) {
    minor <- paste(R.version$major, strsplit(R.version$minor, ".", fixed=TRUE)[[1]][1], sep=".")
    lib <- file.path(Sys.getenv("LOCALAPPDATA"), "R/win-library", minor)
    if (dir.exists(lib)) .libPaths(unique(c(.libPaths(), lib)))
  }
  required <- c("mixsqp", "ggplot2")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing)) stop("Run this in the RStudio Console, then Source again:\n",
    'install.packages(c("mixsqp", "ggplot2"), repos="https://cloud.r-project.org")', call.=FALSE)
  if (utils::packageVersion("ggplot2") < "3.4.0") stop("Please update ggplot2 to version 3.4.0 or later.")
  code_files <- file.path(project_dir, "script/analysis_slider_em", c(
    "frozen_refit_cached/helpers.R", "frozen_refit_cached/optimizer.R", "frozen_bootstrap_local/bootstrap.R"))
  if (!all(file.exists(code_files))) stop("Missing supporting scripts:\n",
    paste(code_files[!file.exists(code_files)], collapse="\n"), call.=FALSE)
  engine <- new.env(parent=globalenv())
  for (file in code_files) sys.source(file, envir=engine)
  result <- engine$bootstrap_frozen_all_genes(input_file=input_file, project_dir=project_dir,
    code_files=code_files, n_boot=n_boot, update_every=update_every, zero_pseudocount=zero_pseudocount,
    conf_level=conf_level, seed=seed, plot_zero_tol=plot_zero_tol, output_dir=output_dir,
    show_plots=show_plots, retry_failed=retry_failed)
  print(result$counts, row.names=FALSE)
  print(result$metrics, row.names=FALSE, digits=4)
  message("RStudio object: frozen_bootstrap_result")
  result
})
