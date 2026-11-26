# Run from the repository root after generating plot/sim_plot.
# Compare every plotted table with the preserved publication inputs, plus Figure 1.
# Writes a report; never changes or deletes reference figures/data.
local({
  root <- normalizePath(".", winslash = "/", mustWork = TRUE)
  scripts <- file.path(root, "script/simulatio_script_plot")
  output <- file.path(root, "plot/sim_plot")
  source(file.path(scripts, "simulation_plot_helpers.R"), local = TRUE)
  source(file.path(scripts, "publication_plot_helpers.R"), local = TRUE)
  reference <- read_publication_simulation_data(file.path(root, "publication_plots/input_data"))
  rebuilt <- read_publication_simulation_data(file.path(output, "summary_cache"))
  reports <- list()
  canonical <- function(x) {
    if (!is.data.frame(x)) return(x)
    keys <- intersect(c("scenario", "pve", "K", "method", "threshold", "bin"), names(x))
    if (length(keys) && nrow(x)) x <- x[do.call(order, unname(x[keys])), , drop = FALSE]
    rownames(x) <- NULL
    x
  }
  compare <- function(name, actual, expected) {
    actual <- canonical(actual); expected <- canonical(expected)
    result <- all.equal(actual, expected, tolerance = 1e-12)
    max_diff <- NA_real_
    if (is.data.frame(actual) && is.data.frame(expected) &&
        identical(dim(actual), dim(expected)) && identical(names(actual), names(expected))) {
      numeric_cols <- names(actual)[vapply(actual, is.numeric, logical(1))]
      diffs <- unlist(lapply(numeric_cols, function(n) abs(actual[[n]] - expected[[n]])))
      finite <- diffs[is.finite(diffs)]
      max_diff <- if (length(finite)) max(finite) else 0
    }
    reports[[length(reports) + 1L]] <<- data.frame(
      comparison = name, passed = isTRUE(result), max_absolute_difference = max_diff,
      detail = if (isTRUE(result)) "Match at tolerance 1e-12" else paste(result, collapse = "; "))
  }
  for (field in c("metrics", "curves", "pooled_curves", "calibration", "pooled_calibration"))
    compare(paste0("publication_", field), rebuilt[[field]], reference[[field]])
  old_main <- readRDS(file.path(root, "publication_plots/figures/figure1/main_simulations_data.rds"))
  new_main <- readRDS(file.path(output, "figure1/main_simulations_data.rds"))
  for (field in setdiff(union(names(old_main), names(new_main)), "source_md5"))
    compare(paste0("figure1_", field), new_main[[field]], old_main[[field]])
  report <- do.call(rbind, reports)
  write.csv(report, file.path(output, "data_equivalence.csv"), row.names = FALSE)
  print(report[c("comparison", "passed", "max_absolute_difference")], row.names = FALSE)
  if (!all(report$passed)) stop("Regenerated data differ; see plot/sim_plot/data_equivalence.csv")
  cat("PASS: all publication tables and Figure 1 data/settings match the previous publication workflow.\n")
})
