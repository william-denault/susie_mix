# LOCAL RSTUDIO: open this file, check this RUN block, then click Source.
# Reads saved tissue likelihood matrices; does not re-fit genes or variances.
# Uses the accompanying frozen_refit_cached/ code already in this project.
# If needed, run once in the Console:
# install.packages(c("mixsqp", "ggplot2"), repos="https://cloud.r-project.org")

# RUN SETTINGS --------------------------------------------------------------
project_dir <- "C:/Document/Serieux/Travail/Data_analysis_and_papers/susie_mix"
cache_dir <- file.path(project_dir, "temp_frozen_prior")

include_unfiltered <- TRUE
p_cutoffs <- c(1e-2, 1e-4, 1e-6) # Keep genes with minimum additive p BELOW cutoff.
zero_pseudocount <- 2L          # +2*log(pi_zero), once per tissue in both fits.
plot_zero_tol <- 1e-3           # Display only: dots below this; triangles otherwise.
show_plots <- interactive()    # Show comparisons in the RStudio Plots pane.

output_dir <- NULL             # NULL creates a NEW directory each time.
# To resume, replace NULL with the exact printed output directory.
# Output must be outside cache_dir. Existing raw data are never changed.

# ANALYSIS ------------------------------------------------------------------
frozen_local_result <- local({
  # Some Windows R sessions omit the existing per-user package library. Add
  # only the library for this R major/minor version; never mix R versions.
  if (.Platform$OS.type=="windows" && nzchar(Sys.getenv("LOCALAPPDATA"))) {
    r_minor <- paste(R.version$major, strsplit(R.version$minor, ".", fixed=TRUE)[[1]][1], sep=".")
    user_library <- file.path(Sys.getenv("LOCALAPPDATA"), "R/win-library", r_minor)
    if (dir.exists(user_library)) .libPaths(unique(c(.libPaths(), user_library)))
  }
  required <- c("mixsqp", "ggplot2")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing)) stop(
    "Install missing packages in the RStudio Console, then Source again:\n",
    "install.packages(c(", paste(sprintf('"%s"', missing), collapse=", "),
    "), repos=\"https://cloud.r-project.org\")", call.=FALSE)
  if (utils::packageVersion("ggplot2") < "3.4.0")
    stop("Please update ggplot2 to version 3.4.0 or later.", call.=FALSE)

  project <- normalizePath(project_dir, winslash="/", mustWork=TRUE)
  cache <- normalizePath(cache_dir, winslash="/", mustWork=TRUE)
  code <- file.path(project, "script/analysis_slider_em/frozen_refit_cached")
  scripts <- file.path(code, c("helpers.R", "optimizer.R", "plots.R", "pipeline.R", "settings.R"))
  if (!all(file.exists(scripts))) stop("Missing supporting script(s):\n",
    paste(scripts[!file.exists(scripts)], collapse="\n"), call.=FALSE)
  if (!file.exists(file.path(cache, "manifest.rds")))
    stop("The copied analysis manifest.rds is missing from cache_dir.", call.=FALSE)
  matrices <- sort(list.files(file.path(cache, "likelihoods"),
                              pattern="^tissue_[0-9]+\\.rds$", full.names=TRUE))
  if (!length(matrices)) stop("No tissue likelihood matrices found in cache_dir/likelihoods.", call.=FALSE)
  message("Local input: ", length(matrices), " saved tissue likelihood matrix/matrices in ", cache)
  message("Only these available tissues will be fitted. The current local copy contains Adipose Tissue.")
  message("Component selection: all saved V > 0 effects; no credible-set filter.")

  # Load functions in a private environment so this entry point does not replace
  # objects/functions from other analyses in the user's RStudio workspace.
  engine <- new.env(parent=globalenv())
  for (file in scripts) sys.source(file, envir=engine)
  settings <- engine$cached_settings
  settings$project_dir <- project
  settings$cache_dir <- cache
  settings$input_mode <- "tissue_matrices"
  settings$include_unfiltered <- include_unfiltered
  settings$p_cutoffs <- p_cutoffs
  settings$zero_pseudocount <- zero_pseudocount
  settings$plot_zero_tol <- plot_zero_tol
  settings$code_dir <- code
  settings$display_plots <- FALSE # Display the combined comparison below instead.
  settings$resume <- TRUE

  if (is.null(output_dir)) {
    parent <- file.path(project, "summary_slider_em/frozen_refit_local")
    dir.create(parent, recursive=TRUE, showWarnings=FALSE)
    settings$output_dir <- tempfile(paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"), tmpdir=parent)
  } else {
    stopifnot(is.character(output_dir), length(output_dir)==1L, nzchar(output_dir))
    settings$output_dir <- output_dir
  }

  result <- engine$fc_run(settings)
  out <- result$output_dir
  d <- result$priors
  filters <- names(engine$fc_masks(numeric(), settings))
  pretty_filter <- function(x) {
    if (x=="all_genes") "All genes" else
      paste0("p < ", format(as.numeric(sub("^p_lt_", "", x)), scientific=TRUE, trim=TRUE))
  }

  # Compare all gene filters on identical axes within each tissue.
  plot_dir <- file.path(out, "plots/filter_comparison")
  dir.create(plot_dir, recursive=TRUE, showWarnings=FALSE)
  plot_index <- list()
  for (ti in seq_len(nrow(result$likelihood_index))) {
    tissue <- result$likelihood_index$tissue[ti]
    z <- d[d$tissue==tissue, , drop=FALSE]
    if (!nrow(z)) next
    cc <- result$cohorts[result$cohorts$tissue==tissue, , drop=FALSE]
    panel_labels <- vapply(filters, function(filter) {
      n <- cc$n_genes[match(filter, cc$filter)]
      paste0(pretty_filter(filter), " | ", format(n, big.mark=",", trim=TRUE), " genes")
    }, character(1))
    z$panel <- factor(z$filter, levels=filters, labels=panel_labels)
    z$marker <- ifelse(z$probability < plot_zero_tol, "Below tolerance", "At or above tolerance")
    z$display_probability <- ifelse(z$probability < plot_zero_tol, 0, z$probability)
    p <- ggplot2::ggplot(z, ggplot2::aes(delta, display_probability, color=method, group=method)) +
      ggplot2::geom_vline(xintercept=0, color="grey65", linewidth=.35) +
      ggplot2::geom_line(linewidth=.8) +
      ggplot2::geom_point(ggplot2::aes(shape=marker), size=2) +
      ggplot2::facet_wrap(~panel, ncol=2) +
      ggplot2::scale_color_manual(values=c(NPMLE="#D55E00", Unimodal0="#0072B2"),
        labels=c(NPMLE="NPMLE", Unimodal0="Unimodal at zero")) +
      ggplot2::scale_shape_manual(values=c("Below tolerance"=16, "At or above tolerance"=17), guide="none") +
      ggplot2::scale_x_continuous(breaks=seq(-1, 1, .25)) +
      ggplot2::scale_y_continuous(limits=c(0, max(z$probability)*1.08)) +
      ggplot2::labs(title=paste0(tissue, ": frozen prior estimates"),
        subtitle=paste0(zero_pseudocount, " zero pseudocounts in both methods; all positive-variance components"),
        x="Slider value", y="Prior probability", color=NULL,
        caption=paste0("Dots: probabilities below ", format(plot_zero_tol, scientific=TRUE),
          ", displayed at zero; triangles: otherwise.\nSame axes in all panels. Saved gene fits and variances remain fixed.")) +
      ggplot2::theme_bw(base_size=13) +
      ggplot2::theme(legend.position="bottom", panel.grid.minor=ggplot2::element_blank(),
        plot.caption=ggplot2::element_text(hjust=0))
    destination <- file.path(plot_dir, sprintf("tissue_%03d.png", ti))
    ggplot2::ggsave(destination, p, width=11, height=max(4, 1.5+2.75*ceiling(length(filters)/2)), dpi=160)
    saveRDS(p, file.path(plot_dir, sprintf("tissue_%03d_plot.rds", ti)))
    plot_index[[length(plot_index)+1L]] <- data.frame(tissue=tissue, file=destination)
    if (show_plots) print(p)
  }

  keys <- unique(d[c("tissue", "filter", "method")])
  summary_rows <- lapply(seq_len(nrow(keys)), function(i) {
    key <- keys[i, ];z <- d[d$tissue==key$tissue & d$filter==key$filter & d$method==key$method, ]
    cc <- result$cohorts[result$cohorts$tissue==key$tissue & result$cohorts$filter==key$filter, ]
    sc <- result$scores[result$scores$tissue==key$tissue & result$scores$estimate_filter==key$filter &
                         result$scores$method==key$method & result$scores$evaluation_filter=="all_genes", ]
    data.frame(key, genes_used=cc$n_genes, components_used=cc$n_components,
      zero_percent=100*z$probability[z$delta==0],
      tail_gt_03_percent=100*sum(z$probability[abs(z$delta)>.3]),
      tail_gt_05_percent=100*sum(z$probability[abs(z$delta)>.5]),
      data_loglik_all_genes=sc$data_loglik, penalized_loglik_all_genes=sc$penalized_loglik)
  })
  result$prior_summary <- engine$fc_bind(summary_rows)
  result$comparison_plots <- engine$fc_bind(plot_index)
  engine$fc_write(result$prior_summary, file.path(out, "prior_summary.csv"))
  engine$fc_write(result$comparison_plots, file.path(out, "plots/filter_comparison_index.csv"))
  engine$fc_save(result, file.path(out, "local_result.rds"))
  print(result$prior_summary, row.names=FALSE, digits=4)
  message("\nLOCAL RESULTS: ", out)
  message("Combined comparisons: ", plot_dir)
  message("RStudio object: frozen_local_result")
  message("Scores are frozen conditional likelihood ratios, not full multi-effect marginal likelihoods.")
  result
})
