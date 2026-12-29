# Run after the repaired full scan has published reports/full/likelihoods/.
# Fits mixture weights from the 17 likelihood columns, separately for each
# tissue and lead type. No gene refitting and no blending with another prior.
# Package reference: https://stephenslab.github.io/mixsqp/reference/mixsqp.html

plot_slider_mixsqp <- function(weights, ncol = 4L) {
  counts <- unique(weights[c("tissue", "lead_type", "n_genes")])
  tissues <- unique(as.character(weights$tissue))
  labels <- setNames(vapply(tissues, function(tissue) {
    d <- counts[counts$tissue == tissue, , drop = FALSE]
    paste0(tissue, "\n", paste(paste0(d$lead_type, ": n=", d$n_genes), collapse = "; "))
  }, character(1)), tissues)
  ggplot2::ggplot(weights, ggplot2::aes(delta, weight, fill = lead_type)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.11),
                      width = 0.105, na.rm = TRUE) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
    ggplot2::facet_wrap(~ tissue, ncol = ncol,
                        labeller = ggplot2::as_labeller(labels)) +
    ggplot2::scale_x_continuous(breaks = seq(-1, 1, 0.5)) +
    ggplot2::scale_y_continuous(labels = function(x) paste0(round(100*x), "%")) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::scale_fill_manual(values = c(add = "#0072B2", slider = "#D55E00"),
                               labels = c(add = "Additive-p lead", slider = "Slider-BF lead")) +
    ggplot2::labs(x = "Delta", y = "Estimated mixture weight", fill = "Lead selection",
                  title = "mixsqp estimates of the slider distribution",
                  caption = "Delta: -1 recessive, 0 additive, +1 dominant (globally minor allele).\nOnly accepted fits are plotted; see diagnostics for empty or failed groups.") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = 9),
                   legend.position = "bottom")
}

fit_slider_mixsqp <- function(results, outdir, p_cutoff = 1e-6, facet_columns = 4L) {
  for (package in c("mixsqp", "ggplot2")) {
    if (!requireNamespace(package, quietly = TRUE))
      stop("Missing R package: ", package, ". Install it in your R library first.")
  }
  if (!is.null(p_cutoff) &&
      (length(p_cutoff) != 1L || !is.finite(p_cutoff) || p_cutoff <= 0 || p_cutoff > 1))
    stop("p_cutoff must be NULL or a single number in (0, 1].")
  index_path <- file.path(results, "tissue_index.csv")
  helper_path <- file.path(results, "likelihood_helpers.R")
  if (!file.exists(index_path) || !file.exists(helper_path))
    stop("The repaired likelihood export is not available yet: ", results)
  helper <- new.env(parent = globalenv())
  source(helper_path, local = helper)
  index <- read.csv(index_path, stringsAsFactors = FALSE)
  if (!nrow(index) || anyDuplicated(index[c("tissue", "lead_type")]))
    stop("Invalid tissue index.")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  weight_rows <- diagnostic_rows <- fits <- vector("list", nrow(index))
  cutoff_value <- if (is.null(p_cutoff)) NA_real_ else p_cutoff
  for (i in seq_len(nrow(index))) {
    x <- helper$read_slider_likelihoods(results, index$tissue[i], index$lead_type[i],
                                        p_cutoff = p_cutoff)
    n <- nrow(x$log_L)
    if (ncol(x$log_L) != 17L || length(x$delta_grid) != 17L ||
        any(!is.finite(x$log_L))) stop("Invalid likelihood matrix: ", index$rds[i])
    message(sprintf("[%d/%d] %s / %s: %d genes", i, nrow(index),
                    index$tissue[i], index$lead_type[i], n))
    weights <- rep(NA_real_, 17L)
    fit <- NULL
    status <- "no rows after filtering"
    kkt <- NA_real_
    accepted <- FALSE
    if (n > 0L) {
      # log=TRUE performs stable row scaling. tol.svd=0 uses the full matrix;
      # eps=0 does not add an offset to the likelihood. x is the raw solution.
      fit <- tryCatch(mixsqp::mixsqp(x$log_L, log = TRUE,
        control = list(tol.svd = 0, eps = 0, verbose = FALSE)), error = identity)
      if (inherits(fit, "error")) {
        status <- paste("ERROR:", conditionMessage(fit))
      } else {
        status <- fit$status
        valid <- length(fit$x) == 17L && all(is.finite(fit$x)) &&
          all(fit$x >= 0) && abs(sum(fit$x) - 1) < 1e-6
        if (valid) {
          L <- exp(sweep(x$log_L, 1, apply(x$log_L, 1, max), "-"))
          mixture <- drop(L %*% fit$x)
          if (all(is.finite(mixture)) && all(mixture > 0)) {
            gradient <- colMeans(L / mixture)
            kkt <- max(0, gradient - 1, abs(gradient[fit$x > 1e-8] - 1))
            accepted <- grepl("^converged", status, ignore.case = TRUE) && kkt < 1e-5
          }
        }
        if (accepted) weights <- fit$x else status <- paste("NOT ACCEPTED:", status)
      }
    }
    # Keep diagnostics and the returned solver object, including failed fits.
    fits[[i]] <- list(tissue = x$tissue, lead_type = x$lead_type, delta_grid = x$delta_grid,
      n_genes = n, row_ids = x$row_metadata$row_id, p_cutoff = p_cutoff,
      source_rds = file.path(results, index$rds[i]), fit = fit, accepted = accepted)
    weight_rows[[i]] <- data.frame(tissue = x$tissue, lead_type = x$lead_type,
      delta = x$delta_grid, weight = weights, n_genes = n, p_cutoff = cutoff_value,
      status = status, stringsAsFactors = FALSE)
    diagnostic_rows[[i]] <- data.frame(tissue = x$tissue, lead_type = x$lead_type,
      n_available = index$n_rows[i], n_genes = n, p_cutoff = cutoff_value,
      accepted = accepted, kkt_residual = kkt, status = status, stringsAsFactors = FALSE)
  }
  weights <- do.call(rbind, weight_rows)
  diagnostics <- do.call(rbind, diagnostic_rows)
  write.csv(weights, file.path(outdir, "mixsqp_weights.csv"), row.names = FALSE)
  saveRDS(weights, file.path(outdir, "mixsqp_weights.rds"))
  write.csv(diagnostics, file.path(outdir, "mixsqp_diagnostics.csv"), row.names = FALSE)
  saveRDS(list(fits = fits, results = results, p_cutoff = p_cutoff,
              control = list(tol.svd = 0, eps = 0), session = sessionInfo()),
          file.path(outdir, "mixsqp_fits.rds"))
  if (!any(diagnostics$accepted))
    stop("No accepted fits. See mixsqp_diagnostics.csv in ", outdir)
  p <- plot_slider_mixsqp(weights, ncol = facet_columns) +
    ggplot2::labs(subtitle = if (is.null(p_cutoff)) "All available lead SNPs; no p-value filter" else
      paste0("Selected SNP's additive p-value < ", format(p_cutoff, scientific = TRUE)))
  height <- max(4.5, 2.2 * ceiling(length(unique(weights$tissue))/facet_columns) + 1.5)
  for (extension in c("pdf", "png"))
    ggplot2::ggsave(file.path(outdir, paste0("mixsqp_weights_by_tissue.", extension)),
                    p, width = 14, height = height, dpi = 160, limitsize = FALSE)
  print(p)
  message("Saved estimates, diagnostics and plots to: ", outdir)
  if (any(!diagnostics$accepted))
    warning("Some tissue/lead groups have no accepted fit. See mixsqp_diagnostics.csv.")
  invisible(list(weights = weights, diagnostics = diagnostics, plot = p))
}

# SETTINGS: edit these, then source this script in RStudio.
# To load only the functions: options(slider_mixsqp.run = FALSE) before source().
if (isTRUE(getOption("slider_mixsqp.run", TRUE))) {
  root <- paste0("/project2/mstephens/wdenault/susie_mix/initialization_attempt/",
                 "repair_memory_2026-11-18")
  results <- file.path(root, "reports/full/likelihoods")
  p_cutoff <- 1e-6  # NULL = no p-value filter; or e.g. 1e-8.
  tag <- if (is.null(p_cutoff)) "unfiltered" else
    paste0("p_lt_", format(p_cutoff, scientific = TRUE, trim = TRUE))
  outdir <- file.path(root, "mixsqp", tag)
  mixsqp_result <- fit_slider_mixsqp(results, outdir, p_cutoff = p_cutoff)
}
