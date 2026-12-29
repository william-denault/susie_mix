library(mixsqp)
library(ggplot2)

plot_mixsqp_threshold <- function(p_cutoff = 1e-5, root = paste0(
  "/project2/mstephens/wdenault/susie_mix/initialization_attempt/",
  "repair_memory_2026-11-18")) {

  if (!is.null(p_cutoff) && (length(p_cutoff) != 1L ||
      !is.finite(p_cutoff) || p_cutoff <= 0 || p_cutoff > 1))
    stop("Use NULL or a p-value threshold in (0, 1].")
  results <- file.path(root, "reports/full/likelihoods")
  if (!file.exists(file.path(results, "tissue_index.csv")))
    stop("The completed likelihood export was not found: ", results)
  helper <- new.env(parent = globalenv())
  source(file.path(results, "likelihood_helpers.R"), local = helper)
  index <- read.csv(file.path(results, "tissue_index.csv"), stringsAsFactors = FALSE)
  tag <- if (is.null(p_cutoff)) "unfiltered" else
    paste0("p_lt_", format(p_cutoff, scientific = TRUE, trim = TRUE))
  outdir <- file.path(root, "mixsqp_thresholds", tag)

  # Check all grid points, including those with zero fitted weight.
  fit_one <- function(logL) {
    L <- exp(sweep(logL, 1, apply(logL, 1, max), "-"))
    uniform <- rep(1/ncol(L), ncol(L))
    start <- uniform
    attempts <- list()
    for (attempt in 1:3) {
      control <- list(tol.svd = 0, eps = 0, verbose = FALSE)
      if (attempt > 1) control <- c(control, list(
        convtol.sqp = 1e-12, convtol.activeset = 1e-14,
        zero.threshold.solution = 0, zero.threshold.searchdir = 1e-14,
        maxiter.sqp = 5000L, maxiter.activeset = 200L, numiter.em = 25L))
      if (attempt == 3) start <- uniform
      fit <- tryCatch(mixsqp::mixsqp(logL, log = TRUE, x0 = start,
                                     control = control), error = identity)
      gap <- complementarity <- Inf
      accepted <- FALSE
      status <- if (inherits(fit, "error")) conditionMessage(fit) else fit$status
      if (!inherits(fit, "error")) {
        w <- fit$x
        valid <- length(w) == ncol(L) && all(is.finite(w)) &&
          all(w >= 0) && abs(sum(w) - 1) < 1e-8
        if (valid) {
          q <- drop(L %*% w)
          if (all(is.finite(q)) && all(q > 0)) {
            g <- colMeans(L / q)
            lambda <- sum(w * g)
            gap <- max(0, g - lambda)
            complementarity <- max(abs(w * (g - lambda)))
            accepted <- isTRUE(grepl("^converged", status)) &&
              gap < 1e-5 && complementarity < 1e-5
          }
          start <- (w + 1e-6)/sum(w + 1e-6) # Starting point only.
        }
      }
      attempts[[attempt]] <- list(fit = fit, gap = gap,
        complementarity = complementarity, accepted = accepted)
      if (accepted) break
    }
    list(fit = fit, accepted = accepted, status = status,
         gap = gap, complementarity = complementarity, attempts = attempts)
  }

  weight_rows <- diagnostic_rows <- fits <- vector("list", nrow(index))
  for (i in seq_len(nrow(index))) {
    x <- helper$read_slider_likelihoods(results, index$tissue[i],
      index$lead_type[i], p_cutoff = p_cutoff)
    n <- nrow(x$log_L)
    if (ncol(x$log_L) != 17L || length(x$delta_grid) != 17L ||
        any(!is.finite(x$log_L))) stop("Invalid likelihood matrix.")
    message(sprintf("[%d/%d] %s / %s: %d genes", i, nrow(index),
                    x$tissue, x$lead_type, n))
    answer <- if (n > 0) fit_one(x$log_L) else list(
      fit = NULL, accepted = FALSE, status = "No SNPs pass the filter",
      gap = NA_real_, complementarity = NA_real_, attempts = list())
    weight_rows[[i]] <- data.frame(tissue = x$tissue, lead_type = x$lead_type,
      delta = x$delta_grid, weight = if (answer$accepted) answer$fit$x else NA_real_,
      n_genes = n, accepted = answer$accepted)
    diagnostic_rows[[i]] <- data.frame(tissue = x$tissue, lead_type = x$lead_type,
      n_genes = n, accepted = answer$accepted, full_grid_gap = answer$gap,
      weighted_complementarity = answer$complementarity, status = answer$status)
    fits[[i]] <- list(tissue = x$tissue, lead_type = x$lead_type,
      delta_grid = x$delta_grid, row_ids = x$row_metadata$row_id, result = answer)
  }
  weights <- do.call(rbind, weight_rows)
  diagnostics <- do.call(rbind, diagnostic_rows)

  counts <- unique(weights[c("tissue", "lead_type", "n_genes")])
  tissues <- unique(weights$tissue)
  labels <- setNames(vapply(tissues, function(t) {
    d <- counts[counts$tissue == t, ]
    paste0(t, "\n", paste(paste0(d$lead_type, ": n=", d$n_genes), collapse = "; "))
  }, character(1)), tissues)
  subtitle <- if (is.null(p_cutoff)) "No p-value filter" else
    paste("Selected SNP's additive p-value <", format(p_cutoff, scientific = TRUE))
  p <- ggplot(weights, aes(delta, weight, fill = lead_type)) +
    geom_vline(xintercept = seq(-1, 1, length.out = 17),
               linetype = "dashed", colour = "grey72", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_col(position = position_dodge(width = 0.11), width = 0.105, na.rm = TRUE) +
    facet_wrap(~ tissue, ncol = 4, labeller = as_labeller(labels)) +
    scale_x_continuous(breaks = seq(-1, 1, 0.5)) +
    scale_y_continuous(labels = function(z) paste0(round(100*z), "%")) +
    coord_cartesian(ylim = c(0, 1)) +
    scale_fill_manual(values = c(add = "#0072B2", slider = "#D55E00"),
      labels = c(add = "Additive-p lead", slider = "Slider-BF lead")) +
    labs(title = "mixsqp estimates of the slider distribution", subtitle = subtitle,
      x = "Delta", y = "Estimated mixture weight", fill = "Lead selection",
      caption = "Dashed guides mark the 17 delta values. Empty or rejected fits are listed in diagnostics.") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          legend.position = "bottom", strip.text = element_text(size = 9))

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(weights, file.path(outdir, "mixsqp_weights.rds"))
  write.csv(weights, file.path(outdir, "mixsqp_weights.csv"), row.names = FALSE)
  write.csv(diagnostics, file.path(outdir, "mixsqp_diagnostics.csv"), row.names = FALSE)
  saveRDS(list(p_cutoff = p_cutoff, results = results, fits = fits, session = sessionInfo()),
          file.path(outdir, "mixsqp_fits.rds"))
  height <- max(4.5, 2.2 * ceiling(length(tissues)/4) + 1.5)
  for (ext in c("pdf", "png"))
    ggsave(file.path(outdir, paste0("mixsqp_by_tissue.", ext)), plot = p,
           width = 14, height = height, dpi = 160, limitsize = FALSE)
  print(p)
  if (any(!diagnostics$accepted)) {
    print(diagnostics[!diagnostics$accepted, ], row.names = FALSE)
    warning("Some groups are empty or rejected; see the printed diagnostics.")
  }
  message("Saved to: ", outdir)
  invisible(list(plot = p, weights = weights, diagnostics = diagnostics, outdir = outdir))
}

# Change this threshold, then run. NULL keeps all available lead SNPs.
if (isTRUE(getOption("slider_threshold.run", TRUE))) {
  p_cutoff <- 1e-5
  result <- plot_mixsqp_threshold(p_cutoff)
}
