# Recheck/refine only rejected mixture fits, using saved likelihood matrices.
# The original scan, original mixsqp folder and previously accepted fits are preserved.
# Reference: https://github.com/stephenslab/mixsqp/blob/master/src/mixsqp.cpp

slider_mixture_check <- function(L, weights) {
  bad <- list(valid = FALSE, gap = Inf, complementarity = Inf,
              old_residual = Inf, inactive_gain = Inf, objective = -Inf,
              gradient = rep(NA_real_, ncol(L)))
  if (length(weights) != ncol(L) || any(!is.finite(weights)) ||
      any(weights < 0) || abs(sum(weights) - 1) > 1e-8) return(bad)
  q <- drop(L %*% weights)
  if (any(!is.finite(q)) || any(q <= 0)) return(bad)
  g <- colMeans(L / q)
  # For the mean log likelihood on the simplex, g'w = 1 and
  # max(g) - g'w bounds the improvement possible over all simplex weights.
  # Include EVERY column, even if its fitted weight is zero.
  lambda <- sum(weights * g)
  list(valid = TRUE, gap = max(0, g - lambda),
       complementarity = max(abs(weights * (g - lambda))),
       old_residual = max(0, g - 1, abs(g[weights > 1e-8] - 1)),
       inactive_gain = max(c(0, g[weights <= 1e-8] - lambda)),
       objective = mean(log(q)), gradient = g)
}

slider_check_passes <- function(check, tolerance = 1e-5) {
  isTRUE(check$valid) && check$gap < tolerance && check$complementarity < tolerance
}

plot_checked_slider_weights <- function(weights, ncol = 4L) {
  counts <- unique(weights[c("tissue", "lead_type", "n_genes")])
  tissues <- unique(as.character(weights$tissue))
  labels <- setNames(vapply(tissues, function(tissue) {
    d <- counts[counts$tissue == tissue, , drop = FALSE]
    paste0(tissue, "\n", paste(paste0(d$lead_type, ": n=", d$n_genes), collapse = "; "))
  }, character(1)), tissues)
  ggplot2::ggplot(weights, ggplot2::aes(delta, weight, fill = lead_type)) +
    ggplot2::geom_vline(xintercept = seq(-1, 1, length.out = 17),
                        linetype = "dashed", colour = "grey72", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        colour = "grey40", linewidth = 0.4) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.11),
                      width = 0.105, na.rm = TRUE) +
    ggplot2::facet_wrap(~ tissue, ncol = ncol,
                        labeller = ggplot2::as_labeller(labels)) +
    ggplot2::scale_x_continuous(breaks = seq(-1, 1, 0.5)) +
    ggplot2::scale_y_continuous(labels = function(x) paste0(round(100*x), "%")) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::scale_fill_manual(values = c(add = "#0072B2", slider = "#D55E00"),
      labels = c(add = "Additive-p lead", slider = "Slider-BF lead")) +
    ggplot2::labs(x = "Delta", y = "Estimated mixture weight", fill = "Lead selection",
      title = "mixsqp estimates of the slider distribution",
      caption = paste0("Dashed guides mark all 17 delta values. Delta: -1 recessive, 0 additive, +1 dominant.\n",
                       "Only accepted fits are plotted; see diagnostics for empty or failed groups.")) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 9), legend.position = "bottom")
}

repair_slider_mixsqp <- function(previous_dir, outdir = paste0(previous_dir, "_checked"),
                                  facet_columns = 4L) {
  for (package in c("mixsqp", "ggplot2"))
    if (!requireNamespace(package, quietly = TRUE)) stop("Missing R package: ", package)
  if (normalizePath(previous_dir, mustWork = TRUE) == normalizePath(outdir, mustWork = FALSE))
    stop("Choose a different output directory; original estimates must be preserved.")
  saved <- readRDS(file.path(previous_dir, "mixsqp_fits.rds"))
  weights <- readRDS(file.path(previous_dir, "mixsqp_weights.rds"))
  diagnostics <- read.csv(file.path(previous_dir, "mixsqp_diagnostics.csv"),
                           stringsAsFactors = FALSE)
  original_weights <- weights
  original_fits <- saved$fits
  if (length(saved$fits) != nrow(diagnostics) || anyNA(diagnostics$accepted))
    stop("Saved fit/diagnostic dimensions disagree.")
  helper <- new.env(parent = globalenv())
  source(file.path(saved$results, "likelihood_helpers.R"), local = helper)
  diagnostics$previous_kkt_residual <- diagnostics$kkt_residual
  diagnostics$check_type <- "original_check_preserved"
  for (name in c("full_grid_gap", "weighted_complementarity", "max_weight_change"))
    diagnostics[[name]] <- NA_real_
  audits <- components <- list()
  for (i in which(!diagnostics$accepted & diagnostics$n_genes > 0)) {
    item <- saved$fits[[i]]
    if (!identical(item$tissue, diagnostics$tissue[i]) ||
        !identical(item$lead_type, diagnostics$lead_type[i])) stop("Fit identity mismatch.")
    x <- helper$read_slider_likelihoods(saved$results, item$tissue, item$lead_type,
                                        p_cutoff = item$p_cutoff)
    if (!identical(x$row_metadata$row_id, item$row_ids) || nrow(x$log_L) != item$n_genes ||
        !identical(x$delta_grid, item$delta_grid) || any(!is.finite(x$log_L)))
      stop("Likelihood rows/grid differ from the original fit; refusing to mix analyses.")
    L <- exp(sweep(x$log_L, 1, apply(x$log_L, 1, max), "-"))
    old <- item$fit
    old_check <- slider_mixture_check(L, old$x)
    record <- function(label, fit, check) {
      solver_status <- if (inherits(fit, "error")) conditionMessage(fit) else fit$status
      if (is.null(solver_status)) solver_status <- "no solver output"
      audits[[length(audits) + 1L]] <<- data.frame(tissue = item$tissue,
        lead_type = item$lead_type, attempt = label,
        solver_status = solver_status,
        old_residual = check$old_residual, full_grid_gap = check$gap,
        weighted_complementarity = check$complementarity,
        inactive_gain = check$inactive_gain, mean_scaled_loglik = check$objective,
        passes_full_grid_check = slider_check_passes(check), stringsAsFactors = FALSE)
      if (isTRUE(check$valid)) components[[length(components) + 1L]] <<- data.frame(
        tissue = item$tissue, lead_type = item$lead_type, attempt = label,
        delta = x$delta_grid, weight = fit$x, gradient = check$gradient,
        gradient_minus_one = check$gradient - 1)
    }
    record("original", old, old_check)
    message(sprintf("%s / %s: original residual %.3g; full-grid gap %.3g; weighted residual %.3g",
      item$tissue, item$lead_type, old_check$old_residual, old_check$gap, old_check$complementarity))
    best <- old
    best_check <- old_check
    solver_converged <- function(fit) !inherits(fit, "error") &&
      isTRUE(grepl("^converged", fit$status, ignore.case = TRUE))
    good <- function(fit, check) solver_converged(fit) && slider_check_passes(check)
    attempts <- list()
    # Reuse the old weights if the global certificate already passes. Otherwise
    # retry only this small mixture fit, with smaller solver tolerances and no
    # automatic clipping of small positive weights. The likelihood is unchanged.
    if (!good(best, best_check)) {
      control <- list(tol.svd = 0, eps = 0, verbose = FALSE,
        convtol.sqp = 1e-12, convtol.activeset = 1e-14,
        zero.threshold.solution = 0, zero.threshold.searchdir = 1e-14,
        maxiter.sqp = 5000L, maxiter.activeset = 200L, numiter.em = 25L)
      starts <- list(uniform = rep(1/ncol(L), ncol(L)))
      if (old_check$valid) starts <- c(list(warm = (old$x + 1e-6)/sum(old$x + 1e-6)), starts)
      for (name in names(starts)) {
        message("  Retrying mixture optimization from ", name, " start ...")
        fit <- tryCatch(mixsqp::mixsqp(x$log_L, log = TRUE, x0 = starts[[name]],
                                      control = control), error = identity)
        check <- slider_mixture_check(L, if (inherits(fit, "error")) NULL else fit$x)
        attempts[[name]] <- list(fit = fit, check = check, control = control)
        record(name, fit, check)
        if (good(fit, check) && check$objective >= old_check$objective - 1e-10) {
          best <- fit
          best_check <- check
          break
        }
      }
    }
    accepted <- good(best, best_check)
    ii <- which(weights$tissue == item$tissue & weights$lead_type == item$lead_type)
    if (length(ii) != length(x$delta_grid) ||
        !identical(as.numeric(weights$delta[ii]), as.numeric(x$delta_grid))) stop("Weight grid mismatch.")
    status <- if (accepted) "converged; full-grid check passed" else "NOT ACCEPTED: full-grid check still failed"
    if (accepted) weights$weight[ii] <- best$x
    weights$status[ii] <- status
    saved$fits[[i]]$fit <- best
    saved$fits[[i]]$accepted <- accepted
    saved$fits[[i]]$repair_attempts <- attempts
    saved$fits[[i]]$full_grid_check <- best_check
    diagnostics$accepted[i] <- accepted
    diagnostics$status[i] <- status
    diagnostics$check_type[i] <- "full_grid_gap_and_weighted_complementarity"
    diagnostics$kkt_residual[i] <- max(best_check$gap, best_check$complementarity)
    diagnostics$full_grid_gap[i] <- best_check$gap
    diagnostics$weighted_complementarity[i] <- best_check$complementarity
    if (old_check$valid) diagnostics$max_weight_change[i] <- max(abs(best$x - old$x))
    message("  ", status)
  }
  # Previously accepted results are copied, never refitted or normalized here.
  retained <- which(vapply(original_fits, function(f) isTRUE(f$accepted), logical(1)))
  for (i in retained) {
    item <- original_fits[[i]]
    ii <- weights$tissue == item$tissue & weights$lead_type == item$lead_type
    stopifnot(identical(saved$fits[[i]], item),
              identical(weights[ii, , drop = FALSE], original_weights[ii, , drop = FALSE]))
  }
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(weights, file.path(outdir, "mixsqp_weights.rds"))
  write.csv(weights, file.path(outdir, "mixsqp_weights.csv"), row.names = FALSE)
  write.csv(diagnostics, file.path(outdir, "mixsqp_diagnostics.csv"), row.names = FALSE)
  saved$repair <- list(previous_dir = previous_dir, tolerance = 1e-5,
    check = "full-grid mean-log-likelihood gap and weighted complementarity",
    session = sessionInfo())
  saveRDS(saved, file.path(outdir, "mixsqp_fits.rds"))
  if (length(audits)) write.csv(do.call(rbind, audits),
                               file.path(outdir, "repair_attempts.csv"), row.names = FALSE)
  if (length(components)) write.csv(do.call(rbind, components),
                                   file.path(outdir, "repair_component_checks.csv"), row.names = FALSE)
  p <- plot_checked_slider_weights(weights, ncol = facet_columns) +
    ggplot2::labs(subtitle = if (is.null(saved$p_cutoff)) "All available lead SNPs; no p-value filter" else
      paste0("Selected SNP's additive p-value < ", format(saved$p_cutoff, scientific = TRUE)))
  height <- max(4.5, 2.2 * ceiling(length(unique(weights$tissue))/facet_columns) + 1.5)
  for (extension in c("pdf", "png"))
    ggplot2::ggsave(file.path(outdir, paste0("mixsqp_weights_by_tissue.", extension)),
                    p, width = 14, height = height, dpi = 160, limitsize = FALSE)
  print(p)
  message("Saved checked estimates and 17-guide plots to: ", outdir)
  if (any(!diagnostics$accepted & diagnostics$n_genes > 0))
    warning("Some fits still fail the check; see repair_attempts.csv. They remain unplotted.")
  invisible(list(weights = weights, diagnostics = diagnostics, plot = p))
}

# SETTINGS: this uses the p < 1e-5 run shown in your log.
# To load functions without running: options(slider_mixsqp_repair.run = FALSE).
if (isTRUE(getOption("slider_mixsqp_repair.run", TRUE))) {
  root <- paste0("/project2/mstephens/wdenault/susie_mix/initialization_attempt/",
                 "repair_memory_2026-11-18")
  previous_dir <- file.path(root, "mixsqp/p_lt_1e-05")
  mixsqp_checked <- repair_slider_mixsqp(previous_dir)
}
