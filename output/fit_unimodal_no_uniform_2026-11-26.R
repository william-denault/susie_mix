# RCC / RStudio: edit the paths in the RUN block at the bottom, then Source.
# Refit the original two-piece-normal Unimodal model WITHOUT its uniform basis.
# Overlay the exact saved Smooth and Unimodal densities. No EM blend is applied.
# Requires mixsqp and ggplot2; uses the original run's likelihood reader/optimizer.

nu_normal_interval <- function(a, b) {
  n <- max(length(a), length(b)); a <- rep_len(a, n); b <- rep_len(b, n)
  z <- numeric(n); use <- b > a
  right <- use & a >= 0
  z[right] <- pnorm(a[right], lower.tail = FALSE) - pnorm(b[right], lower.tail = FALSE)
  left <- use & !right
  z[left] <- pnorm(b[left]) - pnorm(a[left])
  pmax(z, 0)
}

# One column per component; integration is analytic, including partial grid cells.
nu_mass_matrix <- function(lo, hi, kernels) {
  stopifnot(length(lo) == length(hi), all(lo >= -1), all(hi <= 1), all(hi >= lo))
  B <- matrix(0, length(lo), nrow(kernels))
  for (k in seq_len(nrow(kernels))) {
    if (kernels$component[k] == "uniform") {
      B[, k] <- (hi - lo)/2
    } else {
      stopifnot(kernels$component[k] == "two_piece_normal")
      m <- kernels$mode[k]; sl <- kernels$left[k]; sr <- kernels$right[k]
      stopifnot(is.finite(m), abs(m) <= 1, is.finite(sl), sl > 0,
                is.finite(sr), sr > 0)
      Z <- sl * nu_normal_interval((-1-m)/sl, 0) +
        sr * nu_normal_interval(0, (1-m)/sr)
      B[, k] <- (sl * nu_normal_interval((lo-m)/sl, (pmin(hi, m)-m)/sl) +
        sr * nu_normal_interval((pmax(lo, m)-m)/sr, (hi-m)/sr))/Z
    }
  }
  B
}

nu_basis <- function(grid, fine, kernels) {
  # Unlike slider_basis(), there is deliberately no cbind(..., uniform = ...).
  kernels$component <- "two_piece_normal"
  edges <- c(-1, (head(grid, -1) + tail(grid, -1))/2, 1)
  B <- nu_mass_matrix(head(edges, -1), tail(edges, -1), kernels)
  D <- matrix(NA_real_, length(fine), nrow(kernels))
  for (k in seq_len(nrow(kernels))) {
    m <- kernels$mode[k]; sl <- kernels$left[k]; sr <- kernels$right[k]
    Z <- sl * nu_normal_interval((-1-m)/sl, 0) +
      sr * nu_normal_interval(0, (1-m)/sr)
    D[, k] <- dnorm((fine-m)/ifelse(fine <= m, sl, sr))/Z
  }
  stopifnot(all(is.finite(B)), all(B >= 0), max(abs(colSums(B)-1)) < 1e-10,
            all(is.finite(D)), all(D >= 0))
  list(B = B, D = D, kernels = kernels)
}

nu_tail <- function(coefficients, threshold) {
  stopifnot(nrow(coefficients) > 0, all(is.finite(coefficients$weight)),
            all(coefficients$weight >= 0), abs(sum(coefficients$weight)-1) < 1e-8)
  p <- sum(nu_mass_matrix(c(-1, threshold), c(-threshold, 1), coefficients) %*%
             coefficients$weight)
  stopifnot(is.finite(p), p >= -1e-10, p <= 1+1e-8)
  min(1, max(0, p))
}

compare_unimodal_no_uniform <- function(root, source_file, tissues = NULL,
    tail_threshold = 0.3, focus_tissues = c("Prostate", "Vagina", "Ovary", "Uterus"),
    outdir = NULL, show_plots = interactive()) {
  if (!requireNamespace("mixsqp", quietly = TRUE) ||
      !requireNamespace("ggplot2", quietly = TRUE))
    stop("Load/install mixsqp and ggplot2 in your analysis R library first.")
  stopifnot(length(tail_threshold) == 1L, is.finite(tail_threshold),
            tail_threshold >= 0, tail_threshold <= 1)
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  source_file <- normalizePath(source_file, winslash = "/", mustWork = TRUE)
  if (!file.exists(file.path(root, "full_DONE.json"))) stop("Missing full_DONE.json")
  original <- readRDS(source_file)
  if (!all(c("settings", "coefficients", "diagnostics", "densities", "weights", "row_ids") %in%
           names(original))) stop("Use the original kernel density_comparison.rds or its source_comparison.rds copy.")
  s <- original$settings
  if (!all(c("p_cutoff", "widths", "unimodal_modes") %in% names(s)))
    stop("Saved kernel settings are missing.")
  stopifnot(length(s$widths) > 0, all(is.finite(s$widths)), all(s$widths >= .125),
            length(s$unimodal_modes) > 0, all(is.finite(s$unimodal_modes)),
            all(abs(s$unimodal_modes) <= 1), !anyDuplicated(s$unimodal_modes))
  if (!is.null(s$p_cutoff)) stopifnot(length(s$p_cutoff) == 1L,
    is.finite(s$p_cutoff), s$p_cutoff > 0, s$p_cutoff <= 1)
  d0 <- as.data.frame(original$diagnostics)
  stopifnot(!anyNA(d0[, c("tissue", "model", "accepted")]),
            !anyDuplicated(d0[, c("tissue", "model")]))
  if (is.null(tissues)) tissues <- unique(d0$tissue[d0$model == "Smooth"])
  stopifnot(length(tissues) > 0, !anyNA(tissues), !anyDuplicated(tissues))
  if (!all(tissues %in% names(original$row_ids))) stop("Saved gene IDs are missing.")
  results <- file.path(root, "reports/full/likelihoods")
  helper_paths <- c(file.path(root, "code/fit_mixsqp.R"),
                    file.path(results, "likelihood_helpers.R"))
  index <- read.csv(file.path(results, "tissue_index.csv"), stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(index$tissue), all(tissues %in% index$tissue))
  input_paths <- c(source_file, helper_paths, file.path(results, "tissue_index.csv"),
                   file.path(results, index$rds[match(tissues, index$tissue)]))
  stopifnot(all(file.exists(input_paths)))
  input_md5 <- tools::md5sum(input_paths)
  helper <- new.env(parent = globalenv())
  for (p in helper_paths) source(p, local = helper)
  if (!is.function(helper$l1_mixsqp_fit)) stop("Original mixture optimizer is missing.")

  tag <- if (is.null(s$p_cutoff)) "all_genes" else paste0("p_lt_", format(s$p_cutoff, scientific = TRUE))
  if (is.null(outdir)) outdir <- file.path(root, "density_no_uniform",
    paste0(tag, "_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  if (file.exists(outdir)) stop("Choose a new outdir; previous results will not be overwritten.")
  if (!dir.create(outdir, recursive = TRUE)) stop("Cannot create output directory: ", outdir)
  cat("Original comparison:", source_file, "\nInherited gene filter:", tag,
      "\nKernel widths:", s$widths, "\nCandidate modes:", s$unimodal_modes, "\n")
  grid <- seq(-1, 1, length.out = 17); fine <- seq(-1, 1, length.out = 801)
  edges <- c(-1, (head(grid, -1) + tail(grid, -1))/2, 1)
  shapes <- expand.grid(left = s$widths, right = s$widths)
  bases <- lapply(s$unimodal_modes, function(m) nu_basis(grid, fine, data.frame(mode = m, shapes)))
  new_model <- "Unimodal_no_uniform"
  models <- c("Smooth", "Unimodal", new_model)
  curves <- masses <- diagnostics <- coefficients <- profiles <- list()
  row_ids <- list(); best_fits <- list()

  solve <- function(L, b) {
    M <- L %*% b$B
    stopifnot(all(is.finite(M)), all(M > 0))
    a <- helper$l1_mixsqp_fit(log(M))
    a$loglik <- if (isTRUE(a$accepted)) sum(log(drop(M %*% a$fit$x))) else NA_real_
    a
  }
  for (i in seq_along(tissues)) {
    tissue <- tissues[i]
    x <- helper$read_l1_likelihoods(results, tissue, s$p_cutoff)
    stopifnot(length(x$delta_grid) == 17L, max(abs(x$delta_grid-grid)) < 1e-12,
              ncol(x$log_BF) == 17L, all(is.finite(x$log_BF)))
    n <- nrow(x$log_BF)
    ids <- as.character(x$row_metadata$row_id)
    if (anyDuplicated(ids) || !identical(ids, as.character(original$row_ids[[tissue]])))
      stop("Filtered gene IDs/order differ from the saved comparison for ", tissue)
    row_ids[[tissue]] <- ids
    L <- exp(sweep(x$log_BF, 1, if (n) apply(x$log_BF, 1, max) else numeric(), "-"))
    cat(sprintf("[%d/%d] %s: %d genes; fitting %d modes without uniform\n",
                i, length(tissues), tissue, n, length(bases)))
    flush.console()

    # Reuse saved reference curves; verify that they correspond to these likelihoods.
    for (model in models[1:2]) {
      d <- d0[d0$tissue == tissue & d0$model == model, , drop = FALSE]
      stopifnot(nrow(d) == 1L, d$n_genes == n)
      c0 <- original$coefficients
      cc <- if (nrow(c0)) c0[c0$tissue == tissue & c0$model == model, , drop = FALSE] else data.frame()
      mass <- rep(NA_real_, 17); tp <- uw <- NA_real_
      dd <- original$densities
      dd <- dd[dd$tissue == tissue & dd$model == model, c("tissue", "model", "delta", "density")]
      dd <- dd[order(dd$delta), ]
      if (isTRUE(d$accepted)) {
        stopifnot(nrow(cc) > 0, nrow(dd) >= 2L, all(is.finite(dd$density)),
                  all(dd$density >= 0), all(diff(dd$delta) > 0),
                  abs(dd$delta[1]+1) < 1e-12, abs(tail(dd$delta, 1)-1) < 1e-12)
        tp <- nu_tail(cc, tail_threshold)
        mass <- drop(nu_mass_matrix(head(edges, -1), tail(edges, -1), cc) %*% cc$weight)
        w0 <- original$weights
        w0 <- w0[w0$tissue == tissue & w0$model == model, ]; w0 <- w0[order(w0$delta), ]
        stopifnot(nrow(w0) == 17L, max(abs(w0$delta-grid)) < 1e-12,
                  max(abs(w0$fitted_mass-mass)) < 1e-8)
        ll <- sum(log(drop(L %*% mass)))
        if (!is.finite(d$loglik) || abs(ll-d$loglik) > 1e-6 + 1e-9*abs(d$loglik))
          stop("Likelihood objective differs from the saved comparison for ", tissue, " / ", model)
        uw <- sum(cc$weight[cc$component == "uniform"])
        coefficients[[length(coefficients)+1L]] <- cc
      } else {
        dd <- data.frame(tissue = tissue, model = model, delta = fine, density = NA_real_)
      }
      curves[[length(curves)+1L]] <- dd
      masses[[length(masses)+1L]] <- data.frame(tissue = tissue, model = model, delta = grid, fitted_mass = mass)
      diagnostics[[length(diagnostics)+1L]] <- data.frame(tissue = tissue, model = model,
        n_genes = n, accepted = d$accepted, kkt_gap = d$kkt_gap, loglik = d$loglik,
        status = as.character(d$status), mode = d$mode, profile_complete = d$profile_complete,
        uniform_weight = uw, tail_probability = tp)
    }
    informative <- n > 0 && any(apply(L, 1, function(z) max(z)-min(z)) > 1e-10)
    empty <- list(accepted = FALSE, gap = NA_real_, loglik = NA_real_,
      status = if (n) "No information about delta" else "No genes after filtering")
    fits <- lapply(bases, function(b) if (informative) solve(L, b) else empty)
    accepted <- vapply(fits, function(a) isTRUE(a$accepted), logical(1))
    ll <- vapply(fits, function(a) a$loglik, numeric(1))
    best <- if (any(accepted)) which.max(replace(ll, !accepted, -Inf)) else 1L
    a <- fits[[best]]; b <- bases[[best]]; ok <- isTRUE(a$accepted)
    mass <- if (ok) drop(b$B %*% a$fit$x) else rep(NA_real_, 17)
    density <- if (ok) drop(b$D %*% a$fit$x) else rep(NA_real_, length(fine))
    mode <- if (ok) s$unimodal_modes[best] else NA_real_
    tp <- NA_real_
    if (ok) {
      cc <- data.frame(tissue = tissue, model = new_model, b$kernels, weight = a$fit$x)
      tp <- nu_tail(cc, tail_threshold)
      stopifnot(!any(cc$component == "uniform"), abs(sum(mass)-1) < 1e-8,
                all(diff(density[fine <= mode]) >= -1e-10),
                all(diff(density[fine >= mode]) <= 1e-10))
      coefficients[[length(coefficients)+1L]] <- cc
    }
    best_fits[[tissue]] <- a
    profiles[[i]] <- data.frame(tissue = tissue, mode = s$unimodal_modes,
      accepted = accepted, loglik = ll, gap = vapply(fits, function(a) a$gap, numeric(1)),
      status = vapply(fits, function(a) as.character(a$status), character(1)))
    curves[[length(curves)+1L]] <- data.frame(tissue = tissue, model = new_model, delta = fine, density = density)
    masses[[length(masses)+1L]] <- data.frame(tissue = tissue, model = new_model, delta = grid, fitted_mass = mass)
    diagnostics[[length(diagnostics)+1L]] <- data.frame(tissue = tissue, model = new_model,
      n_genes = n, accepted = ok, kkt_gap = a$gap, loglik = a$loglik, status = as.character(a$status),
      mode = mode, profile_complete = all(accepted), uniform_weight = if (ok) 0 else NA_real_,
      tail_probability = tp)
  }
  curves <- do.call(rbind, curves); masses <- do.call(rbind, masses)
  diagnostics <- do.call(rbind, diagnostics); profiles <- do.call(rbind, profiles)
  coefficients <- if (length(coefficients)) do.call(rbind, coefficients) else data.frame()
  comparison <- do.call(rbind, lapply(tissues, function(t) {
    d <- diagnostics[diagnostics$tissue == t, ]; d <- d[match(models, d$model), ]
    data.frame(tissue = t, n_genes = d$n_genes[1],
      original_uniform_weight = d$uniform_weight[2], original_mode = d$mode[2], new_mode = d$mode[3],
      tail_smooth = d$tail_probability[1], tail_original_unimodal = d$tail_probability[2],
      tail_no_uniform = d$tail_probability[3],
      loglik_no_uniform_minus_original = d$loglik[3]-d$loglik[2],
      original_profile_complete = d$profile_complete[2], new_profile_complete = d$profile_complete[3])
  }))
  if (any(comparison$loglik_no_uniform_minus_original > 1e-3, na.rm = TRUE))
    warning("Some restricted fits exceed the saved Unimodal objective. Inspect optimizer gaps and incomplete mode profiles.")

  colours <- c(Smooth = "black", Unimodal = "#D55E00", Unimodal_no_uniform = "#0072B2")
  ltypes <- c(Smooth = "solid", Unimodal = "dashed", Unimodal_no_uniform = "dotdash")
  names_long <- c("Original Smooth", "Original Unimodal (with uniform)", "Unimodal without uniform")
  percent <- function(p) ifelse(is.finite(p), sprintf("%.2f%%", 100*p), "NA")
  labels <- setNames(vapply(tissues, function(t) {
    d <- diagnostics[diagnostics$tissue == t, ]; d <- d[match(models, d$model), ]
    incomplete <- any(d$accepted & !d$profile_complete)
    paste0(t, "  (n=", d$n_genes[1], ")", if (incomplete) " *" else "",
      "\nP(|delta| > ", tail_threshold, "): Smooth ", percent(d$tail_probability[1]),
      "\nUnimodal ", percent(d$tail_probability[2]), "; no uniform ", percent(d$tail_probability[3]))
  }, character(1)), tissues)
  make_plot <- function(selected, ncol) {
    dd <- curves[curves$tissue %in% selected, ]; dd$tissue <- factor(dd$tissue, levels = selected)
    p <- ggplot2::ggplot(dd, ggplot2::aes(delta, density, colour = model, linetype = model)) +
      ggplot2::geom_vline(xintercept = grid, colour = "grey90", linewidth = .25) +
      ggplot2::geom_vline(xintercept = c(-tail_threshold, tail_threshold), colour = "grey60", linetype = "dotted") +
      ggplot2::geom_line(linewidth = .8, na.rm = TRUE) +
      ggplot2::facet_wrap(~tissue, ncol = ncol, scales = "free_y", labeller = ggplot2::as_labeller(labels)) +
      ggplot2::scale_colour_manual(values = colours, breaks = models, labels = names_long, drop = FALSE) +
      ggplot2::scale_linetype_manual(values = ltypes, breaks = models, labels = names_long, drop = FALSE) +
      ggplot2::scale_x_continuous(breaks = seq(-1, 1, .5)) +
      ggplot2::scale_y_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, .08))) +
      ggplot2::labs(title = "Removing the uniform component from the Unimodal density",
        subtitle = paste0(tag, "; same genes, kernel widths and candidate modes; separate y-scales"),
        x = "Slider value", y = "Fitted density", colour = NULL, linetype = NULL,
        caption = "Densities before any EM blend. Tail probabilities integrate the kernels analytically.\n* At least one mode search is incomplete; the best accepted candidate is shown. Failed fits are omitted.") +
      ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "bottom",
        legend.text = ggplot2::element_text(size = 9), panel.grid = ggplot2::element_blank(),
        strip.background = ggplot2::element_rect(fill = "grey96"),
        strip.text = ggplot2::element_text(size = 9), plot.caption = ggplot2::element_text(hjust = 0))
    bad <- diagnostics[diagnostics$tissue %in% selected & !diagnostics$accepted, ]
    if (nrow(bad)) {
      notes <- aggregate(model ~ tissue, bad, function(z) paste(z, collapse = ", "))
      notes$label <- paste0("Unavailable: ", notes$model)
      p <- p + ggplot2::geom_text(data = notes, ggplot2::aes(x = 0, y = Inf, label = label),
        inherit.aes = FALSE, colour = "firebrick", vjust = 1.3, size = 2.5)
    }
    p
  }
  panel <- make_plot(tissues, min(4L, length(tissues)))
  focus_tissues <- intersect(focus_tissues, tissues)
  focus <- if (length(focus_tissues)) make_plot(focus_tissues, min(2L, length(focus_tissues))) else NULL
  for (ext in c("png", "pdf")) {
    ggplot2::ggsave(file.path(outdir, paste0("density_comparison.", ext)), panel,
      width = 16, height = max(4.5, 2.5*ceiling(length(tissues)/4)+1.7), dpi = 180, bg = "white", limitsize = FALSE)
    if (!is.null(focus)) ggplot2::ggsave(file.path(outdir, paste0("density_focus.", ext)), focus,
      width = 12, height = max(4.5, 3*ceiling(length(focus_tissues)/2)+1.7), dpi = 180, bg = "white")
  }
  for (name in c("curves", "masses", "diagnostics", "coefficients", "profiles", "comparison"))
    write.csv(get(name), file.path(outdir, paste0(name, ".csv")), row.names = FALSE)
  stopifnot(identical(input_md5, tools::md5sum(input_paths)))
  answer <- list(densities = curves, weights = masses, diagnostics = diagnostics,
    coefficients = coefficients, mode_profile = profiles, comparison = comparison,
    row_ids = row_ids, fits = best_fits, original_settings = s,
    settings = list(p_cutoff = s$p_cutoff, widths = s$widths, unimodal_modes = s$unimodal_modes,
      uniform_component = FALSE, uniform_blend = 0, point_mass_at_zero = FALSE,
      tail_threshold = tail_threshold, tissues = tissues,
      likelihood_approximation = "Constant within nearest-grid-point cells"),
    source_file = source_file, source_md5 = input_md5, session = sessionInfo(),
    density_plot = panel, focus_plot = focus, outdir = outdir)
  saveRDS(answer, file.path(outdir, "unimodal_no_uniform.rds"))
  print(comparison, row.names = FALSE)
  if (show_plots) { print(panel); if (!is.null(focus)) print(focus) }
  if (any(!diagnostics$accepted)) warning("Some fits unavailable; see diagnostics.csv. No fallback curve was substituted.")
  if (any(diagnostics$accepted & !diagnostics$profile_complete)) warning("Some mode profiles incomplete; see profiles.csv and original comparison.")
  message("Saved comparison plots, fitted densities and diagnostics to: ", outdir)
  invisible(answer)
}

# RUN --------------------------------------------------------------------
# The source snapshot below is the original kernel fit used for your Smooth EM.
# You can instead supply the exact original density_comparison.rds you want to compare.
# Its saved p_cutoff is inherited: no need to choose between 1e-2 and 1e-3 here.
{
  root <- "/project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19"
  source_file <- "/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19/inputs/source_comparison.rds"
  comparison_no_uniform <- compare_unimodal_no_uniform(
    root = root,
    source_file = source_file,
    tissues = NULL,                         # all saved tissues; or c("Prostate", "Vagina")
    tail_threshold = 0.3,
    focus_tissues = c("Prostate", "Vagina", "Ovary", "Uterus"),
    outdir = NULL                           # timestamped folder under root/density_no_uniform
  )
}
