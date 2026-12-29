# Smooth and asymmetric-unimodal density fits from saved 17-column likelihoods.
# Existing SuSiE fits, fitted variances and immutable workflow code stay unchanged.

# Stable standard-normal probability of an interval, including upper tails.
normal_interval <- function(a, b) {
  z <- numeric(length(a)); use <- b > a
  right <- use & a >= 0
  z[right] <- pnorm(a[right], lower.tail = FALSE) -
    pnorm(b[right], lower.tail = FALSE)
  left <- use & !right
  z[left] <- pnorm(b[left]) - pnorm(a[left])
  pmax(z, 0)
}

# Continuous, normalized two-piece normal densities on [-1,1].
# Equal left/right scales give a truncated normal. A common mode with different
# left/right scales gives an asymmetric unimodal mixture. Include a uniform basis.
slider_basis <- function(grid, fine, kernels) {
  edges <- c(-1, (head(grid, -1) + tail(grid, -1))/2, 1)
  lo <- head(edges, -1); hi <- tail(edges, -1)
  B <- matrix(NA_real_, length(grid), nrow(kernels))
  D <- matrix(NA_real_, length(fine), nrow(kernels))
  for (k in seq_len(nrow(kernels))) {
    m <- kernels$mode[k]; sl <- kernels$left[k]; sr <- kernels$right[k]
    Z <- sl * normal_interval((-1-m)/sl, 0) +
      sr * normal_interval(0, (1-m)/sr)
    B[, k] <- (sl * normal_interval((lo-m)/sl, (pmin(hi, m)-m)/sl) +
                 sr * normal_interval((pmax(lo, m)-m)/sr, (hi-m)/sr))/Z
    D[, k] <- dnorm((fine-m)/ifelse(fine <= m, sl, sr))/Z
  }
  B <- cbind(B, uniform = diff(edges)/2)
  D <- cbind(D, uniform = rep(0.5, length(fine)))
  stopifnot(all(is.finite(B)), all(B >= 0),
            max(abs(colSums(B)-1)) < 1e-10)
  list(B = B, D = D, kernels = rbind(
    transform(kernels, component = "two_piece_normal"),
    data.frame(mode = NA_real_, left = NA_real_, right = NA_real_,
               component = "uniform")))
}

compare_slider_densities <- function(
    root, p_cutoff = 1e-6, centres = seq(-1, 1, length.out = 33),
    smooth_sd = 0.15, widths = c(0.125, 0.30, 0.75),
    unimodal_modes = seq(-1, 1, length.out = 33),
    uniform_blend = 0.05, tissues = NULL, outdir = NULL) {
  stopifnot(length(smooth_sd) == 1, is.finite(smooth_sd), smooth_sd >= 0.125,
            length(widths) > 0, all(is.finite(widths)), all(widths >= 0.125),
            length(centres) > 0, all(is.finite(centres)), all(abs(centres) <= 1),
            length(unimodal_modes) > 0, all(is.finite(unimodal_modes)),
            all(abs(unimodal_modes) <= 1), !anyDuplicated(unimodal_modes),
            length(uniform_blend) == 1, is.finite(uniform_blend),
            uniform_blend > 0, uniform_blend < 1)
  if (!is.null(p_cutoff)) stopifnot(length(p_cutoff) == 1,
                                    is.finite(p_cutoff), p_cutoff > 0, p_cutoff <= 1)
  if (!requireNamespace("mixsqp", quietly = TRUE) ||
      !requireNamespace("ggplot2", quietly = TRUE))
    stop("Load/install mixsqp and ggplot2 in your analysis R library first.")
  if (!file.exists(file.path(root, "full_DONE.json")))
    stop("The final report is not ready: wait for full_DONE.json.")
  results <- file.path(root, "reports/full/likelihoods")
  helper <- new.env(parent = globalenv())
  source(file.path(root, "code/fit_mixsqp.R"), local = helper)
  source(file.path(results, "likelihood_helpers.R"), local = helper)
  index <- read.csv(file.path(results, "tissue_index.csv"), stringsAsFactors = FALSE)
  if (!is.null(tissues)) {
    stopifnot(all(tissues %in% index$tissue))
    index <- index[index$tissue %in% tissues, , drop = FALSE]
  }
  stopifnot(nrow(index) > 0, !anyDuplicated(index$tissue))
  tag <- if (is.null(p_cutoff)) "all_genes" else
    paste0("p_lt_", format(p_cutoff, scientific = TRUE, trim = TRUE))
  if (is.null(outdir)) outdir <- file.path(root, "density_comparison",
                                           paste0(tag, "_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  if (dir.exists(outdir)) stop("Choose a new outdir to preserve previous comparisons.")
  dir.create(outdir, recursive = TRUE)

  grid <- seq(-1, 1, length.out = 17); fine <- seq(-1, 1, length.out = 801)
  smooth <- slider_basis(grid, fine,
                         data.frame(mode = centres, left = smooth_sd, right = smooth_sd))
  shapes <- expand.grid(left = widths, right = widths)
  unimodal <- lapply(unimodal_modes, function(m)
    slider_basis(grid, fine, data.frame(mode = m, shapes)))
  settings <- list(p_cutoff = p_cutoff, centres = centres, smooth_sd = smooth_sd,
                   widths = widths, unimodal_modes = unimodal_modes, uniform_blend = uniform_blend,
                   likelihood_approximation = "Constant within nearest-grid-point cells",
                   variances = "Original SuSiE L=1 fitted variances remain frozen",
                   point_mass_at_zero = FALSE, tissues = index$tissue)
  curves <- weights <- diagnostics <- profiles <- coefficients <- list()
  row_ids <- list()

  solve <- function(L, basis) {
    M <- L %*% basis$B
    stopifnot(all(is.finite(M)), all(M > 0))
    a <- helper$l1_mixsqp_fit(log(M))
    a$loglik <- if (isTRUE(a$accepted)) sum(log(drop(M %*% a$fit$x))) else NA_real_
    a
  }
  for (i in seq_len(nrow(index))) {
    tissue <- index$tissue[i]
    x <- helper$read_l1_likelihoods(results, tissue, p_cutoff)
    stopifnot(length(x$delta_grid) == 17,
              max(abs(x$delta_grid-grid)) < 1e-12,
              ncol(x$log_BF) == 17, all(is.finite(x$log_BF)))
    n <- nrow(x$log_BF); row_ids[[tissue]] <- x$row_metadata$row_id
    cat(sprintf("[%d/%d] %s: %d genes\n", i, nrow(index), tissue, n))
    L <- exp(sweep(x$log_BF, 1, if (n) apply(x$log_BF, 1, max) else numeric(), "-"))
    informative <- n > 0 && any(apply(L, 1, function(z) max(z)-min(z)) > 1e-10)
    empty <- list(accepted = FALSE, gap = NA_real_, loglik = NA_real_,
                  status = if (n) "No information about delta" else "No genes after filtering")
    sf <- if (informative) solve(L, smooth) else empty
    uf <- lapply(unimodal, function(b) if (informative) solve(L, b) else empty)
    accepted <- vapply(uf, function(a) isTRUE(a$accepted), logical(1))
    ll <- vapply(uf, function(a) a$loglik, numeric(1))
    best <- if (any(accepted)) which.max(replace(ll, !accepted, -Inf)) else 1L
    profiles[[i]] <- data.frame(tissue = tissue, mode = unimodal_modes,
                                accepted = accepted, loglik = ll,
                                gap = vapply(uf, function(a) a$gap, numeric(1)),
                                status = vapply(uf, function(a) as.character(a$status), character(1)))
    for (model in c("Smooth", "Unimodal")) {
      a <- if (model == "Smooth") sf else uf[[best]]
      basis <- if (model == "Smooth") smooth else unimodal[[best]]
      ok <- isTRUE(a$accepted)
      mass <- if (ok) drop(basis$B %*% a$fit$x) else rep(NA_real_, 17)
      density <- if (ok) drop(basis$D %*% a$fit$x) else rep(NA_real_, length(fine))
      start <- if (ok) (1-uniform_blend)*mass + uniform_blend/17 else rep(1/17, 17)
      stopifnot(all(is.finite(start)), all(start > 0), abs(sum(start)-1) < 1e-8)
      j <- length(diagnostics)+1L
      curves[[j]] <- data.frame(tissue = tissue, model = model, delta = fine, density = density)
      weights[[j]] <- data.frame(tissue = tissue, model = model, delta = grid,
                                 fitted_mass = mass, starting_weight = start,
                                 start_source = if (ok) "density_plus_uniform_blend" else "uniform_fallback")
      diagnostics[[j]] <- data.frame(tissue = tissue, model = model, n_genes = n,
                                     accepted = ok, kkt_gap = a$gap, loglik = a$loglik, status = as.character(a$status),
                                     mode = if (model == "Unimodal" && ok) unimodal_modes[best] else NA_real_,
                                     profile_complete = if (model == "Unimodal") all(accepted) else ok,
                                     start_source = if (ok) "density_plus_uniform_blend" else "uniform_fallback")
      if (ok) coefficients[[j]] <- data.frame(tissue = tissue, model = model,
                                              basis$kernels, weight = a$fit$x)
    }
  }
  curves <- do.call(rbind, curves); weights <- do.call(rbind, weights)
  diagnostics <- do.call(rbind, diagnostics); profiles <- do.call(rbind, profiles)
  coefficients <- if (length(coefficients)) do.call(rbind, coefficients) else data.frame()
  uni <- diagnostics[diagnostics$model == "Unimodal", ]
  labels <- setNames(paste0(uni$tissue, "\nn=", uni$n_genes,
                            "; mode=", ifelse(is.finite(uni$mode), sprintf("%.3f", uni$mode), "NA")), uni$tissue)
  colours <- c(Smooth = "#0072B2", Unimodal = "#D55E00")
  theme <- ggplot2::theme_bw(base_size = 10) + ggplot2::theme(
    legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.x = ggplot2::element_blank())
  p <- ggplot2::ggplot(curves, ggplot2::aes(delta, density, colour = model)) +
    ggplot2::geom_vline(xintercept = grid, linetype = "dashed", colour = "grey80", linewidth = .25) +
    ggplot2::geom_line(linewidth = .7, na.rm = TRUE) +
    ggplot2::facet_wrap(~tissue, ncol = 4, scales = "free_y", labeller = ggplot2::as_labeller(labels)) +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::labs(title = "L=1 slider prior densities", subtitle = tag,
                  x = "Delta", y = "Density", colour = "Model",
                  caption = "Curves integrate to 1. Unimodal mode is selected per tissue; symmetry is not imposed.\nBasis fit uses 17 saved likelihood values; the finer curve does not add likelihood evaluations.") + theme
  bad <- diagnostics[!diagnostics$accepted, ]
  if (nrow(bad)) {
    notes <- aggregate(model ~ tissue, bad, function(z) paste(z, collapse = ", "))
    notes$label <- paste0("Unavailable: ", notes$model)
    notes$y <- vapply(notes$tissue, function(t) {
      z <- curves$density[curves$tissue == t & is.finite(curves$density)]
      if (length(z)) 1.15*max(z) else 1
    }, numeric(1))
    p <- p + ggplot2::geom_text(data = notes,
                                ggplot2::aes(x = 0, y = y, label = label), inherit.aes = FALSE,
                                vjust = 1.3, size = 2.6, colour = "firebrick")
  }
  q <- ggplot2::ggplot(weights, ggplot2::aes(delta, starting_weight, colour = model)) +
    ggplot2::geom_vline(xintercept = grid, linetype = "dashed", colour = "grey80", linewidth = .25) +
    ggplot2::geom_line(linewidth = .6) + ggplot2::geom_point(size = 1) +
    ggplot2::facet_wrap(~tissue, ncol = 4, labeller = ggplot2::as_labeller(labels)) +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::scale_y_continuous(labels = function(z) paste0(round(100*z), "%")) +
    ggplot2::labs(title = "17-point priors for initializing slider",
                  subtitle = paste0(tag, "; ", 100*uniform_blend, "% uniform blend"),
                  x = "Delta", y = "Starting prior mass", colour = "Model",
                  caption = "Unavailable density fits use a uniform starting prior; see diagnostics.csv.") + theme
  for (name in c("curves", "weights", "diagnostics", "profiles", "coefficients"))
    write.csv(get(name), file.path(outdir, paste0(name, ".csv")), row.names = FALSE)
  write.csv(data.frame(column = sprintf("w_%02d", 1:17), delta = grid),
            file.path(outdir, "delta_grid.csv"), row.names = FALSE)
  for (model in names(colours)) {
    wide <- do.call(rbind, lapply(index$tissue, function(t) {
      z <- weights[weights$tissue == t & weights$model == model, ]; z <- z[order(z$delta), ]
      data.frame(tissue = t, as.list(setNames(z$starting_weight, sprintf("w_%02d", 1:17))))
    }))
    write.csv(wide, file.path(outdir, paste0("starting_prior_", tolower(model), ".csv")), row.names = FALSE)
  }
  height <- max(5, 2.1*ceiling(nrow(index)/4)+1.5)
  for (ext in c("png", "pdf")) {
    ggplot2::ggsave(file.path(outdir, paste0("prior_densities.", ext)), p,
                    width = 14, height = height, dpi = 180, bg = "white", limitsize = FALSE)
    ggplot2::ggsave(file.path(outdir, paste0("starting_priors_17.", ext)), q,
                    width = 14, height = height, dpi = 180, bg = "white", limitsize = FALSE)
  }
  answer <- list(densities = curves, weights = weights, diagnostics = diagnostics,
                 mode_profile = profiles, coefficients = coefficients, settings = settings,
                 row_ids = row_ids, session = sessionInfo(), density_plot = p, start_plot = q, outdir = outdir)
  saveRDS(answer, file.path(outdir, "density_comparison.rds"))
  print(p); print(q); print(diagnostics, row.names = FALSE)
  if (nrow(bad)) warning("Some fits unavailable: their exported starting priors are UNIFORM; see diagnostics.csv.")
  if (any(uni$accepted & !uni$profile_complete))
    warning("Some mode profiles are incomplete: selected modes are the best ACCEPTED candidates; see profiles.csv.")
  message("Saved comparison and 17-point starting priors to: ", outdir)
  invisible(answer)
}

  root <- "/project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19"
  comparison <- compare_slider_densities(
    root = root,
    p_cutoff = 1e-3,                  # NULL = all eligible genes
    centres = seq(-1, 1, length.out = 33), # denser kernel centres; still 17 likelihood columns
    smooth_sd = 0.15,                # larger = more smoothing; try 0.125 or 0.20
    widths = c(0.125, 0.30, 0.75),   # left/right widths for asymmetric unimodal kernels
    unimodal_modes = seq(-1, 1, length.out = 33), # use 0 to fix the mode at additivity
    uniform_blend = 0.05,            # used ONLY in the exported starting priors
    tissues = NULL                  # or c("Thyroid", "Kidney") for a quick first look
  )

