# Fit ONLY a symmetric, zero-mode mixture of CONTINUOUS uniforms, ash.u-style.
# Reuses saved L=1 gene likelihoods and fixed variance estimates. No SuSiE refits.

ash_u_basis <- function(grid, half_widths, include_zero = TRUE) {
  stopifnot(identical(as.numeric(grid), seq(-1, 1, length.out = 17)),
    is.logical(include_zero), length(include_zero) == 1L, !is.na(include_zero),
    is.numeric(half_widths), length(half_widths) > 0, all(is.finite(half_widths)),
    all(half_widths > 0), all(half_widths <= 1), !anyDuplicated(half_widths))
  a <- sort(half_widths)
  # Narrower uniforms fall wholly in the zero cell, indistinguishable from a spike.
  if (any(a <= diff(grid)[1]/2)) stop("Use half-widths > 0.0625 with the saved 17-point grid.")
  edges <- c(-1, (head(grid, -1)+tail(grid, -1))/2, 1)
  B <- vapply(a, function(w)
    pmax(0, pmin(tail(edges, -1), w)-pmax(head(edges, -1), -w))/(2*w), numeric(17))
  components <- data.frame(component = "uniform", half_width = a, lower = -a, upper = a)
  if (include_zero) {
    B <- cbind(as.numeric(grid == 0), B)
    components <- rbind(data.frame(component = "point_mass_zero", half_width = 0, lower = 0, upper = 0), components)
  }
  stopifnot(ncol(B) >= 2, max(abs(colSums(B)-1)) < 1e-12,
    max(abs(B-B[17:1, , drop = FALSE])) < 1e-12)
  colnames(B) <- sprintf("component_%02d", seq_len(ncol(B)))
  list(B = B, components = components, edges = edges)
}

# Integrate the piecewise-constant approximation of each saved likelihood
# against every continuous uniform. The spike uses the exact delta=0 column.
ash_u_log_components <- function(logL, B) {
  stopifnot(is.matrix(logL), nrow(logL) > 0, ncol(logL) == nrow(B), all(is.finite(logL)))
  z <- sweep(logL, 1, apply(logL, 1, max), "-")
  M <- exp(z) %*% B; ans <- log(M)
  bad <- which(M == 0, arr.ind = TRUE)
  if (nrow(bad)) for (k in seq_len(nrow(bad))) {
    i <- bad[k, 1]; j <- bad[k, 2]; use <- which(B[, j] > 0)
    v <- z[i, use]+log(B[use, j]); m <- max(v)
    ans[i, j] <- m+log(sum(exp(v-m)))
  }
  stopifnot(all(is.finite(ans)))
  ans
}

# Exact constant-height segments of the continuous part of the fitted prior.
# The spike at zero is NEVER represented as a finite-height density peak.
ash_u_segments <- function(components, coefficient) {
  use <- components$component == "uniform"
  a <- components$half_width[use]; w <- coefficient[use]
  knots <- sort(unique(c(-1, -a, 0, a, 1)))
  left <- head(knots, -1); right <- tail(knots, -1); mid <- (left+right)/2
  density <- vapply(mid, function(x) sum(w[abs(x) < a]/(2*a[abs(x) < a])), numeric(1))
  data.frame(left = left, right = right, density = density)
}

fit_slider_ash_u <- function(root, p_cutoff = 1e-2,
    half_widths = seq(0.125, 1, by = 0.125), include_zero = TRUE,
    floor_divisor = 5, tissues = NULL, outdir = NULL) {
  stopifnot(length(floor_divisor) == 1, is.finite(floor_divisor), floor_divisor >= 1)
  if (!is.null(p_cutoff)) stopifnot(length(p_cutoff) == 1, is.finite(p_cutoff), p_cutoff > 0, p_cutoff <= 1)
  if (!requireNamespace("mixsqp", quietly = TRUE) || !requireNamespace("ggplot2", quietly = TRUE))
    stop("This analysis requires mixsqp and ggplot2 in your R library.")
  if (!file.exists(file.path(root, "full_DONE.json"))) stop("The final L=1 report is not ready.")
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
  grid <- seq(-1, 1, length.out = 17); basis <- ash_u_basis(grid, half_widths, include_zero)
  tag <- if (is.null(p_cutoff)) "all_genes" else paste0("p_lt_", format(p_cutoff, scientific = TRUE, trim = TRUE))
  if (is.null(outdir)) outdir <- file.path(root, "density_ash_u", paste0(tag, "_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  if (dir.exists(outdir)) stop("Choose a new outdir to preserve previous fits.")
  if (!dir.create(outdir, recursive = TRUE)) stop("Could not create output directory.")
  source_paths <- c(file.path(root, "code/fit_mixsqp.R"), file.path(results, "likelihood_helpers.R"),
    file.path(results, "tissue_index.csv"), file.path(results, index$rds))
  source_md5 <- tools::md5sum(source_paths)
  diagnostics <- components <- segments <- curves <- weights <- fitted <- row_ids <- list()
  blend <- 1/floor_divisor
  for (i in seq_len(nrow(index))) {
    tissue <- index$tissue[i]; x <- helper$read_l1_likelihoods(results, tissue, p_cutoff)
    stopifnot(length(x$delta_grid) == 17, max(abs(x$delta_grid-grid)) < 1e-12,
      ncol(x$log_BF) == 17, all(is.finite(x$log_BF)))
    n <- nrow(x$log_BF); row_ids[[tissue]] <- x$row_metadata$row_id
    cat(sprintf("[%d/%d] %s: %d genes\n", i, nrow(index), tissue, n))
    logM <- if (n) ash_u_log_components(x$log_BF, basis$B) else NULL
    informative <- n > 0 && any(apply(logM, 1, function(z) max(z)-min(z)) > 1e-10)
    fit <- if (informative) helper$l1_mixsqp_fit(logM) else list(accepted = FALSE, gap = NA_real_,
      status = if (n) "No information within symmetric uniform basis" else "No genes after filtering")
    ok <- isTRUE(fit$accepted); coef <- rep(NA_real_, ncol(basis$B))
    p_zero <- continuous_mass <- loglik <- NA_real_; mass <- rep(NA_real_, 17)
    if (ok) {
      coef <- fit$fit$x
      stopifnot(all(is.finite(coef)), all(coef >= 0), abs(sum(coef)-1) < 1e-8)
      coef <- coef/sum(coef)
      p_zero <- sum(coef[basis$components$component == "point_mass_zero"])
      continuous_mass <- sum(coef[basis$components$component == "uniform"])
      mass <- drop(basis$B %*% coef)
      stopifnot(abs(sum(mass)-1) < 1e-12, max(abs(mass-rev(mass))) < 1e-12,
        all(diff(mass[1:9]) >= -1e-12), all(diff(mass[9:17]) <= 1e-12))
      scale <- apply(logM, 1, max); q <- drop(exp(sweep(logM, 1, scale, "-")) %*% coef)
      stopifnot(all(is.finite(q)), all(q > 0))
      loglik <- sum(log(q)+scale)
    }
    s <- ash_u_segments(basis$components, if (ok) coef else rep(0, length(coef)))
    if (!ok) s$density <- NA_real_
    if (ok) stopifnot(abs(sum((s$right-s$left)*s$density)+p_zero-1) < 1e-12)
    segments[[i]] <- data.frame(tissue = tissue, s)
    # geom_step(direction='hv'): interval height held until the next boundary.
    curves[[i]] <- data.frame(tissue = tissue, delta = c(s$left, tail(s$right, 1)),
      density = c(s$density, tail(s$density, 1)))
    components[[i]] <- data.frame(tissue = tissue, basis$components, weight = coef)
    start <- if (ok) (1-blend)*mass+blend/17 else rep(1/17, 17)
    stopifnot(abs(sum(start)-1) < 1e-12, all(start >= 1/(17*floor_divisor)-1e-12))
    weights[[i]] <- data.frame(tissue = tissue, delta = grid, fitted_mass = mass, starting_weight = start,
      start_source = if (ok) "ash_u_plus_uniform_blend" else "uniform_fallback")
    diagnostics[[i]] <- data.frame(tissue = tissue, n_genes = n, accepted = ok,
      p_zero = p_zero, continuous_mass = continuous_mass, kkt_gap = fit$gap,
      loglik = loglik, status = as.character(fit$status))
    fitted[[tissue]] <- fit
  }
  diagnostics <- do.call(rbind, diagnostics); components <- do.call(rbind, components)
  segments <- do.call(rbind, segments); curves <- do.call(rbind, curves); weights <- do.call(rbind, weights)
  labels <- setNames(paste0(diagnostics$tissue, "\nn=", diagnostics$n_genes, "; P(delta=0)=",
    ifelse(diagnostics$accepted, paste0(sprintf("%.1f", 100*diagnostics$p_zero), "%"), "unavailable")), diagnostics$tissue)
  plot <- ggplot2::ggplot(curves, ggplot2::aes(delta, density)) +
    ggplot2::geom_vline(xintercept = grid, linetype = "dashed", colour = "grey85", linewidth = .25) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45", linewidth = .35) +
    ggplot2::geom_step(direction = "hv", colour = "#0072B2", linewidth = .7, na.rm = TRUE) +
    ggplot2::facet_wrap(~tissue, ncol = 4, scales = "free_y", labeller = ggplot2::as_labeller(labels)) +
    ggplot2::scale_y_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, .10))) +
    ggplot2::labs(title = "Slider prior: symmetric uniforms centred at zero (ash.u-style)",
      subtitle = paste0(tag, "; fitted continuous component, before any initialization blend"),
      x = "Delta", y = "Prior density (continuous part)",
      caption = "Area under each curve = 1 - P(delta=0). The point mass at zero is reported in the facet label.\nContinuous likelihoods are approximated using the 17 saved grid cells; vertical guides mark saved delta values.") +
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), panel.grid.major.x = ggplot2::element_blank())
  bad <- diagnostics[!diagnostics$accepted, , drop = FALSE]
  if (nrow(bad)) {
    bad$annotation_y <- 1; bad$label <- "Fit unavailable"
    plot <- plot + ggplot2::geom_text(data = bad,
      ggplot2::aes(x = 0, y = annotation_y, label = label), inherit.aes = FALSE, vjust = 1.3, size = 2.7, colour = "firebrick")
  }
  for (name in c("diagnostics", "components", "segments", "curves", "weights"))
    write.csv(get(name), file.path(outdir, paste0(name, ".csv")), row.names = FALSE)
  wide <- do.call(rbind, lapply(index$tissue, function(t) {
    z <- weights[weights$tissue == t, ]; z <- z[order(z$delta), ]
    data.frame(tissue = t, as.list(setNames(z$starting_weight, sprintf("w_%02d", 1:17))))
  }))
  write.csv(wide, file.path(outdir, "starting_prior_ash_u.csv"), row.names = FALSE)
  write.csv(data.frame(column = sprintf("w_%02d", 1:17), delta = grid), file.path(outdir, "delta_grid.csv"), row.names = FALSE)
  for (ext in c("png", "pdf")) ggplot2::ggsave(file.path(outdir, paste0("fitted_density.", ext)), plot,
    width = 14, height = max(5, 2.1*ceiling(nrow(index)/4)+1.5), dpi = 180, bg = "white", limitsize = FALSE)
  stopifnot(identical(source_md5, tools::md5sum(source_paths)))
  answer <- list(diagnostics = diagnostics, components = components, segments = segments,
    curves = curves, weights = weights, fits = fitted, row_ids = row_ids, basis = basis,
    settings = list(p_cutoff = p_cutoff, half_widths = sort(half_widths), include_zero = include_zero,
      floor_divisor = floor_divisor, uniform_blend = blend, symmetric = TRUE, mode = 0,
      likelihood_approximation = "Constant within nearest-grid-point cells; spike at exact delta zero",
      objective = "Unpenalized mixture maximum likelihood with frozen L=1 variances"),
    source_md5 = source_md5, session = sessionInfo(), density_plot = plot, outdir = outdir)
  saveRDS(answer, file.path(outdir, "ash_u_density.rds"))
  print(plot); print(diagnostics, row.names = FALSE)
  if (nrow(bad)) warning("Some fits unavailable; their exported starts are labelled uniform fallbacks. See diagnostics.csv.")
  message("Saved fitted densities to: ", outdir)
  invisible(answer)
}

# RUN: edit these settings, then run this entire file in RStudio.
{
  root <- "/project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19"
  fit <- fit_slider_ash_u(
    root = root,
    p_cutoff = 1e-2,                         # NULL = all eligible genes
    half_widths = seq(0.125, 1, by = 0.125), # uniform components U[-a,a]
    include_zero = TRUE,                    # optional separate point mass at zero
    floor_divisor = 5,                       # EXPORT ONLY; does not alter fitted density
    tissues = NULL                          # or c("Thyroid", "Kidney")
  )
}
