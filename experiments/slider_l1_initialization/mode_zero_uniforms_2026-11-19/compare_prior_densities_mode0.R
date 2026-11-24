# Replacement for compare_prior_densities.R: keep Smooth, replace Unimodal with
# discrete uniforms extending from zero. Uses saved likelihoods, no SuSiE refits.

normal_interval <- function(a, b) {
  z <- numeric(length(a)); use <- b > a
  right <- use & a >= 0
  z[right] <- pnorm(a[right], lower.tail = FALSE) - pnorm(b[right], lower.tail = FALSE)
  left <- use & !right
  z[left] <- pnorm(b[left]) - pnorm(a[left])
  pmax(z, 0)
}

# The Smooth model is unchanged: normalized kernels integrated over grid cells.
slider_basis <- function(grid, fine, kernels) {
  edges <- c(-1, (head(grid, -1) + tail(grid, -1))/2, 1)
  lo <- head(edges, -1); hi <- tail(edges, -1)
  B <- matrix(NA_real_, length(grid), nrow(kernels))
  D <- matrix(NA_real_, length(fine), nrow(kernels))
  for (k in seq_len(nrow(kernels))) {
    m <- kernels$mode[k]; sl <- kernels$left[k]; sr <- kernels$right[k]
    Z <- sl * normal_interval((-1-m)/sl, 0) + sr * normal_interval(0, (1-m)/sr)
    B[, k] <- (sl * normal_interval((lo-m)/sl, (pmin(hi, m)-m)/sl) +
      sr * normal_interval((pmax(lo, m)-m)/sr, (hi-m)/sr))/Z
    D[, k] <- dnorm((fine-m)/ifelse(fine <= m, sl, sr))/Z
  }
  B <- cbind(B, uniform = diff(edges)/2)
  D <- cbind(D, uniform = rep(0.5, length(fine)))
  stopifnot(all(is.finite(B)), all(B >= 0), max(abs(colSums(B)-1)) < 1e-10)
  list(B = B, D = D, kernels = rbind(
    transform(kernels, component = "two_piece_normal"),
    data.frame(mode = NA_real_, left = NA_real_, right = NA_real_, component = "uniform")))
}

slider_zero_uniform_basis <- function(grid = seq(-1, 1, length.out = 17)) {
  stopifnot(identical(as.numeric(grid), seq(-1, 1, length.out = 17)))
  zero <- which(grid == 0)
  # Eight left intervals, {0}, eight right intervals: 17 component distributions.
  # Examples: uniform on {-0.25,-0.125,0}, on {0}, on {0,0.125,0.25}.
  support <- c(lapply(seq_len(zero-1L), function(j) j:zero),
               list(zero), lapply((zero+1L):length(grid), function(j) zero:j))
  B <- vapply(support, function(s) {
    w <- numeric(length(grid)); w[s] <- 1/length(s); w
  }, numeric(length(grid)))
  kernels <- data.frame(mode = 0,
    left = vapply(support, function(s) min(grid[s]), numeric(1)),
    right = vapply(support, function(s) max(grid[s]), numeric(1)),
    component = ifelse(lengths(support) == 1L, "point_mass_at_zero", "discrete_uniform"))
  colnames(B) <- sprintf("component_%02d", seq_len(ncol(B)))
  stopifnot(max(abs(colSums(B)-1)) < 1e-12)
  list(B = B, kernels = kernels)
}

slider_is_mode_zero <- function(w, tolerance = 1e-10) {
  length(w) == 17L && all(is.finite(w)) &&
    all(diff(w[1:9]) >= -tolerance) && all(diff(w[9:17]) <= tolerance)
}

# Stable log(L B). Preserve very small component likelihoods without adding floors.
slider_log_basis <- function(logL, B) {
  stopifnot(nrow(logL) > 0, ncol(logL) == nrow(B), all(is.finite(logL)),
            all(B >= 0), max(abs(colSums(B)-1)) < 1e-10)
  logL <- sweep(logL, 1, apply(logL, 1, max), "-")
  M <- exp(logL) %*% B
  logM <- log(M)
  bad <- which(M == 0, arr.ind = TRUE)
  if (nrow(bad)) for (k in seq_len(nrow(bad))) {
    i <- bad[k, 1]; j <- bad[k, 2]; s <- which(B[, j] > 0)
    v <- logL[i, s] + log(B[s, j]); a <- max(v)
    logM[i, j] <- a + log(sum(exp(v-a)))
  }
  stopifnot(all(is.finite(logM)))
  logM
}

compare_slider_densities <- function(
    root, p_cutoff = 1e-2, centres = seq(-1, 1, length.out = 33),
    smooth_sd = 0.15, uniform_blend = 0.20, tissues = NULL, outdir = NULL) {
  stopifnot(length(smooth_sd) == 1, is.finite(smooth_sd), smooth_sd >= 0.125,
    length(centres) > 0, all(is.finite(centres)), all(abs(centres) <= 1),
    length(uniform_blend) == 1, is.finite(uniform_blend),
    uniform_blend > 0, uniform_blend <= 1)
  if (!is.null(p_cutoff)) stopifnot(length(p_cutoff) == 1,
    is.finite(p_cutoff), p_cutoff > 0, p_cutoff <= 1)
  if (!requireNamespace("mixsqp", quietly = TRUE) || !requireNamespace("ggplot2", quietly = TRUE))
    stop("Load/install mixsqp and ggplot2 in your analysis R library first.")
  if (!file.exists(file.path(root, "full_DONE.json"))) stop("Wait for the final L=1 report: full_DONE.json.")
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
  tag <- if (is.null(p_cutoff)) "all_genes" else paste0("p_lt_", format(p_cutoff, scientific = TRUE, trim = TRUE))
  if (is.null(outdir)) outdir <- file.path(root, "density_comparison_mode0",
    paste0(tag, "_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  if (dir.exists(outdir)) stop("Choose a new outdir to preserve previous results.")
  if (!dir.create(outdir, recursive = TRUE)) stop("Cannot create output directory.")

  grid <- seq(-1, 1, length.out = 17); fine <- seq(-1, 1, length.out = 801)
  bases <- list(Smooth = slider_basis(grid, fine,
    data.frame(mode = centres, left = smooth_sd, right = smooth_sd)),
    Unimodal = slider_zero_uniform_basis(grid))
  settings <- list(p_cutoff = p_cutoff, centres = centres, smooth_sd = smooth_sd,
    unimodal_mode = 0, unimodal_basis = "one_sided_discrete_uniforms_including_zero",
    uniform_blend = uniform_blend, floor_divisor = 1/uniform_blend,
    variances = "Original SuSiE L=1 fitted variances remain frozen",
    likelihood_approximation = "Smooth: constant within grid cells; Unimodal: exact on 17 saved points",
    point_mass_at_zero = c(Smooth = FALSE, Unimodal = TRUE), tissues = index$tissue)
  weights <- diagnostics <- coefficients <- densities <- fits <- list(); row_ids <- list()
  source_paths <- c(file.path(root, "code/fit_mixsqp.R"), file.path(results, "likelihood_helpers.R"),
    file.path(results, "tissue_index.csv"), file.path(results, index$rds))
  source_md5 <- tools::md5sum(source_paths)

  for (i in seq_len(nrow(index))) {
    tissue <- index$tissue[i]; x <- helper$read_l1_likelihoods(results, tissue, p_cutoff)
    stopifnot(length(x$delta_grid) == 17, max(abs(x$delta_grid-grid)) < 1e-12,
      ncol(x$log_BF) == 17, all(is.finite(x$log_BF)))
    n <- nrow(x$log_BF); row_ids[[tissue]] <- x$row_metadata$row_id
    informative <- n > 0 && any(apply(x$log_BF, 1, function(z) max(z)-min(z)) > 1e-10)
    cat(sprintf("[%d/%d] %s: %d genes\n", i, nrow(index), tissue, n))
    for (model in names(bases)) {
      basis <- bases[[model]]
      a <- list(accepted = FALSE, gap = NA_real_, loglik = NA_real_,
        status = if (n) "No information about delta" else "No genes after filtering")
      if (informative) {
        logM <- slider_log_basis(x$log_BF, basis$B)
        a <- helper$l1_mixsqp_fit(logM)
        a$loglik <- NA_real_
        if (isTRUE(a$accepted)) {
          scale <- apply(logM, 1, max)
          q <- drop(exp(sweep(logM, 1, scale, "-")) %*% a$fit$x)
          stopifnot(all(q > 0), all(is.finite(q)))
          a$loglik <- sum(log(q) + scale)
        }
      }
      ok <- isTRUE(a$accepted)
      mass <- if (ok) drop(basis$B %*% a$fit$x) else rep(NA_real_, 17)
      if (ok) {
        stopifnot(all(is.finite(mass)), all(mass >= 0), abs(sum(mass)-1) < 1e-8)
        mass <- mass/sum(mass)
        if (model == "Unimodal") stopifnot(slider_is_mode_zero(mass))
      }
      start <- if (ok) (1-uniform_blend)*mass + uniform_blend/17 else rep(1/17, 17)
      stopifnot(abs(sum(start)-1) < 1e-12, all(start >= uniform_blend/17-1e-12))
      if (model == "Unimodal") stopifnot(slider_is_mode_zero(start))
      j <- length(diagnostics)+1L
      weights[[j]] <- data.frame(tissue = tissue, model = model, delta = grid,
        fitted_mass = mass, starting_weight = start,
        start_source = if (ok) "fitted_mass_plus_uniform_blend" else "uniform_fallback")
      diagnostics[[j]] <- data.frame(tissue = tissue, model = model, n_genes = n,
        accepted = ok, kkt_gap = a$gap, loglik = a$loglik, status = as.character(a$status),
        mode = if (model == "Unimodal" && ok) 0 else NA_real_,
        profile_complete = ok, start_source = if (ok) "fitted_mass_plus_uniform_blend" else "uniform_fallback")
      if (ok) coefficients[[j]] <- data.frame(tissue = tissue, model = model, basis$kernels, weight = a$fit$x)
      if (model == "Smooth") densities[[i]] <- data.frame(tissue = tissue, model = model, delta = fine,
        density = if (ok) drop(basis$D %*% a$fit$x) else rep(NA_real_, length(fine)))
      fits[[j]] <- list(tissue = tissue, model = model, result = a)
    }
  }
  weights <- do.call(rbind, weights); diagnostics <- do.call(rbind, diagnostics)
  coefficients <- if (length(coefficients)) do.call(rbind, coefficients) else data.frame()
  densities <- do.call(rbind, densities)
  uni <- diagnostics[diagnostics$model == "Unimodal", ]
  labels <- setNames(paste0(uni$tissue, "\nn=", uni$n_genes, "; unimodal mode=0"), uni$tissue)
  colours <- c(Smooth = "#0072B2", Unimodal = "#D55E00")
  make_plot <- function(column, title, subtitle) {
    z <- weights; z$probability <- z[[column]]
    ggplot2::ggplot(z, ggplot2::aes(delta, probability, colour = model)) +
      ggplot2::geom_vline(xintercept = grid, linetype = "dashed", colour = "grey80", linewidth = .25) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = .35) +
      ggplot2::geom_line(linewidth = .6, na.rm = TRUE) + ggplot2::geom_point(size = 1, na.rm = TRUE) +
      ggplot2::facet_wrap(~tissue, ncol = 4, labeller = ggplot2::as_labeller(labels)) +
      ggplot2::scale_colour_manual(values = colours, labels = c("Smooth", "Unimodal: discrete uniforms, mode 0")) +
      ggplot2::scale_y_continuous(labels = function(z) paste0(round(100*z), "%")) +
      ggplot2::labs(title = title, subtitle = subtitle, x = "Delta", y = "Prior probability mass", colour = "Model",
        caption = "Lines connect 17 probabilities; they are not continuous densities. Left/right mass may differ.") +
      ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "bottom",
        panel.grid.minor = ggplot2::element_blank(), panel.grid.major.x = ggplot2::element_blank())
  }
  p <- make_plot("fitted_mass", "L=1 slider priors: smooth vs unimodal at zero", tag)
  q <- make_plot("starting_weight", "17-point priors for initializing slider",
    paste0(tag, "; ", 100*uniform_blend, "% uniform blend; minimum ", signif(100*uniform_blend/17, 4), "%"))
  bad <- diagnostics[!diagnostics$accepted, ]
  if (nrow(bad)) {
    notes <- aggregate(model ~ tissue, bad, function(z) paste(z, collapse = ", "))
    notes$label <- paste0("Unavailable: ", notes$model)
    p <- p + ggplot2::geom_text(data = notes, ggplot2::aes(x = 0, y = Inf, label = label),
      inherit.aes = FALSE, vjust = 1.3, size = 2.6, colour = "firebrick")
    q <- q + ggplot2::labs(caption = "Unavailable fits use a uniform fallback; see diagnostics.csv.")
  }
  profiles <- data.frame(tissue = uni$tissue, mode = 0, accepted = uni$accepted,
    loglik = uni$loglik, gap = uni$kkt_gap, status = uni$status)
  for (name in c("weights", "diagnostics", "profiles", "coefficients", "densities"))
    write.csv(get(name), file.path(outdir, paste0(name, ".csv")), row.names = FALSE)
  write.csv(data.frame(column = sprintf("w_%02d", 1:17), delta = grid), file.path(outdir, "delta_grid.csv"), row.names = FALSE)
  for (model in names(bases)) {
    wide <- do.call(rbind, lapply(index$tissue, function(t) {
      z <- weights[weights$tissue == t & weights$model == model, ]; z <- z[order(z$delta), ]
      data.frame(tissue = t, as.list(setNames(z$starting_weight, sprintf("w_%02d", 1:17))))
    }))
    write.csv(wide, file.path(outdir, paste0("starting_prior_", tolower(model), ".csv")), row.names = FALSE)
  }
  height <- max(5, 2.1*ceiling(nrow(index)/4)+1.5)
  for (ext in c("png", "pdf")) {
    ggplot2::ggsave(file.path(outdir, paste0("prior_estimates_17.", ext)), p,
      width = 14, height = height, dpi = 180, bg = "white", limitsize = FALSE)
    ggplot2::ggsave(file.path(outdir, paste0("starting_priors_17.", ext)), q,
      width = 14, height = height, dpi = 180, bg = "white", limitsize = FALSE)
  }
  stopifnot(identical(source_md5, tools::md5sum(source_paths)))
  answer <- list(densities = densities, weights = weights, diagnostics = diagnostics, mode_profile = profiles,
    coefficients = coefficients, fits = fits, settings = settings, row_ids = row_ids, source_md5 = source_md5,
    bases = bases, session = sessionInfo(), prior_plot = p, start_plot = q, outdir = outdir)
  saveRDS(answer, file.path(outdir, "density_comparison.rds"))
  print(p); print(q); print(diagnostics, row.names = FALSE)
  if (nrow(bad)) warning("Some fits unavailable: their exported starting priors are UNIFORM; see diagnostics.csv.")
  message("Saved comparison and 17-point starting priors to: ", outdir)
  invisible(answer)
}

# RUN: change the settings here, then run the whole file in RStudio.
{
  root <- "/project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19"
  p_cutoff <- 1e-2       # Change to 1e-3 to match the pasted example; NULL = all eligible genes.
  floor_divisor <- 5    # 20% uniform blend; 10 = 10%, 2 = 50%.
  stopifnot(length(floor_divisor) == 1, is.finite(floor_divisor), floor_divisor >= 1)
  comparison <- compare_slider_densities(
    root = root, p_cutoff = p_cutoff,
    centres = seq(-1, 1, length.out = 33), smooth_sd = 0.15,
    uniform_blend = 1/floor_divisor,
    tissues = NULL      # Or c("Thyroid", "Kidney") for a quick first look.
  )
}
