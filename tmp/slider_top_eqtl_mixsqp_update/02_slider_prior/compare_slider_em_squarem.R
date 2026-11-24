# Open this ONE file in RStudio and click Source. Edit SETTINGS below.
# Requires your original discrete-slider package, susieRSlidePrior >= 0.3.0.
# CRAN daarem and mixsqp are installed on first use if needed (see SETTINGS).
# No SQUAREM package is needed: the safeguarded SQUAREM step is written below.
# To load functions without running: options(slider_experiment.run = FALSE).
#
# Gene count, SNP count, sample size and total PVE are set below.
# Each gene: four distinct causal SNPs; their sliders are sampled from the true
# prior: probability 0.5 at zero, with triangular tails sharing the other 0.5.
# Compare EM, SQUAREM, DAAREM and online EM, including a top-eQTL starting prior.
# Near-truth initialization is a simulation diagnostic, unavailable on real data.
# Original coding: x + delta * I(x == 1); original grid: seq(-1, 1, length.out=17).
# The outer M-step pools delta_prior_counts, excluding forced-additive SNPs,
# null columns and V=0 effects, exactly as in the original slider-prior EM.
# No credible-set filtering or pseudocounts. The plotted objective is the SUM
# OF VARIATIONAL ELBOs, not an exact marginal log-likelihood.
# SQUAREM reference: https://www.jstatsoft.org/article/view/v092i07
# DAAREM reference: https://cran.r-project.org/package=daarem
# Top-eQTL empirical Bayes: https://stephenslab.github.io/mixsqp/
# Online-EM sufficient-statistic averaging: https://arxiv.org/abs/0712.4273
# All methods use variational gene fits; exact-EM guarantees do not automatically
# transfer to this nested variational implementation. Online ELBO can decrease.

.script_files <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, "")
.script_files <- .script_files[nzchar(.script_files)]
if (!length(.script_files)) {
  .script_files <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
}
.script_dir <- if (length(.script_files)) dirname(normalizePath(tail(.script_files, 1))) else getwd()

SETTINGS <- list(
  n_genes = 1000L,#1000 not good
  n_snps = 100L,
  n_individuals = 500L,
  pve = 0.40,
  n_causal = 4L,
  true_probability_at_zero = 0.50,
  step_half_width = 0.25,  # Raised starting plateau on [-0.25, 0.25], inclusive.
  step_probability_at_zero = 0.90, # Your current setting; other weights share 10%.
  near_truth_fraction = 0.90, # 90% true prior + 10% uniform; P(delta=0) = 0.4559.
  starts = c("near_truth", "top_eqtl"), # Two starts; eight method/start comparisons.
  methods = c("EM", "SQUAREM", "DAAREM", "Online EM"),
  # To compare only the data-based start, use starts="top_eqtl".
  top_eqtl_max_iter = 2000L, # Maximum SQP iterations on the cached likelihood matrix.
  top_eqtl_prior_tol = 1e-7, # Independently checked simplex KKT tolerance.
  daarem_order = 5L,
  install_missing_packages = TRUE, # daarem/mixsqp; never installs your slider package.
  maf_range = c(0.20, 0.45),  # Independent HWE SNPs; no LD in this simple example.
  seed = 123L,
  workers = 4L,            # Independent gene fits; set 1 for sequential fitting.
  fit_L = 4L,               # Known number of effects for this small experiment.
                            # Change to 10 to use the original EM's upper bound.
  min_obs = 5L,
  standardize = FALSE,      # Same convention as the original slider-prior EM.
  inner_tol = 1e-5,         # Same inner ELBO tolerance as the original EM.
  inner_max_iter = 2000L,   # Extra budget for weak, nearly zero-variance effects.
  max_evaluations = 40L,    # Gene-fit budget / n_genes, for EACH selected comparison.
  prior_tol = 1e-5,         # max(abs(EM_map(prior) - prior)).
  alpha_max = 50,
  objective_tolerance = 1e-4, # Numerical tolerance for the summed inner ELBO.
  online_batch_size = 10L,  # Sample genes, not individuals or SNPs.
  online_rho0 = 0.5,
  online_rho_offset = 10,
  online_rho_decay = 0.6,   # In (0.5, 1]; decreasing learning rate.
  online_monitor_every = 5, # Full diagnostic after this many training passes.
  online_seed = 2026L,     # Same batches for all starting priors.
  output_dir = file.path(.script_dir, "results_triangular_online"),
  # Usually leave empty. Only needed if RStudio cannot find your slider package.
  extra_library = ""
)
DELTA_GRID <- seq(-1, 1, length.out = 17L)

make_true_prior <- function(probability_at_zero = 0.5) {
  stopifnot(length(probability_at_zero) == 1L, is.finite(probability_at_zero),
            probability_at_zero > 0, probability_at_zero < 1)
  # Point mass at zero + symmetric triangular OFF-ZERO weights.
  # The tails decrease linearly to zero at delta = -1 and +1.
  tails <- pmax(0, 1 - abs(DELTA_GRID))
  tails[DELTA_GRID == 0] <- 0
  prior <- (1 - probability_at_zero) * tails / sum(tails)
  prior[DELTA_GRID == 0] <- probability_at_zero
  prior
}

make_starting_priors <- function(half_width = 0.25, true_prior = make_true_prior(),
                                near_truth_fraction = 0.90, step_probability_at_zero = 0.70) {
  stopifnot(length(half_width) == 1L, is.finite(half_width), half_width > 0, half_width < 1)
  stopifnot(length(step_probability_at_zero) == 1L, is.finite(step_probability_at_zero),
            step_probability_at_zero > 0, step_probability_at_zero < 1)
  stopifnot(valid_prior(true_prior), length(near_truth_fraction) == 1L,
    is.finite(near_truth_fraction), near_truth_fraction >= 0, near_truth_fraction <= 1)
  middle <- abs(DELTA_GRID) <= half_width
  left <- DELTA_GRID < -half_width; right <- DELTA_GRID > half_width
  step <- numeric(length(DELTA_GRID))
  # Preserve the original step's relative heights away from zero.
  step[middle] <- 0.50 / sum(middle)
  step[left] <- 0.25 / sum(left)
  step[right] <- 0.25 / sum(right)
  at_zero <- DELTA_GRID == 0
  step[at_zero] <- 0
  step <- (1 - step_probability_at_zero) * step / sum(step)
  step[at_zero] <- step_probability_at_zero
  uniform <- rep(1 / 17, 17L)
  list(uniform = uniform, step = step,
       near_truth = near_truth_fraction * true_prior + (1 - near_truth_fraction) * uniform)
}

check_slider_package <- function(extra_library = "") {
  if (nzchar(extra_library)) .libPaths(c(extra_library, .libPaths()))
  if (!requireNamespace("susieRSlidePrior", quietly = TRUE)) {
    stop("Load/install your original susieRSlidePrior package (>= 0.3.0), ",
         "or set SETTINGS$extra_library to its R library directory.")
  }
  if (getNamespaceVersion("susieRSlidePrior") < package_version("0.3.0")) {
    stop("susieRSlidePrior >= 0.3.0 is required for delta_prior_counts.")
  }
}

check_daarem_package <- function(config) {
  if (!"DAAREM" %in% config$methods) return(invisible(NULL))
  if (!requireNamespace("daarem", quietly = TRUE) && isTRUE(config$install_missing_packages)) {
    message("Installing the CRAN daarem package (one-time setup) ...")
    install.packages("daarem", repos = "https://cloud.r-project.org", type = "source")
  }
  if (!requireNamespace("daarem", quietly = TRUE))
    stop("Install DAAREM once with install.packages('daarem'), then Source again.")
}

check_mixsqp_package <- function(config) {
  if (!"top_eqtl" %in% config$starts) return(invisible(NULL))
  if (!requireNamespace("mixsqp", quietly = TRUE) && isTRUE(config$install_missing_packages)) {
    message("Installing the CRAN mixsqp package (one-time setup) ...")
    install.packages("mixsqp", repos = "https://cloud.r-project.org")
  }
  if (!requireNamespace("mixsqp", quietly = TRUE))
    stop("Install mixsqp once with install.packages('mixsqp'), then Source again.")
}

validate_settings <- function(config) {
  for (key in c("n_genes", "n_snps", "n_individuals", "n_causal", "fit_L", "min_obs",
                "inner_max_iter", "max_evaluations", "workers", "online_batch_size",
                "top_eqtl_max_iter", "daarem_order")) {
    x <- config[[key]]
    if (length(x) != 1L || !is.finite(x) || x < 1 || x != as.integer(x))
      stop(key, " must be a positive integer.")
  }
  stopifnot(length(config$starts) > 0L, !anyDuplicated(config$starts),
    all(config$starts %in% c("uniform", "step", "near_truth", "top_eqtl")),
    length(config$methods) > 0L, !anyDuplicated(config$methods),
    all(config$methods %in% c("EM", "SQUAREM", "DAAREM", "Online EM")),
    is.finite(config$top_eqtl_prior_tol), config$top_eqtl_prior_tol > 0,
    is.logical(config$install_missing_packages), length(config$install_missing_packages) == 1L,
    !is.na(config$install_missing_packages))
  stopifnot(config$n_snps >= config$n_causal, config$n_individuals >= 50L,
            config$fit_L <= config$n_snps, config$pve > 0, config$pve < 1,
            config$true_probability_at_zero > 0, config$true_probability_at_zero < 1,
            length(config$near_truth_fraction) == 1L, is.finite(config$near_truth_fraction),
            config$near_truth_fraction >= 0, config$near_truth_fraction <= 1,
            length(config$step_probability_at_zero) == 1L, is.finite(config$step_probability_at_zero),
            config$step_probability_at_zero > 0, config$step_probability_at_zero < 1,
            is.finite(config$step_half_width), config$step_half_width > 0, config$step_half_width < 1,
            length(config$maf_range) == 2L, all(is.finite(config$maf_range)),
            config$maf_range[1] > 0, config$maf_range[2] <= .5,
            config$maf_range[1] <= config$maf_range[2],
            3 * config$min_obs <= config$n_individuals,
            config$inner_tol > 0, config$prior_tol > 0,
            is.finite(config$alpha_max), config$alpha_max >= 1,
            config$objective_tolerance >= 0, config$max_evaluations >= 5L,
            config$online_rho0 > 0, config$online_rho0 <= 1,
            config$online_rho_offset > 0, config$online_rho_decay > 0.5,
            config$online_rho_decay <= 1, config$online_monitor_every > 0,
            length(config$online_seed) == 1L, is.finite(config$online_seed))
}

simulate_slider_genes <- function(config) {
  validate_settings(config)
  set.seed(config$seed)
  true_prior <- make_true_prior(config$true_probability_at_zero)
  genes <- vector("list", config$n_genes)
  for (i in seq_along(genes)) {
    n <- config$n_individuals; p <- config$n_snps
    maf <- runif(p, config$maf_range[1], config$maf_range[2])
    X <- matrix(0, n, p)
    # Condition on genotype class counts >= min_obs, so every simulated SNP is
    # eligible to inform the slider prior. No causal-information filter is used.
    for (j in seq_len(p)) {
      for (attempt in seq_len(1000L)) {
        X[, j] <- rbinom(n, 2, maf[j])
        if (all(tabulate(X[, j] + 1L, nbins = 3L) >= config$min_obs)) break
      }
      if (attempt == 1000L && any(tabulate(X[, j] + 1L, nbins = 3L) < config$min_obs))
        stop("Cannot generate supported genotypes; increase n or the minimum MAF.")
    }
    colnames(X) <- sprintf("snp_%03d", seq_len(p))
    causal <- sample.int(p, config$n_causal)
    delta <- sample(DELTA_GRID, config$n_causal, replace = TRUE, prob = true_prior)
    Z <- X[, causal, drop = FALSE]
    for (j in seq_len(config$n_causal)) Z[, j] <- Z[, j] + delta[j] * (Z[, j] == 1)
    Z <- scale(Z)
    beta <- sample(c(-1, 1), config$n_causal, replace = TRUE)
    # Equal individual contribution variances; a common rescaling accounts for
    # finite-sample cross-covariances, giving var(genetic_signal) exactly PVE.
    beta <- beta * sqrt(config$pve / var(drop(Z %*% beta)))
    signal <- drop(Z %*% beta)
    noise <- rnorm(n, sd = sqrt(1 - config$pve))
    genes[[i]] <- list(id = sprintf("gene_%03d", i), X = X, y = signal + noise,
      causal = data.frame(gene = sprintf("gene_%03d", i), snp = colnames(X)[causal],
        index = causal, coding = ifelse(delta == 0, "additive",
          ifelse(delta == -1, "recessive", ifelse(delta == 1, "dominant",
            ifelse(delta < 0, "partial_recessive", "partial_dominant")))),
        delta = delta, beta_standardized = beta,
        individual_signal_variance = beta^2),
      diagnostics = data.frame(gene = sprintf("gene_%03d", i),
        target_pve = config$pve, genetic_variance = var(signal),
        theoretical_noise_variance = 1 - config$pve, sampled_noise_variance = var(noise),
        phenotype_variance = var(signal + noise),
        genetic_over_phenotype_variance = var(signal) / var(signal + noise)))
  }
  genes
}

fit_slider_gene <- function(gene, prior, config, anchor = NULL) {
  args <- list(X = gene$X, y = gene$y, L = config$fit_L,
    delta_grid = DELTA_GRID, delta_prior = prior, min_obs = config$min_obs,
    standardize = config$standardize, estimate_prior_method = "EM",
    max_iter = config$inner_max_iter, tol = config$inner_tol,
    coverage = NULL, cache_heterozygotes = TRUE, verbose = FALSE)
  if (!is.null(anchor)) args$model_init <- anchor
  # The additive sufficient-statistics hint does not apply to the slider model.
  fit <- suppressMessages(do.call(susieRSlidePrior::susie, args))
  fit$call <- NULL
  if (!isTRUE(fit$converged)) stop(gene$id, ": inner slider fit did not converge.")
  if (!length(fit$elbo) || !is.finite(tail(fit$elbo, 1L))) stop("Nonfinite gene ELBO.")
  fit
}

slider_counts <- function(fit, prior) {
  counts <- fit$delta_prior_counts
  stopifnot(inherits(fit, "susie_slide"),
            isTRUE(all.equal(as.numeric(fit$delta_grid), DELTA_GRID, tolerance = 1e-12)),
            isTRUE(all.equal(as.numeric(fit$delta_prior), as.numeric(prior), tolerance = 1e-10)),
            is.matrix(counts), nrow(counts) == nrow(fit$alpha), ncol(counts) == 17L,
            all(is.finite(counts)), all(counts >= 0))
  V <- rep(fit$V, length.out = nrow(counts))
  counts[V == 0, ] <- 0
  free <- !fit$delta_forced & seq_len(ncol(fit$alpha)) <= fit$input_p
  expected <- rowSums(fit$alpha[, free, drop = FALSE]); expected[V == 0] <- 0
  stopifnot(all(abs(rowSums(counts) - expected) < 1e-7),
            all(counts[, prior == 0, drop = FALSE] < 1e-12))
  unname(colSums(counts))
}

valid_prior <- function(w) {
  length(w) == 17L && all(is.finite(w)) && all(w >= 0) && abs(sum(w) - 1) < 1e-7
}

# Rank every SNP using its marginal additive association, with an intercept.
# No causal labels or true slider probabilities enter this initializer.
select_top_eqtl <- function(gene) {
  X <- scale(gene$X, center = TRUE, scale = FALSE)
  y <- gene$y - mean(gene$y)
  ss <- colSums(X^2); yy <- sum(y^2)
  stopifnot(is.finite(yy), yy > 0, any(ss > 0))
  r2 <- rep(-Inf, ncol(X)); ok <- ss > 0
  r2[ok] <- pmin(1, drop(crossprod(X[, ok, drop = FALSE], y))^2 / (ss[ok] * yy))
  j <- which.max(r2)
  list(index = j, snp = colnames(gene$X)[j], additive_r2 = r2[j])
}

# One uniform-prior, L=1 fit calibrates V and residual variance. Cache the 17
# Gaussian-integrated likelihoods at those fixed nuisance estimates. Prior
# updates below then need only a small genes-by-17 matrix, not more gene fits.
top_eqtl_evidence <- function(gene, config) {
  selected <- select_top_eqtl(gene)
  one <- list(id = gene$id, X = gene$X[, selected$index, drop = FALSE], y = gene$y)
  cfg <- config; cfg$fit_L <- 1L
  fit <- fit_slider_gene(one, rep(1/17, 17L), cfg)
  active <- fit$V[1] > 0 && !fit$delta_forced[1]
  logbf <- numeric(17L)
  if (active) {
    sc <- as.numeric(fit$X_column_scale_factors[1])
    x <- (one$X[, 1] - mean(one$X[, 1])) / sc
    h <- ((one$X[, 1] == 1) - mean(one$X[, 1] == 1)) / sc
    y <- one$y - mean(one$y)
    V <- fit$V[1]; sigma2 <- fit$sigma2
    logbf <- vapply(DELTA_GRID, function(delta) {
      z <- x + delta * h; zz <- sum(z^2); zy <- sum(z * y)
      -.5 * log1p(V * zz / sigma2) + .5 * V * zy^2 / (sigma2 * (sigma2 + V * zz))
    }, numeric(1))
  }
  stopifnot(all(is.finite(logbf)))
  # The null likelihood is constant across slider columns. Both full log L_ij
  # and log Bayes factors give exactly the same mixture-weight optimum.
  y_centered <- one$y - mean(one$y)
  log_null <- -.5 * length(y_centered) * log(2 * pi * fit$sigma2) -
    sum(y_centered^2) / (2 * fit$sigma2)
  loglik <- logbf + log_null
  if (fit$delta_forced[1]) loglik[] <- NA_real_ # Excluded: no free slider likelihood.
  list(logbf = logbf, loglik = loglik, record = data.frame(gene = gene$id, snp = selected$snp,
    index = selected$index, additive_r2 = selected$additive_r2, used = active,
    reason = if (fit$delta_forced[1]) "forced_additive" else if (!active) "zero_effect_variance" else "used",
    prior_variance = fit$V[1], residual_variance = fit$sigma2, inner_iterations = fit$niter))
}

# For fixed L_ij, maximize sum_i log(sum_j pi_j L_ij) on the simplex.
# Rows are top eQTLs; columns are the 17 slider values. These are likelihoods,
# not posterior means. Recompute KKT conditions on the original full matrix:
# an EM residual alone can falsely certify a zero-weight, nonoptimal boundary.
slider_mixture_diagnostics <- function(log_likelihood, prior) {
  stopifnot(is.matrix(log_likelihood), nrow(log_likelihood) > 0L,
    ncol(log_likelihood) == length(prior), valid_prior(prior),
    all(is.finite(log_likelihood) | log_likelihood == -Inf))
  offset <- apply(log_likelihood, 1L, max)
  stopifnot(all(is.finite(offset)))
  likelihood <- exp(log_likelihood - offset)
  density <- drop(likelihood %*% prior)
  stopifnot(all(is.finite(density)), all(density > 0))
  gradient <- colMeans(likelihood / density)
  list(log_likelihood = sum(log(density) + offset),
    kkt_residual = max(0, gradient - 1, abs(prior * (gradient - 1))),
    em_residual = max(abs(prior * gradient - prior)), gradient = gradient)
}

fit_slider_mixture_prior <- function(log_likelihood, config) {
  if (!requireNamespace("mixsqp", quietly = TRUE)) stop("The mixsqp package is required.")
  uniform <- rep(1/17, 17L)
  baseline <- slider_mixture_diagnostics(log_likelihood, uniform)
  solver <- mixsqp::mixsqp(log_likelihood, log = TRUE, x0 = uniform,
    control = list(verbose = FALSE, tol.svd = 0, eps = 0,
      maxiter.sqp = config$top_eqtl_max_iter, convtol.sqp = config$top_eqtl_prior_tol,
      convtol.activeset = min(1e-10, config$top_eqtl_prior_tol / 100),
      zero.threshold.solution = 1e-12))
  # An unfinished solver can return weights that do not sum to one. Normalize
  # for use as a prior, then check the actual simplex objective and KKT residual.
  stopifnot(length(solver$x) == 17L, all(is.finite(solver$x)),
    all(solver$x >= 0), sum(solver$x) > 0)
  prior <- unname(solver$x / sum(solver$x))
  diagnostic <- slider_mixture_diagnostics(log_likelihood, prior)
  if (diagnostic$log_likelihood < baseline$log_likelihood - 1e-8 * nrow(log_likelihood))
    stop("mixsqp returned a worse likelihood than the uniform start; inspect the likelihood matrix.")
  status <- if (diagnostic$kkt_residual <= config$top_eqtl_prior_tol) "converged" else "not_converged"
  list(prior = prior, status = status, diagnostic = diagnostic,
    uniform_log_likelihood = baseline$log_likelihood, solver = solver)
}

learn_top_eqtl_start <- function(genes, config) {
  start <- proc.time()[["elapsed"]]
  message("Estimating the top-eQTL empirical-Bayes prior with mixsqp ...")
  evidence <- lapply(seq_along(genes), function(i) {
    ans <- top_eqtl_evidence(genes[[i]], config)
    if (i %% 100L == 0L) message("Top-eQTL preparation: ", i, "/", length(genes))
    ans
  })
  selected <- do.call(rbind, lapply(evidence, `[[`, "record"))
  logbf <- do.call(rbind, lapply(evidence, `[[`, "logbf"))
  loglik <- do.call(rbind, lapply(evidence, `[[`, "loglik"))
  dimnames(logbf) <- dimnames(loglik) <- list(selected$gene, sprintf("delta_%+.3f", DELTA_GRID))
  prior <- rep(1/17, 17L); iterations <- 0L; residual <- NA_real_
  history <- data.frame(); status <- "no_informative_top_eqtls"; solution <- NULL
  if (any(selected$used)) {
    solution <- fit_slider_mixture_prior(loglik[selected$used, , drop = FALSE], config)
    prior <- solution$prior; status <- solution$status
    residual <- solution$diagnostic$em_residual
    history <- data.frame(iteration = seq_len(nrow(solution$solver$progress)), solution$solver$progress)
    iterations <- nrow(history)
    if (status != "converged") warning("Top-eQTL mixsqp estimate did not meet the KKT tolerance.")
  }
  stopifnot(valid_prior(prior))
  list(prior = prior, raw_prior = prior, selected = selected, log_bayes_factors = logbf,
    log_likelihoods = loglik, mixture_fit = solution, history = history,
    summary = data.frame(method = "mixsqp", status = status,
      solver_status = if (is.null(solution)) NA_character_ else solution$solver$status,
      selected_genes = length(genes),
      informative_genes = sum(selected$used), single_snp_fits = length(genes),
      inner_iterations = sum(selected$inner_iterations), weight_updates = iterations,
      kkt_residual = if (is.null(solution)) NA_real_ else solution$diagnostic$kkt_residual,
      log_likelihood = if (is.null(solution)) NA_real_ else solution$diagnostic$log_likelihood,
      uniform_log_likelihood = if (is.null(solution)) NA_real_ else solution$uniform_log_likelihood,
      residual = residual, seconds = proc.time()[["elapsed"]] - start))
}

# This evaluator is a pure function of the prior: the common anchor fits are
# frozen for the entire comparison, never replaced by a previous trial fit.
# Re-optimizing each inner fit approximates an EM map for the variational model.
# SQUAREM therefore accelerates variational EM, not exact marginal-likelihood EM.
slider_worker_evaluate <- function(i, prior) {
  fit <- fit_slider_gene(SLIDER_GENES[[i]], prior, SLIDER_CONFIG, SLIDER_ANCHORS[[i]])
  list(counts = slider_counts(fit, prior), objective = tail(fit$elbo, 1L),
       inner_iterations = fit$niter)
}

make_slider_cluster <- function(config) {
  cores <- parallel::detectCores(logical = FALSE)
  if (is.na(cores)) cores <- 1L
  workers <- min(config$workers, config$n_genes, cores)
  if (workers <= 1L) return(NULL)
  cluster <- parallel::makePSOCKcluster(workers,
    outfile = file.path(config$output_dir, "workers.log"), rscript_args = "--vanilla",
    master = "127.0.0.1", setup_timeout = 30)
  ok <- FALSE
  on.exit(if (!ok) parallel::stopCluster(cluster), add = TRUE)
  invisible(parallel::clusterCall(cluster, function(paths) {
    .libPaths(paths)
    if (!requireNamespace("susieRSlidePrior", quietly = TRUE))
      stop("A worker cannot load susieRSlidePrior.")
    NULL
  }, .libPaths()))
  ok <- TRUE
  cluster
}

make_slider_evaluator <- function(genes, anchors, config, cluster = NULL) {
  force(genes); force(anchors); force(config); force(cluster)
  if (!is.null(cluster)) {
    exports <- list(SLIDER_GENES = genes, SLIDER_ANCHORS = anchors, SLIDER_CONFIG = config,
      DELTA_GRID = DELTA_GRID, fit_slider_gene = fit_slider_gene,
      slider_counts = slider_counts, slider_worker_evaluate = slider_worker_evaluate)
    parallel::clusterExport(cluster, names(exports), envir = list2env(exports))
  }
  function(prior, gene_indices = seq_along(genes)) {
    stopifnot(valid_prior(prior))
    stopifnot(length(gene_indices) >= 1L, !anyDuplicated(gene_indices),
              all(gene_indices %in% seq_along(genes)))
    prior <- as.numeric(prior / sum(prior))
    if (is.null(cluster)) {
      results <- lapply(gene_indices, function(i) {
        fit <- fit_slider_gene(genes[[i]], prior, config, anchors[[i]])
        list(counts = slider_counts(fit, prior), objective = tail(fit$elbo, 1L),
             inner_iterations = fit$niter)
      })
    } else {
      results <- parallel::parLapplyLB(cluster, gene_indices, slider_worker_evaluate,
                                      prior = prior, chunk.size = 1L)
    }
    # parLapplyLB returns input order, so serial and parallel sums are identical.
    counts <- Reduce(`+`, lapply(results, `[[`, "counts"))
    objective <- sum(vapply(results, `[[`, numeric(1), "objective"))
    inner_iterations <- sum(vapply(results, `[[`, numeric(1), "inner_iterations"))
    if (sum(counts) <= 0 && length(gene_indices) == length(genes))
      stop("No active, free slider posterior mass in the full dataset.")
    next_prior <- if (sum(counts) > 0) counts / sum(counts) else prior
    list(prior = prior, next_prior = next_prior, counts = counts,
         objective = objective, residual = max(abs(next_prior - prior)),
         inner_iterations = inner_iterations, n_genes = length(gene_indices))
  }
}

learn_slider_prior <- function(method = c("EM", "SQUAREM"), evaluate, initial,
                               true_prior, config, start_name = "uniform") {
  method <- match.arg(method)
  run_name <- paste(method, start_name, sep = " / ")
  n_eval <- inner_iterations <- 0L
  start <- proc.time()[["elapsed"]]
  timed_evaluate <- function(prior) {
    if (n_eval >= config$max_evaluations) stop("Internal evaluation budget exceeded.")
    value <- evaluate(prior)
    n_eval <<- n_eval + 1L
    inner_iterations <<- inner_iterations + value$inner_iterations
    value
  }
  current <- timed_evaluate(initial)
  history <- list(); weights <- list()
  record <- function(iteration, alpha, accelerated) {
    history[[length(history) + 1L]] <<- data.frame(method = method, start = start_name,
      run = run_name, iteration = iteration,
      evaluations = n_eval, gene_fits = n_eval * config$n_genes,
      training_gene_fits = n_eval * config$n_genes, monitoring_gene_fits = 0L,
      full_evaluations = n_eval, batch_updates = 0L,
      inner_iterations = inner_iterations, seconds = proc.time()[["elapsed"]] - start,
      elbo = current$objective, residual = current$residual,
      l1_truth = sum(abs(current$prior - true_prior)), alpha = alpha,
      accelerated = accelerated, rho = NA_real_)
    weights[[length(weights) + 1L]] <<- data.frame(method = method, start = start_name,
      run = run_name, iteration = iteration,
      delta = DELTA_GRID, probability = current$prior)
  }
  record(0L, NA_real_, FALSE)
  iteration <- 0L; status <- "evaluation_budget"
  repeat {
    if (current$residual < config$prior_tol) { status <- "converged"; break }
    if (n_eval >= config$max_evaluations) break
    iteration <- iteration + 1L
    old <- current
    first <- timed_evaluate(old$next_prior)
    selected <- first; alpha_used <- 1; accelerated <- FALSE
    if (method == "SQUAREM" && n_eval < config$max_evaluations) {
      second <- timed_evaluate(first$next_prior)
      ordinary <- list(old, first, second)
      selected <- ordinary[[which.max(vapply(ordinary, `[[`, numeric(1), "objective"))]]
      r <- first$prior - old$prior
      v <- second$prior - 2 * first$prior + old$prior
      if (sum(v^2) > .Machine$double.eps^2) {
        alpha <- min(config$alpha_max, max(1, sqrt(sum(r^2) / sum(v^2))))
        for (attempt in 0:10) {
          if (alpha <= 1 + 1e-8 || n_eval + 2L > config$max_evaluations) break
          proposal <- old$prior + 2 * alpha * r + alpha^2 * v
          # Backtrack to the probability simplex; do not clip negative weights.
          if (valid_prior(proposal)) {
            extrapolated <- timed_evaluate(proposal)
            stabilized <- timed_evaluate(extrapolated$next_prior)
            if (stabilized$objective >= selected$objective - config$objective_tolerance) {
              selected <- stabilized; alpha_used <- alpha; accelerated <- TRUE
              break
            }
          }
          alpha <- (alpha + 1) / 2
        }
      }
    }
    if (selected$objective < old$objective - config$objective_tolerance ||
        (identical(selected$prior, old$prior) && selected$residual >= config$prior_tol)) {
      # Finite-tolerance, nonconvex inner fits can break ideal EM monotonicity.
      # Report the issue explicitly instead of claiming convergence.
      current <- old; status <- "inner_fit_stall"
      record(iteration, alpha_used, FALSE)
      warning(run_name, ": inner-fit objective stalled; try tighter inner_tol or another seed.")
      break
    }
    current <- selected
    record(iteration, alpha_used, accelerated)
    if (iteration %% 5L == 0L || n_eval >= config$max_evaluations)
      message(sprintf("%s: %d fits of all genes; ELBO %.4f; prior residual %.3g",
                      run_name, n_eval, current$objective, current$residual))
  }
  list(prior = current$prior, counts = current$counts, status = status,
       history = do.call(rbind, history), weights = do.call(rbind, weights),
       summary = data.frame(method = method, start = start_name, run = run_name,
         status = status, iterations = iteration, batch_updates = 0L,
         evaluations = n_eval, gene_fits = n_eval * config$n_genes,
         training_gene_fits = n_eval * config$n_genes, monitoring_gene_fits = 0L,
         full_evaluations = n_eval,
         inner_iterations = inner_iterations, seconds = proc.time()[["elapsed"]] - start,
         elbo = current$objective, residual = current$residual,
         l1_truth = sum(abs(current$prior - true_prior))))
}

# DAAREM uses log-ratios on the initial prior's positive support. Exact zeros
# from mixsqp stay zero, as in EM/SQUAREM/online EM; no mass is blended in.
# The numerical floor applies only within that support to prevent underflow.
prior_to_logratio <- function(w, support = seq_len(17L), reference = 9L) {
  stopifnot(valid_prior(w), length(support) >= 1L, reference %in% support)
  z <- log(pmax(w, .Machine$double.xmin))
  unname(z[setdiff(support, reference)] - z[reference])
}
logratio_to_prior <- function(z, support = seq_len(17L), reference = 9L) {
  stopifnot(length(z) == length(support) - 1L, all(is.finite(z)), reference %in% support)
  eta <- rep(-Inf, 17L); eta[reference] <- 0
  eta[setdiff(support, reference)] <- z
  w <- numeric(17L)
  w[support] <- pmax(exp(eta[support] - max(eta[support])), .Machine$double.xmin)
  unname(w / sum(w))
}

learn_daarem_slider_prior <- function(evaluate, initial, true_prior, config,
                                      start_name = "uniform") {
  if (!requireNamespace("daarem", quietly = TRUE)) stop("The daarem package is required.")
  method <- "DAAREM"; run_name <- paste(method, start_name, sep = " / ")
  support <- which(initial > 0)
  reference <- if (9L %in% support) 9L else support[which.max(initial[support])]
  encode <- function(w) prior_to_logratio(w, support, reference)
  decode <- function(z) logratio_to_prior(z, support, reference)
  start <- proc.time()[["elapsed"]]; n_eval <- inner_iterations <- 0L
  history <- weights <- evaluation_log <- list()
  cache <- new.env(parent = emptyenv()); current <- NULL; last_prior <- NULL
  iteration <- -1L; status <- "iteration_limit"
  # A dedicated condition bypasses the package's internal try(error) fallback.
  # Budget/convergence control must not be mistaken for a failed proposal.
  halt <- function(reason) stop(structure(list(message = reason, call = NULL,
    reason = reason), class = c("slider_daarem_stop", "condition")))
  get_evaluation <- function(z) {
    w <- decode(z)
    key <- paste(sprintf("%.17g", w), collapse = ",")
    if (exists(key, envir = cache, inherits = FALSE)) return(get(key, envir = cache))
    if (n_eval >= config$max_evaluations) halt("evaluation_budget")
    value <- evaluate(w)
    n_eval <<- n_eval + 1L
    inner_iterations <<- inner_iterations + value$inner_iterations
    assign(key, value, envir = cache)
    evaluation_log[[n_eval]] <<- data.frame(start = start_name, evaluation = n_eval,
      seconds = proc.time()[["elapsed"]] - start, elbo = value$objective,
      residual = value$residual, probability_at_zero = w[9L])
    if (n_eval %% 5L == 0L) message(sprintf(
      "%s: %d full evaluations (including trials); trial ELBO %.4f",
      run_name, n_eval, value$objective))
    value
  }
  record <- function() {
    changed <- is.null(last_prior) || !identical(last_prior, current$prior)
    if (changed) iteration <<- iteration + 1L
    index <- if (changed) length(history) + 1L else length(history)
    history[[index]] <<- data.frame(method = method, start = start_name, run = run_name,
      iteration = iteration, evaluations = n_eval, gene_fits = n_eval * config$n_genes,
      training_gene_fits = n_eval * config$n_genes, monitoring_gene_fits = 0L,
      full_evaluations = n_eval, batch_updates = 0L, inner_iterations = inner_iterations,
      seconds = proc.time()[["elapsed"]] - start, elbo = current$objective,
      residual = current$residual, l1_truth = sum(abs(current$prior - true_prior)),
      alpha = NA_real_, accelerated = NA, rho = NA_real_)
    weights[[index]] <<- data.frame(method = method, start = start_name, run = run_name,
      iteration = iteration, delta = DELTA_GRID, probability = current$prior)
    last_prior <<- current$prior
  }
  fixed_point <- function(z) {
    # fixptfn is called on an accepted iterate. Trial objective calls are logged
    # separately, so rejected proposals are never plotted as accepted estimates.
    current <<- get_evaluation(z)
    record()
    if (current$residual < config$prior_tol) halt("converged")
    encode(current$next_prior)
  }
  objective <- function(z) get_evaluation(z)$objective # DAAREM MAXIMIZES this.
  package_result <- tryCatch({
    # A one-point prior has no free simplex coordinates; score its fixed point.
    if (length(support) == 1L) fixed_point(encode(initial))
    answer <- daarem::daarem(par = encode(initial), fixptfn = fixed_point,
      objfn = objective, control = list(maxiter = config$max_evaluations + 1L,
        order = config$daarem_order, tol = .Machine$double.eps,
        mon.tol = config$objective_tolerance, cycl.mon.tol = 0,
        convtype = "param", intermed = TRUE))
    current <- get_evaluation(answer$par)
    status <- if (current$residual < config$prior_tol) "converged" else
      if (n_eval >= config$max_evaluations) "evaluation_budget" else "iteration_limit"
    answer
  }, slider_daarem_stop = function(e) { status <<- e$reason; NULL })
  stopifnot(!is.null(current))
  record() # Charge trials spent since the last accepted point, even on budget exit.
  list(prior = current$prior, counts = current$counts, status = status,
    history = do.call(rbind, history), weights = do.call(rbind, weights),
    evaluation_log = do.call(rbind, evaluation_log), package_result = package_result,
    coordinates = list(support = support, reference = reference,
                       number_of_logratios = length(support) - 1L),
    summary = data.frame(method = method, start = start_name, run = run_name,
      status = status, iterations = iteration, batch_updates = 0L, evaluations = n_eval,
      gene_fits = n_eval * config$n_genes, training_gene_fits = n_eval * config$n_genes,
      monitoring_gene_fits = 0L, full_evaluations = n_eval, inner_iterations = inner_iterations,
      seconds = proc.time()[["elapsed"]] - start, elbo = current$objective,
      residual = current$residual, l1_truth = sum(abs(current$prior - true_prior))))
}

# Online EM averages UNNORMALIZED posterior counts per gene, then normalizes.
# Averaging normalized gene/batch priors would incorrectly give equal weight to
# batches with different amounts of active, free posterior mass.
online_count_update <- function(statistics, batch_counts, batch_n, rho) {
  stopifnot(length(statistics) == 17L, length(batch_counts) == 17L,
    all(is.finite(statistics)), all(statistics >= 0),
    all(is.finite(batch_counts)), all(batch_counts >= 0),
    batch_n >= 1, rho > 0, rho <= 1)
  (1 - rho) * statistics + rho * batch_counts / batch_n
}

learn_online_slider_prior <- function(evaluate, initial, true_prior, config,
                                      start_name = "uniform") {
  method <- "Online EM"; run_name <- paste(method, start_name, sep = " / ")
  n <- config$n_genes; max_fits <- config$max_evaluations * n
  batch_size <- min(config$online_batch_size, n)
  gene_fits <- training_fits <- monitoring_fits <- full_evaluations <- 0L
  inner_iterations <- iteration <- 0L
  history <- weights <- batch_log <- list()
  start <- proc.time()[["elapsed"]]
  timed_evaluate <- function(prior, indices, monitoring = FALSE) {
    stopifnot(gene_fits + length(indices) <= max_fits)
    value <- evaluate(prior, indices)
    gene_fits <<- gene_fits + length(indices)
    full_evaluations <<- full_evaluations + as.integer(length(indices) == n)
    if (monitoring) {
      monitoring_fits <<- monitoring_fits + length(indices)
    } else training_fits <<- training_fits + length(indices)
    inner_iterations <<- inner_iterations + value$inner_iterations
    value
  }
  current <- timed_evaluate(initial, seq_len(n), monitoring = TRUE)
  prior <- current$prior
  # Initialize the count scale from active mass, while retaining the requested
  # starting probabilities exactly. No full-data EM update initializes shape.
  statistics <- prior * sum(current$counts) / n
  stopifnot(sum(statistics) > 0)
  record <- function(rho) {
    history[[length(history) + 1L]] <<- data.frame(method = method, start = start_name,
      run = run_name, iteration = iteration, evaluations = gene_fits / n,
      gene_fits = gene_fits, training_gene_fits = training_fits,
      monitoring_gene_fits = monitoring_fits, full_evaluations = full_evaluations,
      batch_updates = iteration, inner_iterations = inner_iterations,
      seconds = proc.time()[["elapsed"]] - start, elbo = current$objective,
      residual = current$residual, l1_truth = sum(abs(prior - true_prior)),
      alpha = NA_real_, accelerated = FALSE, rho = rho)
    weights[[length(weights) + 1L]] <<- data.frame(method = method, start = start_name,
      run = run_name, iteration = iteration, delta = DELTA_GRID, probability = prior)
  }
  record(NA_real_)
  set.seed(config$online_seed) # Paired batch sequence for all three starts.
  next_monitor <- config$online_monitor_every * n
  repeat {
    # Reserve a full pass to score the FINAL prior. Monitoring fits are charged
    # to exactly the same total gene-fit budget as EM/SQUAREM trial evaluations.
    size <- min(batch_size, max_fits - gene_fits - n)
    if (size < 1L) break
    iteration <- iteration + 1L
    indices <- sample.int(n, size, replace = FALSE)
    rho <- config$online_rho0 *
      (config$online_rho_offset / (config$online_rho_offset + iteration - 1))^config$online_rho_decay
    batch <- timed_evaluate(prior, indices)
    statistics <- online_count_update(statistics, batch$counts, size, rho)
    if (sum(statistics) <= 0) stop("Online EM has no active posterior mass.")
    prior <- statistics / sum(statistics)
    batch_log[[iteration]] <- data.frame(start = start_name, update = iteration,
      size = size, rho = rho, genes = paste(indices, collapse = ","))
    final <- max_fits - gene_fits <= n
    # Near the end, skip an intermediate diagnostic if it would prevent any
    # further update plus final scoring; use that work for more batch updates.
    periodic <- training_fits >= next_monitor && max_fits - gene_fits > 2 * n
    if (periodic || final) {
      current <- timed_evaluate(prior, seq_len(n), monitoring = TRUE)
      prior <- current$prior
      record(rho)
      next_monitor <- training_fits + config$online_monitor_every * n
      message(sprintf("%s: %.1f total passes; %d batches; ELBO %.4f; prior residual %.3g",
                      run_name, gene_fits / n, iteration, current$objective, current$residual))
    }
  }
  # Small updates from a declining rho are NOT a convergence criterion. The
  # full-data residual is reported only as a diagnostic; stopping is budgeted.
  list(prior = prior, counts = current$counts, statistics = statistics,
    status = "evaluation_budget", history = do.call(rbind, history),
    weights = do.call(rbind, weights), batches = do.call(rbind, batch_log),
    summary = data.frame(method = method, start = start_name, run = run_name,
      status = "evaluation_budget", iterations = iteration, batch_updates = iteration,
      evaluations = gene_fits / n, gene_fits = gene_fits,
      training_gene_fits = training_fits, monitoring_gene_fits = monitoring_fits,
      full_evaluations = full_evaluations, inner_iterations = inner_iterations,
      seconds = proc.time()[["elapsed"]] - start, elbo = current$objective,
      residual = current$residual, l1_truth = sum(abs(prior - true_prior))))
}

plot_slider_comparison <- function(result, path = NULL, view = c("priors", "convergence")) {
  view <- match.arg(view)
  n_starts <- length(result$initial_priors)
  wide_plot <- n_starts > 2L
  if (!is.null(path)) {
    png(path, width = if (view == "priors" && wide_plot) 2400 else 1800,
        height = 1400, res = 160)
    on.exit(dev.off(), add = TRUE)
  } else {
    oldpar <- par(no.readonly = TRUE); on.exit(par(oldpar), add = TRUE)
  }
  par(mfrow = if (view == "priors" && wide_plot) c(2, 3) else c(2, 2),
      mar = c(4.4, 5.6, 3, 1), las = 1)
  methods <- unique(result$summary$method)
  colors <- c(EM = "#2364AA", SQUAREM = "#D95F02", DAAREM = "#913FC0",
              "Online EM" = "#16836B")[methods]
  styles <- c(uniform = 1, step = 2, near_truth = 3, top_eqtl = 4)[names(result$initial_priors)]
  start_labels <- c(uniform = "Uniform start", step = "Step start",
                    near_truth = "Near-truth start", top_eqtl = "Top-eQTL mixsqp start")
  h <- result$history
  h$elbo_gain <- h$elbo - result$reference_elbo
  convergence_panel <- function(x, y, title, ylab, logarithmic = FALSE) {
    yy <- h[[y]]
    if (logarithmic) yy <- pmax(c(yy, result$config$prior_tol), 1e-12)
    plot(range(h[[x]]), range(yy), type = "n", log = if (logarithmic) "y" else "",
      xlab = if (x == "seconds") "Elapsed seconds" else "Total gene fits / number of genes",
      ylab = "", main = title)
    mtext(ylab, side = 2, line = 4, las = 0)
    grid()
    if (logarithmic) abline(h = result$config$prior_tol, lty = 3, col = "grey50")
    for (run in unique(h$run)) {
      one <- h[h$run == run, ]
      values <- if (logarithmic) pmax(one[[y]], 1e-12) else one[[y]]
      online <- one$method[1] == "Online EM"
      lines(one[[x]], values, col = colors[one$method[1]],
            lty = styles[one$start[1]], lwd = 2, type = "o",
            pch = if (online) 15 else 16, cex = if (online) .65 else .35)
    }
    position <- if (logarithmic || y == "l1_truth") "topright" else "bottomright"
    legend(position, methods, col = colors, lty = 1, lwd = 2, bty = "n", cex = .8)
    legend(if (logarithmic || y == "l1_truth") "bottomleft" else "topleft",
           start_labels[names(styles)], lty = styles,
           col = "grey30", bty = "n", cex = .72, inset = .025)
  }
  if (view == "convergence") {
    convergence_panel("evaluations", "elbo_gain", "Objective versus fitting work", "ELBO gain over shared reference")
    convergence_panel("seconds", "elbo_gain", "Objective versus time", "ELBO gain over shared reference")
    convergence_panel("evaluations", "residual", "Full-data EM-map residual", "Maximum prior residual", TRUE)
    convergence_panel("evaluations", "l1_truth", "Distance from generating prior", "L1 distance to true prior")
    return(invisible(NULL))
  }
  initial_colors <- c(uniform = "#555555", step = "#8A4FA3", near_truth = "#D88400",
                      top_eqtl = "#007C91")
  start_names <- names(result$initial_priors)
  matplot(DELTA_GRID, do.call(cbind, result$initial_priors), type = "b",
    col = initial_colors[start_names], lty = styles, pch = seq_along(start_names) + 15L, lwd = 2,
    xlab = "Slider delta", ylab = "", main = "Starting priors")
  mtext("Starting probability", side = 2, line = 4, las = 0)
  legend("topleft", start_labels[start_names],
         col = initial_colors[start_names], lty = styles, bty = "n", cex = .8)
  for (start_name in names(result$initial_priors)) {
    selected <- Filter(function(fit) fit$summary$start == start_name, result$fits)
    probabilities <- cbind(result$true_prior, result$empirical_prior,
                            do.call(cbind, lapply(selected, `[[`, "prior")))
    matplot(DELTA_GRID, probabilities, type = "b", col = c("#222222", "#999999", colors),
      lty = c(2, 3, rep(1, length(methods))), pch = c(4, 1, seq_along(methods) + 14L),
      lwd = c(2, 1, rep(2, length(methods))),
      xlab = "Slider delta", ylab = "Prior probability",
      main = paste("Estimated priors:", sub(" start$", "", start_labels[start_name])))
    legend("topleft", c("True prior", "Realized causal frequencies", methods),
      col = c("#222222", "#999999", colors), lty = c(2, 3, rep(1, length(methods))), bty = "n", cex = .7)
  }
  convergence_panel("evaluations", "elbo_gain", "All fits: same work budget", "ELBO gain over shared reference")
  if (n_starts %% 2L == 1L)
    convergence_panel("evaluations", "residual", "Full-data EM-map residual", "Maximum prior residual", TRUE)
}

run_slider_experiment <- function(config = SETTINGS) {
  validate_settings(config)
  check_slider_package(config$extra_library)
  check_daarem_package(config)
  check_mixsqp_package(config)
  # Separate each run so a new simulation cannot overwrite inputs while old
  # comparison files still refer to the previous run.
  run_base <- file.path(config$output_dir, format(Sys.time(), "%Y%m%d_%H%M%S"))
  config$output_dir <- run_base
  suffix <- 1L
  while (dir.exists(config$output_dir)) {
    suffix <- suffix + 1L
    config$output_dir <- paste0(run_base, "_", suffix)
  }
  dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)
  genes <- simulate_slider_genes(config)
  truth <- make_true_prior(config$true_probability_at_zero)
  initials <- make_starting_priors(config$step_half_width, truth, config$near_truth_fraction,
                                  config$step_probability_at_zero)
  top_eqtl <- NULL
  if ("top_eqtl" %in% config$starts) {
    top_eqtl <- learn_top_eqtl_start(genes, config)
    initials$top_eqtl <- top_eqtl$prior
    saveRDS(top_eqtl, file.path(config$output_dir, "top_eqtl_initialization.rds"))
    write.csv(top_eqtl$selected, file.path(config$output_dir, "top_eqtl_selected_snps.csv"), row.names = FALSE)
    write.csv(top_eqtl$summary, file.path(config$output_dir, "top_eqtl_summary.csv"), row.names = FALSE)
    write.csv(top_eqtl$history, file.path(config$output_dir, "top_eqtl_history.csv"), row.names = FALSE)
    write.csv(data.frame(gene = top_eqtl$selected$gene, snp = top_eqtl$selected$snp,
                         used = top_eqtl$selected$used, top_eqtl$log_likelihoods,
                         check.names = FALSE),
              file.path(config$output_dir, "top_eqtl_log_likelihoods.csv"), row.names = FALSE)
    write.csv(data.frame(delta = DELTA_GRID, raw_prior = top_eqtl$raw_prior,
                         starting_prior = top_eqtl$prior),
              file.path(config$output_dir, "top_eqtl_prior.csv"), row.names = FALSE)
    print(top_eqtl$summary, row.names = FALSE)
  }
  initials <- initials[config$starts]
  causal <- do.call(rbind, lapply(genes, `[[`, "causal"))
  empirical <- tabulate(match(causal$delta, DELTA_GRID), nbins = 17L) / nrow(causal)
  gene_summary <- do.call(rbind, lapply(genes, `[[`, "diagnostics"))
  definitions <- data.frame(delta = DELTA_GRID, truth = truth, empirical_truth = empirical)
  for (start_name in names(initials)) definitions[[paste0(start_name, "_start")]] <- initials[[start_name]]
  write.csv(definitions, file.path(config$output_dir, "prior_definitions.csv"), row.names = FALSE)
  saveRDS(list(config = config, true_prior = truth, genes = genes),
          file.path(config$output_dir, "simulated_genes.rds"))
  write.csv(causal, file.path(config$output_dir, "causal_snps.csv"), row.names = FALSE)
  write.csv(gene_summary, file.path(config$output_dir, "gene_summary.csv"), row.names = FALSE)
  message("Preparing shared uniform-prior fits for ", length(genes), " genes ...")
  preparation_start <- proc.time()[["elapsed"]]
  anchors <- lapply(seq_along(genes), function(i) {
    fit <- fit_slider_gene(genes[[i]], rep(1/17, 17L), config)
    if (i %% 10L == 0L) message("Prepared ", i, "/", length(genes), " genes")
    fit
  })
  cluster <- make_slider_cluster(config)
  if (!is.null(cluster)) on.exit(parallel::stopCluster(cluster), add = TRUE)
  workers <- if (is.null(cluster)) 1L else length(cluster)
  message("Using ", workers, " worker(s) for the per-gene fits.")
  evaluate <- make_slider_evaluator(genes, anchors, config, cluster)
  preparation_seconds <- proc.time()[["elapsed"]] - preparation_start
  fits <- list()
  for (start_name in names(initials)) for (method in config$methods) {
    message("Learning slider prior: ", method, " / ", start_name, " start ...")
    if (method == "Online EM") {
      ans <- learn_online_slider_prior(evaluate, initials[[start_name]], truth, config, start_name)
    } else if (method == "DAAREM") {
      ans <- learn_daarem_slider_prior(evaluate, initials[[start_name]], truth, config, start_name)
    } else ans <- learn_slider_prior(method, evaluate, initials[[start_name]], truth, config, start_name)
    key <- paste(gsub(" ", "_", method), start_name, sep = "_")
    fits[[key]] <- ans
    saveRDS(ans, file.path(config$output_dir, paste0(key, "_fit.rds")))
  }
  summary <- do.call(rbind, lapply(fits, `[[`, "summary")); rownames(summary) <- NULL
  summary$shared_preparation_seconds <- preparation_seconds
  summary$shared_preparation_gene_fits <- length(genes)
  summary$top_eqtl_initialization_seconds <- if (is.null(top_eqtl)) 0 else top_eqtl$summary$seconds
  summary$top_eqtl_initialization_single_snp_fits <- if (is.null(top_eqtl)) 0L else length(genes)
  summary$start_specific_seconds <- ifelse(summary$start == "top_eqtl",
                                          summary$top_eqtl_initialization_seconds, 0)
  summary$seconds_including_start <- summary$seconds + summary$start_specific_seconds
  summary$workers <- workers
  summary$probability_at_zero <- vapply(fits, function(fit) fit$prior[DELTA_GRID == 0], numeric(1))
  summary$l1_empirical <- vapply(fits, function(fit) sum(abs(fit$prior - empirical)), numeric(1))
  priors <- data.frame(delta = DELTA_GRID, truth = truth, empirical_truth = empirical)
  for (key in names(fits)) priors[[key]] <- fits[[key]]$prior
  result <- list(config = config, priors = priors, summary = summary,
    true_prior = truth, empirical_prior = empirical, initial_priors = initials,
    prior_definitions = definitions, reference_elbo = sum(vapply(anchors, function(f) tail(f$elbo, 1L), 0)),
    top_eqtl_initialization = top_eqtl,
    fits = fits, history = do.call(rbind, lapply(fits, `[[`, "history")),
    weight_history = do.call(rbind, lapply(fits, `[[`, "weights")), gene_summary = gene_summary)
  online_fits <- Filter(function(fit) fit$summary$method == "Online EM", fits)
  result$online_batches <- if (length(online_fits)) do.call(rbind, lapply(online_fits, `[[`, "batches")) else data.frame()
  daarem_fits <- Filter(function(fit) fit$summary$method == "DAAREM", fits)
  if (length(daarem_fits)) write.csv(do.call(rbind, lapply(daarem_fits, `[[`, "evaluation_log")),
    file.path(config$output_dir, "daarem_evaluations.csv"), row.names = FALSE)
  for (name in c("priors", "summary", "history", "weight_history"))
    write.csv(result[[name]], file.path(config$output_dir, paste0(name, ".csv")), row.names = FALSE)
  write.csv(result$online_batches, file.path(config$output_dir, "online_batches.csv"), row.names = FALSE)
  saveRDS(result, file.path(config$output_dir, "comparison.rds"))
  writeLines(capture.output(sessionInfo()), file.path(config$output_dir, "sessionInfo.txt"))
  plot_slider_comparison(result, file.path(config$output_dir, "comparison.png"))
  plot_slider_comparison(result, file.path(config$output_dir, "convergence.png"), view = "convergence")
  if (interactive()) tryCatch({
    dev.new(); plot_slider_comparison(result)
  }, error = function(e) message("Plots were saved; the on-screen device reported: ", conditionMessage(e)))
  cat("\nTrue and starting prior probabilities:\n"); print(definitions, row.names = FALSE, digits = 4)
  cat("\nSelected methods and starting priors:\n")
  print(summary[c("method", "start", "status", "gene_fits", "monitoring_gene_fits",
    "seconds", "elbo", "residual", "probability_at_zero", "l1_truth")], row.names = FALSE, digits = 5)
  message("Saved to ", normalizePath(config$output_dir, winslash = "/"))
  message("Plots: comparison.png and convergence.png. To redraw: plot_slider_comparison(slider_comparison)")
  message(100 * config$pve, "% is the target total PVE per gene; sampled PVE varies.")
  message(length(fits), " runs share the same data and full-model work budget; online diagnostics count toward it.")
  message("Top-eQTL initialization cost is reported separately and added in seconds_including_start.")
  message("The near-truth start uses the generating prior for initialization only; it is a simulation diagnostic.")
  message("Online updates need not improve ELBO monotonically. A budget-limited run is not converged.")
  invisible(result)
}

if (isTRUE(getOption("slider_experiment.run", TRUE))) {
  slider_comparison <- run_slider_experiment()
}
