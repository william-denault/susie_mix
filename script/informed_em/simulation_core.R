# Open this ONE file in RStudio and click Source. Edit SETTINGS below.
# Requires your original discrete-slider package, susieRSlidePrior >= 0.3.0.
# No SQUAREM package is needed: the safeguarded SQUAREM step is written below.
# To load functions without running: options(slider_experiment.run = FALSE).
#
# 100 genes, 100 SNPs/gene, 500 individuals, 20% total PVE/gene.
# Each gene: four distinct causal SNPs; their sliders are sampled from the true
# prior: probability 0.5 at zero, with triangular tails sharing the other 0.5.
# Compare EM, SQUAREM and online EM, each from uniform and stepped starts.
# Original coding: x + delta * I(x == 1); original grid: seq(-1, 1, length.out=17).
# The outer M-step pools delta_prior_counts, excluding forced-additive SNPs,
# null columns and V=0 effects, exactly as in the original slider-prior EM.
# No credible-set filtering or pseudocounts. The plotted objective is the SUM
# OF VARIATIONAL ELBOs, not an exact marginal log-likelihood.
# SQUAREM reference: https://www.jstatsoft.org/article/view/v092i07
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
  n_genes = 100L,
  n_snps = 100L,
  n_individuals = 500L,
  pve = 0.20,
  n_causal = 4L,
  true_probability_at_zero = 0.50,
  maf_range = c(0.20, 0.45),  # Independent HWE SNPs; no LD in this simple example.
  seed = 123L,
  workers = 4L,            # Independent gene fits; set 1 for sequential fitting.
  fit_L = 4L,               # Known number of effects for this small experiment.
                            # Change to 10 to use the original EM's upper bound.
  min_obs = 5L,
  standardize = FALSE,      # Same convention as the original slider-prior EM.
  inner_tol = 1e-5,         # Same inner ELBO tolerance as the original EM.
  inner_max_iter = 2000L,   # Extra budget for weak, nearly zero-variance effects.
  max_evaluations = 40L,    # Gene-fit budget / n_genes, for EACH of the six runs.
  prior_tol = 1e-5,         # max(abs(EM_map(prior) - prior)).
  alpha_max = 50,
  objective_tolerance = 1e-4, # Numerical tolerance for the summed inner ELBO.
  online_batch_size = 10L,  # Sample genes, not individuals or SNPs.
  online_rho0 = 0.5,
  online_rho_offset = 10,
  online_rho_decay = 0.6,   # In (0.5, 1]; decreasing learning rate.
  online_monitor_every = 5, # Full diagnostic after this many training passes.
  online_seed = 2026L,     # Same batches for both starting priors.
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

make_starting_priors <- function() {
  middle <- abs(DELTA_GRID) <= 0.5
  left <- DELTA_GRID < -0.5; right <- DELTA_GRID > 0.5
  step <- numeric(length(DELTA_GRID))
  step[middle] <- 0.50 / sum(middle) # Nine points, INCLUDING -0.5 and +0.5.
  step[left] <- 0.25 / sum(left)    # Four points on each outer side.
  step[right] <- 0.25 / sum(right)
  list(uniform = rep(1 / 17, 17L), step = step)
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

validate_settings <- function(config) {
  for (key in c("n_genes", "n_snps", "n_individuals", "n_causal", "fit_L", "min_obs",
                "inner_max_iter", "max_evaluations", "workers", "online_batch_size")) {
    x <- config[[key]]
    if (length(x) != 1L || !is.finite(x) || x < 1 || x != as.integer(x))
      stop(key, " must be a positive integer.")
  }
  stopifnot(config$n_snps >= config$n_causal, config$n_individuals >= 50L,
            config$fit_L <= config$n_snps, config$pve > 0, config$pve < 1,
            config$true_probability_at_zero > 0, config$true_probability_at_zero < 1,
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

