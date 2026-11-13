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

learn_slider_prior <- function(method = c("EM", "SQUAREM"), evaluate, initial,
                               true_prior, config) {
  method <- match.arg(method)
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
    history[[length(history) + 1L]] <<- data.frame(method = method, iteration = iteration,
      evaluations = n_eval, gene_fits = n_eval * config$n_genes,
      inner_iterations = inner_iterations, seconds = proc.time()[["elapsed"]] - start,
      elbo = current$objective, residual = current$residual,
      l1_truth = sum(abs(current$prior - true_prior)), alpha = alpha,
      accelerated = accelerated)
    weights[[length(weights) + 1L]] <<- data.frame(method = method, iteration = iteration,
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
      warning(method, ": inner-fit objective stalled; try tighter inner_tol or another seed.")
      break
    }
    current <- selected
    record(iteration, alpha_used, accelerated)
    if (iteration %% 5L == 0L || n_eval >= config$max_evaluations)
      message(sprintf("%s: %d fits of all genes; ELBO %.4f; prior residual %.3g",
                      method, n_eval, current$objective, current$residual))
  }
  list(prior = current$prior, counts = current$counts, status = status,
       history = do.call(rbind, history), weights = do.call(rbind, weights),
       summary = data.frame(method = method, status = status, iterations = iteration,
         evaluations = n_eval, gene_fits = n_eval * config$n_genes,
         inner_iterations = inner_iterations, seconds = proc.time()[["elapsed"]] - start,
         elbo = current$objective, residual = current$residual,
         l1_truth = sum(abs(current$prior - true_prior))))
}

plot_slider_comparison <- function(result, path = NULL) {
  if (!is.null(path)) {
    png(path, width = 1800, height = 1400, res = 160)
    on.exit(dev.off(), add = TRUE)
  } else {
    oldpar <- par(no.readonly = TRUE); on.exit(par(oldpar), add = TRUE)
  }
  par(mfrow = c(2, 2), mar = c(4.4, 5.6, 3, 1), las = 1)
  colors <- c(EM = "#2364AA", SQUAREM = "#D95F02")
  priors <- result$priors
  matplot(priors$delta, as.matrix(priors[c("truth", "EM", "SQUAREM")]),
    type = "b", pch = c(4, 16, 17), lty = c(2, 1, 1), lwd = 2,
    col = c("#222222", colors), xlab = "Slider delta", ylab = "Prior probability",
    main = "True and estimated 17-point priors")
  legend("topleft", c("Truth", names(colors)), col = c("#222222", colors),
         lty = c(2, 1, 1), pch = c(4, 16, 17), bty = "n", cex = .8)
  h <- result$history
  h$elbo_gain <- h$elbo - h$elbo[1L]
  for (axis in c("evaluations", "seconds")) {
    plot(range(h[[axis]]), range(h$elbo_gain), type = "n", ylab = "ELBO gain from uniform prior",
      xlab = if (axis == "evaluations") "Complete passes over all genes" else "Elapsed seconds",
      main = if (axis == "evaluations") "Objective versus fitting work" else "Objective versus time")
    grid()
    for (method in names(colors)) {
      one <- h[h$method == method, ]
      lines(one[[axis]], one$elbo_gain, col = colors[method], lwd = 2)
    }
    legend("bottomright", names(colors), col = colors, lty = 1, lwd = 2, bty = "n")
  }
  plot(range(h$evaluations), range(pmax(c(h$residual, result$config$prior_tol), 1e-12)),
       type = "n", log = "y",
       xlab = "Complete passes over all genes", ylab = "",
       main = "Convergence of prior probabilities")
  mtext("Maximum EM-map residual", side = 2, line = 4, las = 0)
  abline(h = result$config$prior_tol, lty = 2, col = "grey50")
  for (method in names(colors)) {
    one <- h[h$method == method, ]
    lines(one$evaluations, pmax(one$residual, 1e-12), col = colors[method], lwd = 2)
  }
  legend("topright", c(names(colors), "Tolerance"), col = c(colors, "grey50"),
         lty = c(1, 1, 2), lwd = c(2, 2, 1), bty = "n")
}

run_slider_experiment <- function(config = SETTINGS) {
  validate_settings(config)
  check_slider_package(config$extra_library)
  dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)
  genes <- simulate_slider_genes(config)
  initial <- rep(1 / 17, 17L)
  truth <- tabulate(match(config$causal_delta, DELTA_GRID), nbins = 17L) / 4
  causal <- do.call(rbind, lapply(genes, `[[`, "causal"))
  gene_summary <- do.call(rbind, lapply(genes, `[[`, "diagnostics"))
  saveRDS(list(config = config, genes = genes), file.path(config$output_dir, "simulated_genes.rds"))
  write.csv(causal, file.path(config$output_dir, "causal_snps.csv"), row.names = FALSE)
  write.csv(gene_summary, file.path(config$output_dir, "gene_summary.csv"), row.names = FALSE)
  message("Preparing shared uniform-prior fits for ", length(genes), " genes ...")
  preparation_start <- proc.time()[["elapsed"]]
  anchors <- lapply(seq_along(genes), function(i) {
    fit <- fit_slider_gene(genes[[i]], initial, config)
    if (i %% 10L == 0L) message("Prepared ", i, "/", length(genes), " genes")
    fit
  })
  cluster <- make_slider_cluster(config)
  if (!is.null(cluster)) on.exit(parallel::stopCluster(cluster), add = TRUE)
  workers <- if (is.null(cluster)) 1L else length(cluster)
  message("Using ", workers, " worker(s) for the per-gene fits.")
  evaluate <- make_slider_evaluator(genes, anchors, config, cluster)
  preparation_seconds <- proc.time()[["elapsed"]] - preparation_start
  fits <- setNames(lapply(c("EM", "SQUAREM"), function(method) {
    message("Learning slider prior using ", method, " ...")
    ans <- learn_slider_prior(method, evaluate, initial, truth, config)
    saveRDS(ans, file.path(config$output_dir, paste0(tolower(method), "_fit.rds")))
    ans
  }), c("EM", "SQUAREM"))
  summary <- do.call(rbind, lapply(fits, `[[`, "summary")); rownames(summary) <- NULL
  summary$shared_preparation_seconds <- preparation_seconds
  summary$shared_preparation_gene_fits <- length(genes)
  summary$workers <- workers
  priors <- data.frame(delta = DELTA_GRID, truth = truth,
                      EM = fits$EM$prior, SQUAREM = fits$SQUAREM$prior)
  result <- list(config = config, priors = priors, summary = summary,
    fits = fits, history = do.call(rbind, lapply(fits, `[[`, "history")),
    weight_history = do.call(rbind, lapply(fits, `[[`, "weights")), gene_summary = gene_summary)
  for (name in c("priors", "summary", "history", "weight_history"))
    write.csv(result[[name]], file.path(config$output_dir, paste0(name, ".csv")), row.names = FALSE)
  saveRDS(result, file.path(config$output_dir, "comparison.rds"))
  writeLines(capture.output(sessionInfo()), file.path(config$output_dir, "sessionInfo.txt"))
  plot_slider_comparison(result, file.path(config$output_dir, "comparison.png"))
  if (interactive()) plot_slider_comparison(result)
  cat("\nPrior probabilities:\n"); print(priors, row.names = FALSE, digits = 4)
  cat("\nEM versus SQUAREM:\n"); print(summary, row.names = FALSE, digits = 5)
  message("Saved to ", normalizePath(config$output_dir, winslash = "/"))
  message(100 * config$pve, "% is the target total PVE per gene; sampled PVE varies.")
  message("Compare ELBO/residual as well as time; a budget-limited fit is not converged.")
  invisible(result)
}

if (isTRUE(getOption("slider_experiment.run", TRUE))) {
  slider_comparison <- run_slider_experiment()
}
