# Run from the experiments_squarem_minibatch directory.
options(slider_experiment.run = FALSE)
source("02_slider_prior/compare_slider_em_squarem.R")
cfg <- SETTINGS
cfg$n_genes <- 2L
cfg$max_evaluations <- 20L
check_slider_package(cfg$extra_library)
genes <- simulate_slider_genes(cfg)
again <- simulate_slider_genes(cfg)
stopifnot(identical(genes, again), length(genes) == 2L, length(DELTA_GRID) == 17L,
          DELTA_GRID[9L] == 0)
for (g in genes) {
  stopifnot(identical(dim(g$X), c(500L, 100L)), length(g$y) == 500L,
    length(unique(g$causal$index)) == 4L,
    identical(g$causal$delta, c(0, 0, 1, -.5)),
    abs(g$diagnostics$genetic_variance - .2) < 1e-12,
    all(vapply(0:2, function(k) all(colSums(g$X == k) >= 5), logical(1))))
}

# Analytic contraction in the probability simplex has a known fixed point.
target <- seq_len(17L) / sum(seq_len(17L))
linear <- function(w) {
  new <- .8 * w + .2 * target
  list(prior = w, next_prior = new, counts = 200 * new,
       objective = -sum((w - target)^2), residual = max(abs(new - w)), inner_iterations = 1L)
}
sq <- learn_slider_prior("SQUAREM", linear, rep(1/17,17), target, cfg)
stopifnot(sq$status == "converged", max(abs(sq$prior - target)) < 1e-10,
          sq$summary$evaluations <= 5L)

# Real-package counts agree with the joint posterior, and repeated evaluation
# is independent of intervening trial priors (anchors must stay frozen).
uniform <- rep(1/17,17)
anchors <- lapply(genes, fit_slider_gene, prior = uniform, config = cfg)
for (fit in anchors) {
  direct <- apply(fit$alpha_delta, c(1, 3), sum)
  direct[fit$V == 0, ] <- 0
  stopifnot(max(abs(unname(colSums(direct)) - slider_counts(fit, uniform))) < 1e-8)
}
evaluate <- make_slider_evaluator(genes, anchors, cfg)
before <- evaluate(uniform)
changed <- evaluate(target)
after <- evaluate(uniform)
stopifnot(identical(before, after), valid_prior(changed$next_prior))
# Windows-compatible parallel evaluation must give the same deterministic map.
cfg$output_dir <- tempdir()
cluster <- make_slider_cluster(cfg)
tryCatch({
  parallel_evaluate <- make_slider_evaluator(genes, anchors, cfg, cluster)
  stopifnot(identical(before, parallel_evaluate(uniform)))
}, finally = if (!is.null(cluster)) parallel::stopCluster(cluster))
cfg$max_evaluations <- 12L
for (method in c("EM", "SQUAREM")) {
  fit <- learn_slider_prior(method, evaluate, uniform, target, cfg)
  stopifnot(valid_prior(fit$prior), fit$summary$evaluations <= cfg$max_evaluations,
    all(diff(fit$history$elbo) >= -cfg$objective_tolerance - 1e-10),
    fit$summary$gene_fits == cfg$n_genes * fit$summary$evaluations)
  independent <- evaluate(fit$prior)
  stopifnot(abs(independent$objective - fit$summary$elbo) < 1e-8,
    abs(independent$residual - fit$summary$residual) < 1e-10)
}
cat("PASS: simulation, exact SQUAREM contraction, real posterior counts, deterministic map, budgets and objective checks.\n")
