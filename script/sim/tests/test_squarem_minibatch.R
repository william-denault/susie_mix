# Run from the project root:
# Rscript --vanilla script/sim/tests/test_squarem_minibatch.R
options(squarem_demo.run = FALSE)
source("script/sim/compare_squarem_minibatch.R")

equal <- function(a, b, tolerance = 1e-10) {
  stopifnot(isTRUE(all.equal(a, b, tolerance = tolerance, check.attributes = FALSE)))
}

# Check the extrapolation formula against a contraction with a known fixed point.
target <- mix_state(c(.3, .7), c(-2, 2), c(.5, .8))
initial <- mix_state(c(.5, .5), c(-1, 1), c(1, 1))
linear <- function(s) target + .8 * (s - target)
step <- squarem_step(initial, linear, function(s) -sum((s - target)^2), alpha_max = 10)
equal(step$state, target)
equal(step$alpha, 5)
stopifnot(step$accelerated)

# Check log-sum-exp against an independent direct calculation, plus far tails
# where direct density arithmetic would underflow; singleton batches keep shape.
p <- mix_parameters(target, .01)
x <- c(-4, -1, 0, 2, 4)
direct <- .3 * dnorm(x, -2, .5) + .7 * dnorm(x, 2, .8)
equal(mix_estep(x, target, .01)$log_density, log(direct))
tail_estep <- mix_estep(c(-1000, 1000), target, .01)
stopifnot(all(is.finite(tail_estep$log_density)))
equal(rowSums(tail_estep$responsibility), c(1, 1))
stopifnot(identical(dim(mix_estep(0, target, .01)$responsibility), c(1L, 2L)))

# A one-component mixture has a known constrained MLE after one EM step.
one <- mix_em(x, mix_state(1, 1, 3), .01)
one_par <- mix_parameters(one, .01)
equal(one_par$mu, mean(x))
equal(one_par$sigma, sqrt(mean((x - mean(x))^2)))

set.seed(91)
data <- c(rnorm(600, -3, .5), rnorm(900, 3, .7))
start <- mix_state(c(.5, .5), c(-2, 2), c(1.5, 1.5))
full <- fit_squarem_mix(data, start, "full", max_fit_passes = 200,
                        monitor_every_passes = 1)
stopifnot(all(diff(full$history$mean_loglik) >= -1e-10),
          full$status == "converged", full$full_em_residual < 1e-6,
          max(abs(full$parameters$mean - c(-3, 3))) < .1,
          max(abs(full$parameters$weight - c(.4, .6))) < .01)

# With the whole dataset and rho=1, the first stochastic step must be identical
# to the deterministic step, regardless of seed. This also verifies batch reuse.
a <- fit_squarem_mix(data, start, "full", max_iter = 1)
b <- fit_squarem_mix(data, start, "minibatch", batch_size = length(data),
                     rho0 = 1, max_iter = 1, seed = 99)
equal(a$parameters, b$parameters)
equal(a$em_passes, b$em_passes)
equal(a$objective_passes, b$objective_passes)

# Seed reproducibility, constraints, accounting, and no stochastic convergence
# claim based on a small diminishing step.
mb <- fit_squarem_mix(data, start, "minibatch", batch_size = 100,
                      max_fit_passes = 12, seed = 24)
mb2 <- fit_squarem_mix(data, start, "minibatch", batch_size = 100,
                       max_fit_passes = 12, seed = 24)
equal(mb$parameters, mb2$parameters)
equal(mb$history$mean_loglik, mb2$history$mean_loglik)
stopifnot(mb$status == "work_budget", all(mb$parameters$sd >= .05),
          all(mb$parameters$weight > 0), mb$em_passes + mb$objective_passes >= 12)
equal(sum(mb$parameters$weight), 1)
equal(tail(mb$history$total_passes, 1),
      mb$em_passes + mb$objective_passes + mb$monitoring_passes)
single <- fit_squarem_mix(data, start, "minibatch", batch_size = 1, max_iter = 2)
stopifnot(all(is.finite(single$parameters$mean)), all(single$parameters$sd >= .05))

# Small end-to-end run checks artifact generation and held-out score calculation.
out <- run_squarem_comparison(n = 600, n_test = 300, batch_size = 50,
                              max_fit_passes = 20,
                              out_dir = "tmp/squarem_minibatch_validation")
stopifnot(all(file.exists(file.path(out$config$out_dir, c("summary.csv", "history.csv",
          "components.csv", "comparison.rds", "comparison.png", "sessionInfo.txt")))))
stopifnot(nrow(out$components) == 10L, all(is.finite(out$summary$test_mean_loglik)))
cat("All SQUAREM/minibatch checks passed.\n")
