# Five-component Gaussian mixture: full-data versus minibatch SQUAREM.
# Base R only. In RStudio, edit SETTINGS and Source this file.
# CLI (from this file's directory):
#   Rscript --vanilla compare_squarem_minibatch.R
# To load functions without running the example:
#   options(squarem_demo.run = FALSE); source("compare_squarem_minibatch.R")
#   ans <- run_squarem_comparison(n = 10000, batch_size = 500)
#
# The full-data method implements safeguarded, stabilized SQUAREM (method 3).
# Reference: https://www.jstatsoft.org/article/view/v092i07
# This is a small standalone implementation, not a call to SQUAREM::squarem.
#
# The minibatch method is an EXPERIMENTAL adaptation, with no claim to inherit
# deterministic SQUAREM convergence guarantees. It accelerates the damped map
#   F_t(s) = (1 - rho_t) s + rho_t E_batch[sufficient statistics | theta(s)].
# The batch and rho_t stay FIXED throughout each SQUAREM step, including retries.
# rho_t diminishes and extrapolation is capped, to limit amplification of noise.
# Its acceptance check uses ONLY the current batch; full likelihood can decrease.
# Online-EM background: https://arxiv.org/abs/0712.4273
# Neither method uses the true parameters or the held-out sample for fitting.

.mixture_files <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, "")
.mixture_files <- .mixture_files[nzchar(.mixture_files)]
if (!length(.mixture_files)) {
  .mixture_files <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
}
.mixture_dir <- if (length(.mixture_files)) dirname(normalizePath(tail(.mixture_files, 1))) else getwd()

SETTINGS <- list(
  n = 20000L,
  n_test = 10000L,
  batch_size = 1000L,
  seed = 123L,
  max_fit_passes = 150,       # Equal budget in observation evaluations / n.
  max_iter = 10000L,          # Secondary safety limit, for both methods.
  monitor_every_passes = 5,  # Full likelihood for plotting; not acceptance.
  alpha_max = 5,             # Same finite cap for both methods.
  rho0 = 0.25,
  rho_offset = 20,
  rho_decay = 0.6,           # In (0.5, 1]; diminishing stochastic step size.
  tol = 1e-7,                # Full EM-map residual, only full-data early stop.
  min_sd = 0.05,             # SD lower bound in ORIGINAL data units.
  out_dir = file.path(.mixture_dir, "results")
)

# State s contains K weights, K weighted first moments and K weighted second
# moments. Keep component labels fixed during acceleration; sort only to report.
mix_state <- function(weight, mu, sigma) {
  weight <- weight / sum(weight)
  c(weight, weight * mu, weight * (mu^2 + sigma^2))
}

mix_parameters <- function(s, min_sd) {
  k <- length(s) / 3L
  w <- s[seq_len(k)]
  mu <- s[k + seq_len(k)] / w
  variance <- s[2L * k + seq_len(k)] / w - mu^2
  list(weight = w / sum(w), mu = mu, sigma = sqrt(pmax(variance, min_sd^2)))
}

mix_valid <- function(s) {
  if (!length(s) || length(s) %% 3L || any(!is.finite(s))) return(FALSE)
  k <- length(s) / 3L
  w <- s[seq_len(k)]
  if (any(w <= 0) || abs(sum(w) - 1) > 1e-7) return(FALSE)
  variance <- s[2L * k + seq_len(k)] / w - (s[k + seq_len(k)] / w)^2
  all(is.finite(variance)) && all(variance >= -1e-10)
}

mix_estep <- function(x, s, min_sd) {
  p <- mix_parameters(s, min_sd)
  log_joint <- matrix(vapply(seq_along(p$weight), function(j) {
    log(p$weight[j]) + dnorm(x, p$mu[j], p$sigma[j], log = TRUE)
  }, numeric(length(x))), nrow = length(x))
  # Log-sum-exp prevents underflow of the mixture density.
  peak <- apply(log_joint, 1L, max)
  z <- exp(log_joint - peak)
  denom <- rowSums(z)
  list(responsibility = z / denom, log_density = peak + log(denom))
}

mix_em <- function(x, s, min_sd) {
  z <- mix_estep(x, s, min_sd)$responsibility
  mass <- colSums(z)
  # A numerically empty component retains its old mean/SD and tiny positive mass.
  old <- mix_parameters(s, min_sd)
  active <- mass > .Machine$double.eps * length(x)
  mu <- old$mu
  sigma <- old$sigma
  mu[active] <- colSums(z * x)[active] / mass[active]
  # Centered second moments avoid cancellation in a nearly collapsed component.
  for (j in which(active)) {
    sigma[j] <- sqrt(max(sum(z[, j] * (x - mu[j])^2) / mass[j], min_sd^2))
  }
  mix_state(pmax(mass, .Machine$double.eps), mu, sigma)
}

# One stabilized SQUAREM step. All objective values refer to the SAME data.
squarem_step <- function(s, fixpt, objective, alpha_max = 5, max_backtrack = 8L) {
  s1 <- fixpt(s)
  s2 <- fixpt(s1)
  r <- s1 - s
  v <- s2 - 2 * s1 + s
  rr <- sum(r^2)
  vv <- sum(v^2)
  # Retain the best ordinary iterate as a numerical safeguard.
  candidates <- list(s, s1, s2)
  values <- vapply(candidates, objective, numeric(1))
  best <- which.max(values)
  fallback <- candidates[[best]]
  baseline <- values[best]
  residual <- max(abs(r))
  if (rr <= .Machine$double.eps^2 || vv <= .Machine$double.eps^2) {
    return(list(state = fallback, alpha = 1, accelerated = FALSE,
                backtracks = 0L, residual = residual))
  }
  # Positive alpha convention: s_ex = s + 2*alpha*r + alpha^2*v.
  # At alpha = 1 this equals s2. Equivalent to the usual negative-step formula.
  alpha <- min(alpha_max, max(1, sqrt(rr / vv)))
  for (attempt in 0:max_backtrack) {
    if (alpha <= 1 + 1e-10) break
    proposed <- s + 2 * alpha * r + alpha^2 * v
    if (mix_valid(proposed)) {
      stabilized <- fixpt(proposed)
      value <- objective(stabilized)
      if (is.finite(value) && value >= baseline) {
        return(list(state = stabilized, alpha = alpha, accelerated = TRUE,
                    backtracks = attempt, residual = residual))
      }
    }
    alpha <- (alpha + 1) / 2
  }
  list(state = fallback, alpha = 1, accelerated = FALSE,
       backtracks = attempt, residual = residual)
}

fit_squarem_mix <- function(x, initial, method = c("full", "minibatch"),
                           batch_size = 1000L, seed = 1L,
                           max_fit_passes = 150, max_iter = 10000L,
                           monitor_every_passes = 5, alpha_max = 5,
                           rho0 = 0.25, rho_offset = 20, rho_decay = 0.6,
                           tol = 1e-7, min_sd = 0.05) {
  method <- match.arg(method)
  stopifnot(is.numeric(x), length(x) >= 5L, all(is.finite(x)),
            is.finite(sd(x)), sd(x) > 0, mix_valid(initial),
            length(batch_size) == 1L, is.finite(batch_size),
            batch_size >= 1, batch_size == as.integer(batch_size),
            max_fit_passes > 0, max_iter >= 1, max_iter == as.integer(max_iter),
            monitor_every_passes > 0, is.finite(alpha_max), alpha_max >= 1,
            rho0 > 0, rho0 <= 1, rho_offset > 0,
            rho_decay > 0.5, rho_decay <= 1, tol > 0, min_sd > 0)
  n <- length(x)
  batch_size <- min(batch_size, n)
  # Standardization improves the scale of the extrapolation norm. It is shared
  # by both fits and converted back before returning parameters and likelihoods.
  center <- mean(x)
  scale <- sd(x)
  x <- (x - center) / scale
  p <- mix_parameters(initial, min_sd)
  s <- mix_state(p$weight, (p$mu - center) / scale, p$sigma / scale)
  sd_floor <- min_sd / scale
  set.seed(seed)
  em_rows <- objective_rows <- monitoring_rows <- 0
  monitor_seconds <- 0
  n_accelerated <- n_backtracks <- 0L
  history <- list()
  start <- proc.time()[["elapsed"]]
  elapsed <- function() proc.time()[["elapsed"]] - start
  monitor <- function(iteration, rho, alpha) {
    before <- elapsed()
    ll <- mean(mix_estep(x, s, sd_floor)$log_density) - log(scale)
    monitoring_rows <<- monitoring_rows + n
    monitor_seconds <<- monitor_seconds + elapsed() - before
    history[[length(history) + 1L]] <<- data.frame(
      method = method, iteration = iteration,
      fit_passes = (em_rows + objective_rows) / n,
      total_passes = (em_rows + objective_rows + monitoring_rows) / n,
      elapsed_seconds = elapsed(), fit_seconds = elapsed() - monitor_seconds,
      mean_loglik = ll, rho = rho, alpha = alpha)
  }
  monitor(0L, NA_real_, NA_real_)
  next_monitor <- monitor_every_passes
  status <- "iteration_limit"
  for (iteration in seq_len(max_iter)) {
    # Sample once per outer step, never inside fixpt or objective.
    xb <- if (method == "full" || batch_size == n) x else
      x[sample.int(n, batch_size, replace = FALSE)]
    rho <- if (method == "full") 1 else
      rho0 * (rho_offset / (rho_offset + iteration - 1))^rho_decay
    fixpt <- function(state) {
      em_rows <<- em_rows + length(xb)
      (1 - rho) * state + rho * mix_em(xb, state, sd_floor)
    }
    objective <- function(state) {
      objective_rows <<- objective_rows + length(xb)
      if (!mix_valid(state)) return(-Inf)
      mean(mix_estep(xb, state, sd_floor)$log_density)
    }
    step <- squarem_step(s, fixpt, objective, alpha_max)
    s <- step$state
    n_accelerated <- n_accelerated + step$accelerated
    n_backtracks <- n_backtracks + step$backtracks
    passes <- (em_rows + objective_rows) / n
    # Only the deterministic map residual is a convergence criterion. Small
    # stochastic updates from decreasing rho are NOT evidence of convergence.
    if (method == "full" && step$residual < tol) status <- "converged"
    if (passes >= max_fit_passes && status != "converged") status <- "work_budget"
    done <- status != "iteration_limit" || iteration == max_iter
    if (passes >= next_monitor || done) {
      monitor(iteration, rho, step$alpha)
      next_monitor <- passes + monitor_every_passes
    }
    if (done) break
  }
  total_seconds <- elapsed()
  # Post-fit diagnostic on the full-data map (not used to polish either fit).
  residual <- max(abs(mix_em(x, s, sd_floor) - s))
  p <- mix_parameters(s, sd_floor)
  parameters <- data.frame(weight = p$weight, mean = center + scale * p$mu,
                           sd = scale * p$sigma)
  parameters <- parameters[order(parameters$mean), , drop = FALSE]
  rownames(parameters) <- NULL
  list(method = method, parameters = parameters, history = do.call(rbind, history),
       status = status, iterations = iteration, full_em_residual = residual,
       em_passes = em_rows / n, objective_passes = objective_rows / n,
       monitoring_passes = monitoring_rows / n, diagnostic_passes = 1,
       elapsed_seconds = total_seconds, fit_seconds = total_seconds - monitor_seconds,
       accelerated_steps = n_accelerated, backtracks = n_backtracks)
}

run_squarem_comparison <- function(n = SETTINGS$n, n_test = SETTINGS$n_test,
                                  batch_size = SETTINGS$batch_size, seed = SETTINGS$seed,
                                  max_fit_passes = SETTINGS$max_fit_passes,
                                  max_iter = SETTINGS$max_iter,
                                  monitor_every_passes = SETTINGS$monitor_every_passes,
                                  alpha_max = SETTINGS$alpha_max, rho0 = SETTINGS$rho0,
                                  rho_offset = SETTINGS$rho_offset,
                                  rho_decay = SETTINGS$rho_decay, tol = SETTINGS$tol,
                                  min_sd = SETTINGS$min_sd, out_dir = SETTINGS$out_dir) {
  stopifnot(n >= 100, n == as.integer(n), n_test >= 100, n_test == as.integer(n_test))
  truth <- data.frame(weight = c(.12, .20, .25, .23, .20),
                      mean = c(-5, -2.5, 0, 2.5, 5), sd = c(.55, .75, .60, .70, .90))
  set.seed(seed)
  simulate <- function(size) {
    component <- sample.int(nrow(truth), size, replace = TRUE, prob = truth$weight)
    rnorm(size, truth$mean[component], truth$sd[component])
  }
  x <- simulate(n)
  x_test <- simulate(n_test)
  k <- nrow(truth)
  initial <- mix_state(rep(1 / k, k),
                       as.numeric(quantile(x, (seq_len(k) - .5) / k)),
                       rep(max(sd(x) / k, min_sd), k))
  fits <- lapply(c("full", "minibatch"), function(method) {
    message("Fitting ", method, " SQUAREM ...")
    fit_squarem_mix(x, initial, method = method, batch_size = batch_size,
                   seed = seed + 1L, max_fit_passes = max_fit_passes,
                   max_iter = max_iter, monitor_every_passes = monitor_every_passes,
                   alpha_max = alpha_max, rho0 = rho0, rho_offset = rho_offset,
                   rho_decay = rho_decay, tol = tol, min_sd = min_sd)
  })
  names(fits) <- c("full", "minibatch")
  summary <- do.call(rbind, lapply(fits, function(fit) {
    p <- fit$parameters
    state <- mix_state(p$weight, p$mean, p$sd)
    data.frame(method = fit$method, status = fit$status, iterations = fit$iterations,
               elapsed_seconds = fit$elapsed_seconds, fit_seconds = fit$fit_seconds,
               fit_passes = fit$em_passes + fit$objective_passes,
               em_passes = fit$em_passes, objective_passes = fit$objective_passes,
               monitoring_passes = fit$monitoring_passes,
               total_passes = fit$em_passes + fit$objective_passes + fit$monitoring_passes,
               diagnostic_passes = fit$diagnostic_passes,
               train_mean_loglik = tail(fit$history$mean_loglik, 1L),
               test_mean_loglik = mean(mix_estep(x_test, state, min_sd)$log_density),
               full_em_residual = fit$full_em_residual,
               weight_rmse = sqrt(mean((p$weight - truth$weight)^2)),
               mean_rmse = sqrt(mean((p$mean - truth$mean)^2)),
               sd_rmse = sqrt(mean((p$sd - truth$sd)^2)),
               accelerated_steps = fit$accelerated_steps, backtracks = fit$backtracks)
  }))
  rownames(summary) <- NULL
  components <- do.call(rbind, lapply(fits, function(fit) {
    data.frame(method = fit$method, component = seq_len(k),
               true_weight = truth$weight, true_mean = truth$mean, true_sd = truth$sd,
               fit$parameters)
  }))
  history <- do.call(rbind, lapply(fits, `[[`, "history"))
  config <- as.list(environment())[c("n", "n_test", "batch_size", "seed",
    "max_fit_passes", "max_iter", "monitor_every_passes", "alpha_max", "rho0",
    "rho_offset", "rho_decay", "tol", "min_sd", "out_dir")]
  result <- list(config = config, truth = truth, initial = initial, x = x,
                 x_test = x_test, fits = fits, summary = summary,
                 components = components, history = history)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(summary, file.path(out_dir, "summary.csv"), row.names = FALSE)
  write.csv(components, file.path(out_dir, "components.csv"), row.names = FALSE)
  write.csv(history, file.path(out_dir, "history.csv"), row.names = FALSE)
  saveRDS(result, file.path(out_dir, "comparison.rds"))
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
  plot_squarem_comparison(result, file.path(out_dir, "comparison.png"))
  if (interactive()) plot_squarem_comparison(result)
  print(summary[c("method", "status", "elapsed_seconds", "fit_passes",
                  "train_mean_loglik", "test_mean_loglik", "full_em_residual")],
        row.names = FALSE, digits = 5)
  cat("\nTrue and fitted component parameters (ordered by mean):\n")
  print(components, row.names = FALSE, digits = 4)
  message("Saved results to: ", normalizePath(out_dir, winslash = "/"))
  message("Budget includes EM + acceptance/backtracking evaluations; a complete step can overshoot it.")
  message("Monitoring is included in elapsed_seconds and total_passes. Final residual/test scoring is separate.")
  message("One seed/initialization is illustrative; compare several seeds before drawing speed conclusions.")
  invisible(result)
}

plot_squarem_comparison <- function(result, path = NULL) {
  if (!is.null(path)) {
    png(path, width = 1800, height = 1400, res = 160)
    on.exit(dev.off(), add = TRUE)
  } else {
    previous_par <- par(no.readonly = TRUE)
    on.exit(par(previous_par), add = TRUE)
  }
  par(mfrow = c(2, 2), mar = c(4.3, 4.4, 2.6, 1), las = 1)
  colors <- c(full = "#2364AA", minibatch = "#D95F02")
  labels <- c("Full-data SQUAREM", "Minibatch SQUAREM")
  h <- result$history
  for (axis in c("total_passes", "elapsed_seconds")) {
    plot(range(h[[axis]]), range(h$mean_loglik), type = "n",
         xlab = if (axis == "total_passes") "Total data passes (including monitoring)" else
           "Elapsed seconds (including monitoring)",
         ylab = "Mean training log-likelihood",
         main = if (axis == "total_passes") "Fit quality versus work" else "Fit quality versus time")
    grid()
    for (method in names(result$fits)) {
      one <- h[h$method == method, ]
      lines(one[[axis]], one$mean_loglik, type = "o", pch = 16, cex = .45,
            col = colors[method], lwd = 2)
    }
    legend("bottomright", labels, col = colors, lty = 1, lwd = 2, bty = "n", cex = .8)
  }
  hist(result$x, breaks = 80, probability = TRUE, col = "#E5E7EB", border = "white",
       main = "Fitted mixture densities", xlab = "Observation", ylab = "Density")
  xx <- seq(min(result$x), max(result$x), length.out = 700)
  density <- function(p) rowSums(vapply(seq_len(nrow(p)), function(j) {
    p$weight[j] * dnorm(xx, p$mean[j], p$sd[j])
  }, numeric(length(xx))))
  lines(xx, density(result$truth), col = "#222222", lty = 2, lwd = 2)
  for (method in names(result$fits)) {
    lines(xx, density(result$fits[[method]]$parameters), col = colors[method], lwd = 2)
  }
  legend("topright", c("True density", labels), col = c("#222222", colors),
         lty = c(2, 1, 1), bty = "n", cex = .75)
  p <- result$components
  plot(seq_len(nrow(result$truth)), result$truth$weight, type = "b", pch = 4,
       ylim = range(c(result$truth$weight, p$weight)), xlab = "Component (ordered by mean)",
       ylab = "Mixture weight", main = "Estimated weights", lty = 2)
  for (method in names(result$fits)) {
    one <- p[p$method == method, ]
    lines(one$component, one$weight, type = "b", pch = 16, col = colors[method])
  }
  legend("bottomright", c("Truth", labels), col = c("#222222", colors),
         lty = c(2, 1, 1), bty = "n", cex = .75)
}

if (isTRUE(getOption("squarem_demo.run", TRUE))) {
  squarem_comparison <- do.call(run_squarem_comparison, SETTINGS)
}
