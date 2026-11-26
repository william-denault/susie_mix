script <- "output/plot_slider_monitoring_smooth_unimodal_2026-11-26.R"
work <- tempfile("monitoring_priors_", tmpdir = "tmp")
dir.create(file.path(work, "inputs"), recursive = TRUE)
h <- read.csv("temp/prior_history.csv", check.names = FALSE)
cols <- sprintf("w_%02d", 1:17); grid <- seq(-1, 1, length.out = 17)
initial <- h[h$stage == 0, c("tissue", cols)]
w <- (as.matrix(initial[cols]) - .2/17)/.8
stopifnot(all(w >= 0), max(abs(rowSums(w) - 1)) < 1e-8)

# Synthetic plotting fixtures. No changes to the user's real inputs.
# Use real saved EM history plus synthetic Unimodal densities for layout testing.
basis_env <- new.env()
code <- parse("experiments/slider_l1_initialization/density_comparison_2026-11-19/compare_prior_densities.R")
eval(code[1:2], basis_env)
fine <- seq(-1, 1, length.out = 801)
dw <- dd <- dx <- vector("list", nrow(initial))
for (i in seq_len(nrow(initial))) {
  t <- initial$tissue[i]
  b <- basis_env$slider_basis(grid, fine, data.frame(mode = 0.125, left = .30, right = .125))
  a <- c(.98, .02)
  um <- drop(b$B %*% a); ud <- drop(b$D %*% a)
  # Smoothed fixture density for the real original grid masses.
  sd <- approx(grid, w[i, ], xout = fine)$y
  sd <- sd / sum(diff(fine) * (head(sd, -1) + tail(sd, -1)) / 2)
  dw[[i]] <- data.frame(tissue = t, model = rep(c("Smooth", "Unimodal"), each = 17),
                        delta = grid, fitted_mass = c(w[i, ], um))
  dd[[i]] <- data.frame(tissue = t, model = rep(c("Smooth", "Unimodal"), each = length(fine)),
                        delta = fine, density = c(sd, ud))
  dx[[i]] <- data.frame(tissue = t, model = c("Smooth", "Unimodal"), accepted = TRUE,
                        mode = c(NA, .125), profile_complete = TRUE)
}
comparison <- list(settings = list(p_cutoff = .01, unimodal_modes = seq(-1, 1, length.out = 33)),
                   weights = do.call(rbind, dw), densities = do.call(rbind, dd),
                   diagnostics = do.call(rbind, dx))
saveRDS(comparison, file.path(work, "inputs/source_comparison.rds"))
write.csv(initial, file.path(work, "initial_priors.csv"), row.names = FALSE)
h$iteration[h$stage >= 25] <- 1L
write.csv(h, file.path(work, "prior_history.csv"), row.names = FALSE)

run_script <- function(selected_iterations = 0:1) {
  env <- new.env(parent = globalenv())
  for (e in parse(script)) {
    if (is.call(e) && identical(e[[1]], as.name("<-"))) {
      lhs <- as.character(e[[2]])
      if (identical(lhs, "root")) {env$root <- work; next}
      if (identical(lhs, "plot_iterations")) {env$plot_iterations <- selected_iterations; next}
    }
    eval(e, env)
  }
  env
}
png(file.path(work, "01_monitoring.png"), width = 1800, height = 1400, res = 150)
invisible(capture.output(env <- run_script()))
dev.off()
png(file.path(work, "02_density_panel.png"), width = 2700, height = 2700, res = 150)
env$plot_density_panel(); dev.off()
png(file.path(work, "03_history_panel.png"), width = 2700, height = 2700, res = 150)
env$plot_panel(); dev.off()
png(file.path(work, "04_individual.png"), width = 1500, height = 1100, res = 140)
env$plot_individuals("Adipose Tissue"); dev.off()
out <- env$save_all_plots(file.path(work, "exports"), selected = c("Thyroid", "Kidney"))
stopifnot(length(list.files(out, pattern = "\\.pdf$")) == 5,
          file.exists(file.path(out, "tail_probabilities_percent.csv")),
          max(abs(env$starting - as.matrix(initial[cols]))) < 1e-12,
          nrow(env$history) == nrow(h[h$prior_role == "updated", ]),
          setequal(unique(env$history$iteration), 0:1),
          nrow(env$monitoring) == 55 * nrow(initial),
          max(abs(env$smooth - w)) < 1e-12)
for (s in c(1, 25, 55)) {
  current <- h[h$stage == s, ]; prev <- h[h$stage == s-1, ]
  expected <- rowSums(abs(as.matrix(current[match(initial$tissue, current$tissue), cols]) -
                         as.matrix(prev[match(initial$tissue, prev$tissue), cols])))
  m <- env$monitoring[env$monitoring$update == s, ]
  stopifnot(max(abs(m$diff - expected)) < 1e-12)
  sm <- env$monitoring_summary[env$monitoring_summary$update == s, ]
  stopifnot(abs(sm$mean_diff - mean(expected)) < 1e-12,
            abs(sm$sd_diff - sd(expected)) < 1e-12)
}
f <- env$tail_probability_auc
stopifnot(abs(f(grid, rep(1,17), .3) - .7) < 1e-12,
          abs(f(grid, 1-abs(grid), .3) - .49) < 1e-12,
          f(grid, rep(1,17), 0) == 1, f(grid, rep(1,17), 1) == 0,
          f(grid, rep(1,17), 2) == 0,
          abs(f(grid, rep(15,17), .37) - .63) < 1e-12,
          all(vapply(seq(0,1,length.out=30), function(t) f(grid,w[1,],t), numeric(1)) <= 1))
u <- function(x) ifelse(x <= .125, dnorm((x-.125)/.30), dnorm((x-.125)/.125))
z <- integrate(u, -1, 1, subdivisions = 1000)$value
expected_density_tail <- .98 * (integrate(u,-1,-.3)$value + integrate(u,.3,1)$value)/z + .02*.7
stopifnot(max(abs(env$tail_summary$unimodal_density_percent/100 - expected_density_tail)) < 1e-5)

# Selected pass 001 still uses the preceding pass-000 prior for its first step.
pdf(file.path(work, "edge_cases.pdf"))
invisible(capture.output(only1 <- run_script(1L)))
stopifnot(min(only1$monitoring$update) == 25,
          identical(only1$monitoring$diff[only1$monitoring$update == 25],
                    env$monitoring$diff[env$monitoring$update == 25]))
# Unaccepted Unimodal fit must be unavailable, never replaced by uniform.
comparison$diagnostics$accepted[comparison$diagnostics$tissue == "Kidney" &
                                 comparison$diagnostics$model == "Unimodal"] <- FALSE
saveRDS(comparison, file.path(work,"inputs/source_comparison.rds"))
invisible(capture.output(missing <- suppressWarnings(run_script())))
stopifnot(is.na(missing$tail_summary$unimodal_grid_auc_percent[missing$tail_summary$tissue == "Kidney"]),
          is.na(missing$tail_summary$unimodal_density_percent[missing$tail_summary$tissue == "Kidney"]))
missing$plot_individuals("Kidney", density=TRUE)
missing$plot_individuals("Kidney")
# No committed updates: latest is the actual start and monitoring remains valid.
write.csv(h[h$stage == 0, ], file.path(work, "prior_history.csv"), row.names = FALSE)
invisible(capture.output(empty <- suppressWarnings(run_script())))
stopifnot(nrow(empty$monitoring) == 0, identical(empty$latest, empty$starting))
empty$plot_panel(c("Thyroid", "Kidney")); dev.off()
cat("PASS: 000/001 monitoring including boundary; AUC and density integration; all updates; unavailable/no-update cases; PDF/PNG rendering.\n")
cat(normalizePath(work, winslash = "/"), "\n")
