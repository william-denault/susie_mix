# Validation with synthetic likelihoods and an existing tiny native L=1 fixture.
# These outputs are NOT the user's RCC tissue results.
.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6",
            "C:/Users/willi/AppData/Local/R/win-library/4.5", .libPaths()))
script <- "output/fit_unimodal_no_uniform_2026-11-26.R"
e <- new.env()
code <- parse(script); eval(code[-length(code)], e)
old <- new.env()
code0 <- parse("experiments/slider_l1_initialization/density_comparison_2026-11-19/compare_prior_densities.R")
eval(code0[1:2], old)
grid <- seq(-1, 1, length.out = 17); fine <- seq(-1, 1, length.out = 10001)
shapes <- expand.grid(left = c(.125, .3, .75), right = c(.125, .3, .75))
set.seed(421)
for (m in c(-1, -.1875, 0, .25, 1)) {
  k <- data.frame(mode = m, shapes)
  b <- e$nu_basis(grid, fine, k); b0 <- old$slider_basis(grid, fine, k)
  stopifnot(ncol(b$B) == 9L, !any(b$kernels$component == "uniform"),
    max(abs(b$B-b0$B[, 1:9])) < 1e-14, max(abs(b$D-b0$D[, 1:9])) < 1e-14,
    max(abs(colSums(b$B)-1)) < 1e-12,
    max(abs(colSums((b$D[-1, ] + b$D[-nrow(b$D), ])/2)*diff(fine)[1]-1)) < 1e-6)
  cc <- b$kernels; cc$weight <- rexp(9); cc$weight <- cc$weight/sum(cc$weight)
  for (a in c(0, .3, .37, 1)) {
    analytic <- e$nu_tail(cc, a)
    integrand <- function(x) drop(e$nu_basis(grid, x, k)$D %*% cc$weight)
    numeric_tail <- if (a == 1) 0 else integrate(integrand, -1, -a, subdivisions = 1000)$value +
      integrate(integrand, a, 1, subdivisions = 1000)$value
    stopifnot(abs(analytic-numeric_tail) < 1e-6)
  }
}
u <- data.frame(mode = NA_real_, left = NA_real_, right = NA_real_, component = "uniform", weight = 1)
stopifnot(abs(e$nu_tail(u, .3)-.7) < 1e-14)

work <- tempfile("no_uniform_validation_", tmpdir = "tmp"); dir.create(work)
base <- "tmp/density_validation_d0243ba9469a"
source_file <- file.path(base, "synthetic_comparison/density_comparison.rds")
a <- suppressWarnings(e$compare_unimodal_no_uniform(
  file.path(base, "synthetic_run"), source_file,
  focus_tissues = c("Asymmetric", "Unimodal"), outdir = file.path(work, "synthetic"), show_plots = FALSE))
original <- readRDS(source_file)
stopifnot(identical(a$settings$p_cutoff, original$settings$p_cutoff),
          identical(a$settings$widths, original$settings$widths),
          identical(a$settings$unimodal_modes, original$settings$unimodal_modes),
          identical(a$row_ids, original$row_ids),
          all(is.na(a$weights$fitted_mass[a$weights$tissue %in% c("Filtered", "Flat")])))
for (t in c("Asymmetric", "Unimodal")) {
  d <- a$diagnostics[a$diagnostics$tissue == t & a$diagnostics$model == "Unimodal_no_uniform", ]
  profile <- a$mode_profile[a$mode_profile$tissue == t, ]
  stopifnot(d$accepted, d$profile_complete, d$uniform_weight == 0,
    abs(d$loglik-max(profile$loglik[profile$accepted])) < 1e-10)
  curve <- a$densities[a$densities$tissue == t & a$densities$model == "Unimodal_no_uniform", ]
  stopifnot(all(diff(curve$density[curve$delta <= d$mode]) >= -1e-10),
    all(diff(curve$density[curve$delta >= d$mode]) <= 1e-10))
  for (m in c("Smooth", "Unimodal")) {
    new_curve <- a$densities[a$densities$tissue == t & a$densities$model == m, ]
    old_curve <- original$densities[original$densities$tissue == t & original$densities$model == m, ]
    stopifnot(identical(new_curve$density, old_curve$density))
  }
}
stopifnot(all(a$comparison$loglik_no_uniform_minus_original <= 1e-3, na.rm = TRUE))
cc <- a$coefficients[a$coefficients$model == "Unimodal_no_uniform", ]
stopifnot(!any(cc$component == "uniform"),
  max(abs(tapply(cc$weight, cc$tissue, sum)-1)) < 1e-8,
  all(file.exists(file.path(a$outdir, c("density_comparison.png", "density_comparison.pdf",
    "density_focus.png", "density_focus.pdf", "comparison.csv", "unimodal_no_uniform.rds")))))

# Native saved likelihoods (3 genes/tissue), still a local validation fixture.
b <- e$compare_unimodal_no_uniform(file.path(base, "native_fixture_run"),
  file.path(base, "native_comparison/density_comparison.rds"),
  outdir = file.path(work, "native"), show_plots = FALSE)
stopifnot(all(b$diagnostics$accepted), all(b$diagnostics$n_genes == 3L),
          all(b$diagnostics$profile_complete))

# A mismatched saved subset/objective must not silently produce a comparison.
wrong <- original; wrong$row_ids$Asymmetric[1] <- "wrong-gene-id"
wrong_file <- file.path(work, "wrong_ids.rds"); saveRDS(wrong, wrong_file)
err <- tryCatch(e$compare_unimodal_no_uniform(file.path(base, "synthetic_run"), wrong_file,
  tissues = "Asymmetric", outdir = file.path(work, "rejected_ids"), show_plots = FALSE), error = identity)
stopifnot(inherits(err, "error"), grepl("gene IDs", conditionMessage(err)))
wrong <- original; wrong$diagnostics$loglik[1] <- wrong$diagnostics$loglik[1]+1
wrong_file <- file.path(work, "wrong_objective.rds"); saveRDS(wrong, wrong_file)
err <- tryCatch(e$compare_unimodal_no_uniform(file.path(base, "synthetic_run"), wrong_file,
  tissues = "Asymmetric", outdir = file.path(work, "rejected_objective"), show_plots = FALSE), error = identity)
stopifnot(inherits(err, "error"), grepl("objective differs", conditionMessage(err)))
cat("PASS: exact original kernels minus uniform; normalized, unimodal refits; analytic tails;\n",
    "selected best modes; inherited settings; identical original curves; failure handling;\n",
    "synthetic/native likelihood fits; provenance mismatch rejection; PNG/PDF outputs.\n",
    "Validation artifacts (not RCC results): ", work, "\n", sep = "")
