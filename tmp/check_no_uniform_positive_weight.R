.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6",
            "C:/Users/willi/AppData/Local/R/win-library/4.5", .libPaths()))
e <- new.env(); code <- parse("output/fit_unimodal_no_uniform_2026-11-26.R")
eval(code[-length(code)], e)
old <- new.env(); code <- parse("experiments/slider_l1_initialization/density_comparison_2026-11-19/compare_prior_densities.R")
eval(code[-length(code)], old)
work <- tempfile("positive_uniform_validation_", tmpdir = "tmp")
root <- file.path(work, "run"); res <- file.path(root, "reports/full/likelihoods")
dir.create(res, recursive = TRUE); dir.create(file.path(root, "code"))
base <- "experiments/slider_l1_initialization/dist/slider_l1_susie_native_midway3_2026-11-19"
file.copy(file.path(base, "fit_mixsqp.R"), file.path(root, "code"))
file.copy(file.path(base, "likelihood_helpers.R"), res)
writeLines('{"fixture_only": true}', file.path(root, "full_DONE.json"))
grid <- seq(-1, 1, length.out = 17)
b <- old$slider_basis(grid, grid, data.frame(mode = .125, left = .125, right = .125))
prob <- drop(b$B %*% c(.55, .45))
counts <- round(2500*prob)
cells <- rep(seq_along(grid), counts); n <- length(cells)
ids <- paste0("synthetic_", seq_len(n)); tissue <- "Synthetic_uniform_45pct"
logbf <- matrix(-1000, n, 17); logbf[cbind(seq_len(n), cells)] <- 0; rownames(logbf) <- ids
x <- list(tissue = tissue, delta_grid = grid, log_L = logbf, log_BF = logbf, L = exp(logbf),
  log_scale = rep(0, n), log_null = rep(0, n), row_metadata = data.frame(row_id = ids,
  gene = ids, tissue = tissue, min_p_additive = 1e-8, neg_log10_min_p_additive = 8, V = 1))
write.csv(data.frame(tissue = tissue, rds = "tissue.rds"), file.path(res, "tissue_index.csv"), row.names = FALSE)
saveRDS(x, file.path(res, "tissue.rds"))
pdf(file.path(work, "original_printed.pdf"))
original <- old$compare_slider_densities(root, p_cutoff = .01, outdir = file.path(work, "original"))
dev.off()
a <- e$compare_unimodal_no_uniform(root, file.path(original$outdir, "density_comparison.rds"),
  focus_tissues = tissue, outdir = file.path(work, "no_uniform"), show_plots = FALSE)
stopifnot(all(a$diagnostics$accepted), all(a$diagnostics$profile_complete),
  a$comparison$original_uniform_weight > .4,
  a$comparison$loglik_no_uniform_minus_original < -1,
  abs(a$comparison$tail_original_unimodal-a$comparison$tail_no_uniform) > .001,
  all(a$coefficients$component[a$coefficients$model == "Unimodal_no_uniform"] == "two_piece_normal"))
cat("PASS: substantial original uniform weight removed; refit changes density and tail; restricted objective decreases.\n",
    "Synthetic-only artifacts: ", work, "\n", sep = "")
