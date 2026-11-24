options(slider_mixsqp_repair.run = FALSE)
source("script/analysis/repair_plot_initialization_mixsqp.R")

# A small positive weight can give a large unweighted active-gradient error,
# even though the available mean-log-likelihood improvement is negligible.
L <- matrix(rep(c(1, .9984711932647, rep(.5, 15)), each = 287), 287, 17)
near <- c(1 - 1e-6, 1e-6, rep(0, 15))
check <- slider_mixture_check(L, near)
stopifnot(check$old_residual > 1e-3, check$gap < 1e-8,
          slider_check_passes(check))
# Conversely, a missing better component must still be rejected.
wrong <- c(0, 1, rep(0, 15))
check_wrong <- slider_mixture_check(L, wrong)
stopifnot(check_wrong$inactive_gain > 1e-3, !slider_check_passes(check_wrong))
stopifnot(!slider_check_passes(slider_mixture_check(L, rep(0, 17))))

# Complete integration: one unchanged near-optimal fit, one retry, and two
# accepted fits copied unchanged, including their diagnostic/plot rows.
work <- tempfile("mixsqp_repair_", tmpdir = "tmp")
previous <- file.path(work, "original")
results <- file.path(work, "likelihoods")
dir.create(previous, recursive = TRUE)
dir.create(results)
file.copy("script/initialization_likelihoods/likelihood_helpers.R", results)
grid <- seq(-1, 1, length.out = 17)
fits <- weights <- diagnostics <- index <- list()
for (i in 1:4) {
  tissue <- c("Tissue_A", "Tissue_A", "Tissue_B", "Tissue_B")[i]
  type <- c("add", "slider", "add", "slider")[i]
  accepted <- i > 2
  w <- if (i == 1) near else if (i == 2) wrong else c(1, rep(0, 16))
  ids <- paste(seq_len(nrow(L)), tissue, type, sep = "::")
  ln <- log(L)
  dimnames(ln) <- list(ids, sprintf("delta_%+.3f", grid))
  scaled <- exp(ln)
  meta <- data.frame(row_id = ids, gene = paste0("G", seq_len(nrow(L))),
                     p_additive = 1e-8, neg_log10_p_add = 8)
  x <- list(log_L = ln, L = scaled, log_BF = ln,
    log_scale = rep(0, nrow(L)), log_null = rep(0, nrow(L)),
    row_metadata = meta, tissue = tissue, lead_type = type, delta_grid = grid)
  file <- paste0("matrix_", i, ".rds")
  saveRDS(x, file.path(results, file))
  index[[i]] <- data.frame(tissue = tissue, lead_type = type, n_rows = nrow(L), rds = file)
  f <- list(x = w, status = "converged to optimal solution")
  fits[[i]] <- list(tissue = tissue, lead_type = type, delta_grid = grid,
    n_genes = nrow(L), row_ids = ids, p_cutoff = 1e-5,
    source_rds = file.path(results, file), fit = f, accepted = accepted)
  status <- if (accepted) f$status else paste("NOT ACCEPTED:", f$status)
  weights[[i]] <- data.frame(tissue = tissue, lead_type = type, delta = grid,
    weight = if (accepted) w else rep(NA_real_, 17), n_genes = nrow(L),
    p_cutoff = 1e-5, status = status)
  diagnostics[[i]] <- data.frame(tissue = tissue, lead_type = type,
    n_available = nrow(L), n_genes = nrow(L), p_cutoff = 1e-5,
    accepted = accepted, kkt_residual = slider_mixture_check(L, w)$old_residual,
    status = status)
}
write.csv(do.call(rbind, index), file.path(results, "tissue_index.csv"), row.names = FALSE)
saveRDS(list(fits = fits, results = results, p_cutoff = 1e-5), file.path(previous, "mixsqp_fits.rds"))
saveRDS(do.call(rbind, weights), file.path(previous, "mixsqp_weights.rds"))
write.csv(do.call(rbind, diagnostics), file.path(previous, "mixsqp_diagnostics.csv"), row.names = FALSE)
original_files <- list.files(work, recursive = TRUE, full.names = TRUE)
hash_before <- tools::md5sum(original_files)
out <- repair_slider_mixsqp(previous)
hash_after <- tools::md5sum(original_files)
stopifnot(identical(hash_before, hash_after), all(out$diagnostics$accepted))
new <- readRDS(file.path(paste0(previous, "_checked"), "mixsqp_fits.rds"))
stopifnot(identical(new$fits[[1]]$fit$x, near),
          new$fits[[2]]$fit$x[1] > .999,
          identical(new$fits[[3]], fits[[3]]), identical(new$fits[[4]], fits[[4]]))
stopifnot(max(abs(aggregate(weight ~ tissue + lead_type, out$weights, sum)$weight - 1)) < 1e-8)
layers <- ggplot2::ggplot_build(out$plot)$data
stopifnot(identical(sort(unique(layers[[1]]$xintercept)), grid))
cat("PASS: tiny-weight check, missing-component retry, preservation of accepted fits and source files, 17 dashed guides.\n")
cat("Preview:", file.path(paste0(previous, "_checked"), "mixsqp_weights_by_tissue.png"), "\n")
