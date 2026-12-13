# Run from project root: Rscript --vanilla script/analysis_slider_npmle_unimod_reuse100_20261206/tests/test_slider_analysis.R
root <- normalizePath(getwd(), winslash = "/")
here <- file.path(root, "script/analysis_slider_npmle_unimod_reuse100_20261206")
for (file in list.files(here, pattern = "\\.R$", full.names = TRUE)) parse(file)
source(file.path(here,"tests/fixture_settings.R"))
source(file.path(here, "slider_em_utils.R"))
source(file.path(here, "checkpoint_utils.R"))
source(file.path(here, "summary_functions.R"))
source(file.path(here, "model_comparison_functions.R"))
source(file.path(here, "case_pip_functions.R"))
source(file.path(here, "plot_functions.R"))
source(file.path(here, "expression_functions.R"))
test_dir <- tempfile("slider_analysis_")
dir.create(test_dir)
pdf(file.path(test_dir, "interactive_plots.pdf"))
on.exit_cleanup <- function() { dev.off(); unlink(test_dir, recursive = TRUE) }
ids <- paste0("chr1_", c(100, 200, 300), "_A_G_b38_G")
make_slider <- function(alpha = rbind(c(.75, .2, .05), c(.1, .8, .1)),
                        cs = list(L1 = c(1L, 2L), L2 = c(1L, 2L)), forced = c(FALSE, FALSE, TRUE)) {
  colnames(alpha) <- ids
  grid <- c(-1, 0, 1)
  w <- array(0, c(2, 3, 3))
  post <- list(c(.98, .01, .01), c(.01, .01, .98))
  for (l in 1:2) for (j in 1:3) w[l, j, ] <- alpha[l, j] * if (forced[j]) c(0, 1, 0) else post[[l]]
  f <- list(alpha = alpha, alpha_delta = w, delta_grid = grid, pip = 1 - apply(1 - alpha, 2, prod),
    delta_forced = forced, genotype_counts = cbind(`0` = c(30, 25, 45), `1` = c(15, 20, 4), `2` = c(5, 5, 1)),
    min_obs = 5L, sets = list(cs = cs, cs_index = seq_along(cs),
      purity = data.frame(min.abs.corr = rep(.9, length(cs)), row.names = names(cs))), converged = TRUE,
    elbo = c(-102, -90), KL = 3)
  list(fit_slide_prior = f, predictor_map = data.frame(predictor_index = 1:3, predictor_name = ids, snp = ids),
       n_ind = 50L, min_pv = 1e-10)
}
make_add <- function(lead) {
  a <- matrix(c(.025, .025, .025), 1, dimnames = list(NULL, ids)); a[1, lead] <- .95
  list(susie_add = list(alpha = a, pip = as.numeric(a), sets = list(cs = list(L1 = as.integer(lead)),
    cs_index = 1L, purity = data.frame(min.abs.corr = 1, row.names = "L1")), converged = TRUE,
    elbo = c(-110, -100), KL = 5),
    add_predictor_map = data.frame(predictor_index = 1:3, predictor_name = ids, snp = ids), n_ind = 50L)
}
stopifnot(sem_delta(c(0, 1, 0), c(-1, 0, 1))$lfsr == 1,
          abs(sem_delta(c(.98, .01, .01), c(-1, 0, 1))$lfsr - .02) < 1e-12)
# Prune components, not SNPs: posterior tails outside the retained CS remain.
prune_fit <- make_slider(cs = list(L1 = 1L))$fit_slide_prior
stopifnot(isTRUE(all.equal(sem_cs_pruned_pip(prune_fit), c(.75, .2, .05))),
  all(sem_cs_pruned_pip(prune_fit) < prune_fit$pip))
# Check the calculation against the installed fitter's implementation,
# including reordered/nonconsecutive CS indices, zero V, weights and no CS.
package_pip <- get("susie_get_pip", asNamespace("susieRSlidePrior"))
check_pruning <- function(f) {
  class(f) <- "susie"
  stopifnot(isTRUE(all.equal(sem_cs_pruned_pip(f), as.numeric(package_pip(f, prune_by_cs = TRUE)), tolerance = 1e-12)))
}
check_pruning(prune_fit)
prune_fit$sets <- list(cs = list(L2 = 2L), cs_index = 2L)
check_pruning(prune_fit)
prune_fit$V <- c(1, 0); check_pruning(prune_fit)
stopifnot(all(sem_cs_pruned_pip(prune_fit) == 0))
prune_fit$V <- c(1, 1); prune_fit$slot_weights <- c(.5, .8); check_pruning(prune_fit)
prune_fit$sets <- list(cs = list(L2 = 2L, L1 = 1L), cs_index = c(2L, 1L)); check_pruning(prune_fit)
prune_fit$sets <- list(cs = NULL, cs_index = NULL); check_pruning(prune_fit)
f <- make_slider()$fit_slide_prior
stopifnot(identical(sem_selected_cs(f), c(1L, 2L, NA_integer_)))
# Selection must consider membership, not a larger alpha in a non-containing component.
f$sets$cs <- list(L1 = 1L, L2 = 2L); f$alpha[2, 1] <- .9
stopifnot(sem_selected_cs(f)[1] == 1L)
bad <- make_slider(); bad$fit_slide_prior$alpha_delta[1, 1, 1] <- 0
stopifnot(inherits(try(sem_validate_slider(bad$fit_slide_prior, bad$predictor_map), silent = TRUE), "try-error"))

s0 <- slider_settings; s0$project_dir <- root; s0$results_root <- file.path(test_dir, "fits")
s0$summary_root <- file.path(test_dir, "summary_slider_em"); s0$baseline_dir <- file.path(test_dir, "baseline")
s0$tissues <- c("A", "B", "C", "D", "Missing"); s0$expression_plots <- FALSE
s <- sem_context(s0)
dir.create(s$results_dir, recursive = TRUE); dir.create(s$baseline_dir)
# One gene has a seed in A; in B the same SNP is forced, in C outside all CSs,
# and in D absent from the tissue's fitted SNP map.
A <- make_slider(cs = list(L1 = 1L))
B <- make_slider(cs = list(L1 = 1L), forced = c(TRUE, FALSE, TRUE))
C <- make_slider(cs = list(L1 = 2L))
D <- make_slider(cs = list(L1 = 2L))
D$fit_slide_prior$alpha <- D$fit_slide_prior$alpha[, -1, drop = FALSE]
D$fit_slide_prior$alpha_delta <- D$fit_slide_prior$alpha_delta[, -1, , drop = FALSE]
D$fit_slide_prior$pip <- D$fit_slide_prior$pip[-1]
D$fit_slide_prior$delta_forced <- D$fit_slide_prior$delta_forced[-1]
D$fit_slide_prior$genotype_counts <- D$fit_slide_prior$genotype_counts[-1, , drop = FALSE]
D$predictor_map <- D$predictor_map[-1, ]; D$predictor_map$predictor_index <- 1:2
out <- list(A = A, B = B, C = C, D = D); attr(out, "em_iteration") <- 1L
saveRDS(out, file.path(s$results_dir, "GENE1.rds"))
saveRDS(list(A = make_add(2), B = make_add(2), C = make_add(2), D = make_add(2)), file.path(s$baseline_dir, "GENE1.rds"))
out2 <- list(A = make_slider()); attr(out2, "em_iteration") <- 1L
saveRDS(out2, file.path(s$results_dir, "GENE2.rds"))
saveRDS(list(A = make_add(3)), file.path(s$baseline_dir, "GENE2.rds"))
delta <- sem_summarize_delta(s)
stopifnot(nrow(delta$errors) == 0, nrow(delta$results) == 6, any(delta$results$lead_delta_forced),
          delta$results$lead_lfsr[delta$results$tissue == "B"] == 1)
cross <- sem_cross_tissue(s)
r <- cross$results[cross$results$gene == "GENE1" & cross$results$snp == ids[1], ]
stopifnot(r$status[r$tissue == "A"] == "ok", r$status[r$tissue == "B"] == "forced_delta_zero",
          r$status[r$tissue == "C"] == "not_in_reported_cs", r$status[r$tissue == "D"] == "snp_absent_after_qc",
          r$status[r$tissue == "Missing"] == "tissue_missing", all(is.na(r$delta_mean[r$tissue != "A"])),
          r$delta_mean_raw[r$tissue == "B"] == 0,
          !anyDuplicated(cross$results[c("gene", "snp", "tissue")]))
cmp <- sem_comparisons(s)
stopifnot(nrow(cmp$errors) == 0, sum(cmp$cases$case_type == "one_cs_delta") == 3L,
          sum(cmp$cases$case_type == "additive_1_cs_vs_slider_2_cs") == 1L)
cache <- readRDS(file.path(s$output_dir, "case_data", cmp$cases$cache_file[cmp$cases$gene == "GENE2"]))
plot_models <- sem_get_case_plot_models(s, "GENE2")
pip_for_plot <- sem_case_pruned_pips(cache, plot_models, "A")
stopifnot(identical(pip_for_plot$pip, cache$pip$pip), !"pip_cs_pruned" %in% names(cache$pip))
saved_reader <- sem_read_gene
sem_read_gene <- function(...) stop("Should reuse plot-only cache")
stopifnot(identical(sem_get_case_plot_models(s, "GENE2"), plot_models))
sem_read_gene <- saved_reader
bad_plot_models <- plot_models; bad_plot_models$signature$slider$bytes <- 0
stopifnot(inherits(try(sem_case_pruned_pips(cache, bad_plot_models, "A"), silent = TRUE), "try-error"))
bad_plot_cache <- cache; bad_plot_cache$pip$pip[1] <- .3
stopifnot(inherits(try(sem_case_pruned_pips(bad_plot_cache, plot_models, "A"), silent = TRUE), "try-error"))
points <- cache$pip[cache$pip$model == "SuSiE slider", ]
stopifnot(nrow(points) == 3L, !anyDuplicated(points$snp), points$component[2] == 2L,
          abs(points$delta_mean[2] - .97) < 1e-12)
stopifnot(sem_distance(ids[1], ids[3]) == 200, is.na(sem_distance(ids[1], "chr2_300_A_G")))

if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("gridExtra", quietly = TRUE)) {
  audit <- sem_plot_cases(s)
  stopifnot(all(audit$status == "pip_only"), all(audit$likelihood_difference == 16), all(audit$likelihood_status == "ok"))
  pair <- sem_tissue_pair(cross, "A", "B")
  stopifnot(nrow(pair) == 0L)
  ggplot2::ggsave(file.path(test_dir, "empty_pair.png"), sem_joint_plot(pair, "A", "B"), width = 5, height = 4)
  # Exercise the editable exploration script with a project-local fixture facade.
  old <- Sys.getenv("SUSIE_MIX_PROJECT_DIR", unset = NA_character_)
  fixture <- file.path(test_dir, "project"); dir.create(file.path(fixture, "script/analysis_slider_npmle_unimod_reuse100_20261206"), recursive = TRUE)
  file.copy(list.files(here, pattern = "\\.R$", full.names = TRUE), file.path(fixture, "script/analysis_slider_npmle_unimod_reuse100_20261206"))
  s_export <- s0; s_export$project_dir <- fixture; s_export$summary_root <- s$output_dir
  dput(s_export, file = file.path(test_dir, "settings_dump.R"))
  writeLines(c("slider_settings <-", readLines(file.path(test_dir, "settings_dump.R"))), file.path(fixture, "script/analysis_slider_npmle_unimod_reuse100_20261206/settings.R"))
  Sys.setenv(SUSIE_MIX_PROJECT_DIR = fixture)
  source(file.path(fixture, "script/analysis_slider_npmle_unimod_reuse100_20261206/04_explore_summaries.R"), local = new.env(parent = globalenv()))
  if (is.na(old)) Sys.unsetenv("SUSIE_MIX_PROJECT_DIR") else Sys.setenv(SUSIE_MIX_PROJECT_DIR = old)
  stopifnot(file.exists(file.path(s$plot_dir, "joint_delta_all_tissue_pairs.pdf")))
  # Non-empty pairs are gene/SNP unique even when multiple source CSs seed them.
  joint2 <- cross
  a_rows <- cross$results[cross$results$tissue == "A", ]; a_rows$tissue <- "B"
  joint2$results <- rbind(cross$results[cross$results$tissue != "B", ], a_rows)
  joint2$seeds <- rbind(cross$seeds, cross$seeds)
  pair2 <- sem_tissue_pair(joint2, "A", "B", "both")
  stopifnot(nrow(pair2) == 3L, !anyDuplicated(pair2[c("gene", "snp")]))
  # Exact 0.05 and unavailable lfsr must be solid black; only <0.05 is coloured.
  ptab <- pip_for_plot; ptab$lfsr[ptab$model == "SuSiE slider"] <- c(.049, .05, NA)
  built <- ggplot2::ggplot_build(sem_plot_pip(ptab, "SuSiE slider", threshold = .05))$data[[1]]
  stopifnot(built$fill[1] != "black", all(built$fill[2:3] == "black"))
  # Updated case styling: colour only slider centres below .1, retain CS rings,
  # plot CS-pruned probabilities unchanged, with a separate range per model.
  ptab$pip_cs_pruned <- ptab$pip_cs_pruned / 10
  ptab$lfsr[ptab$model == "SuSiE slider"] <- c(.099, .1, NA)
  original_ptab <- ptab
  pa <- sem_plot_pip(ptab, "SuSiE 1.0"); ps <- sem_plot_pip(ptab, "SuSiE slider")
  ba <- ggplot2::ggplot_build(pa); bs <- ggplot2::ggplot_build(ps)
  stopifnot(all(ba$data[[1]]$colour == "black"), is.null(pa$scales$get_scales("fill")),
            is.null(pa$labels$subtitle), bs$data[[1]]$fill[1] != "black", all(bs$data[[1]]$fill[2:3] == "black"),
            all(bs$data[[2]]$shape == 1), nrow(bs$data[[2]]) == 2L,
            !identical(ba$layout$panel_params[[1]]$y.range, bs$layout$panel_params[[1]]$y.range),
            min(ba$data[[1]]$y) > 0, min(bs$data[[1]]$y) > 0,
            max(bs$layout$panel_params[[1]]$y.range) < .15)
  stopifnot(identical(ptab, original_ptab), identical(ps$data$pip, ptab$pip[ptab$model == "SuSiE slider"]),
    identical(bs$data[[1]]$y, ps$data$pip_cs_pruned), identical(ps$labels$y, "CS-pruned PIP"))
  stopifnot(inherits(try(sem_plot_pip(cache$pip, "SuSiE slider"), silent = TRUE), "try-error"))
  flat <- ptab; flat$pip_cs_pruned <- 0
  flat_plot <- ggplot2::ggplot_build(sem_plot_pip(flat, "SuSiE slider"))
  stopifnot(all(flat_plot$data[[1]]$y == 0), max(flat_plot$layout$panel_params[[1]]$y.range) > 0)
  # Saved slider CS order is not a ranking by distance. ADD2/Nerve's L1 is
  # identical to the additive lead, although its first saved CS is L2.
  dist_case <- data.frame(additive_lead_snp = "chr2_70739788_C_A_b38_C",
    slider1_cs = "L2", slider1_lead_snp = "chr2_70333807_C_T_b38_C",
    slider2_cs = "L1", slider2_lead_snp = "chr2_70739788_C_A_b38_C")
  dist_case <- sem_case_plot_distances(dist_case)
  stopifnot(dist_case$closest_lead_distance_bp == 0, dist_case$closest_slider_cs == "L1")
  closest <- sem_closest_lead(ids[1], data.frame(cs = c("L2", "L1"), lead_snp = c("chr2_100_A_G", ids[2])))
  stopifnot(closest$distance_bp == 100, closest$slider_cs == "L1")
  stopifnot(is.na(sem_closest_lead(ids[1], data.frame(cs = "L1", lead_snp = "chr2_100_A_G"))$distance_bp))
  boxes <- ggplot2::ggplot_build(sem_expression_plot(rep(0:2, each = 4), 1:12, "test", "rs1"))$data[[1]]
  stopifnot(identical(boxes$fill, c("#DCEAF7", "#91BCE2", "#4C78A8")))
}

# Current smooth-informed RCC checkpoint layout, including capped and skipped tissues.
s_cp0 <- s0; s_cp0$results_root <- file.path(test_dir, "smooth_checkpoints")
s_cp0$summary_root <- file.path(test_dir, "smooth_summaries")
dir.create(file.path(s_cp0$results_root, "inputs"), recursive = TRUE)
write.csv(data.frame(index = 1:3, gene = c("GENE1", "GENE2", "GENE3")),
  file.path(s_cp0$results_root, "inputs/genes.csv"), row.names = FALSE)
write.csv(data.frame(tissue = c("A", "B", "C", "D"), w_01 = .2, w_02 = .6, w_03 = .2),
  file.path(s_cp0$results_root, "latest_priors.csv"), row.names = FALSE)
s_cp <- sem_context(s_cp0); dir.create(s_cp$results_dir, recursive = TRUE)
checkpoint <- function(tissues, index, gene, complete = TRUE) list(index = index, gene = gene, iteration = 1L,
  complete = complete, stage = 65L, batch = 4L, prior_md5 = "per-gene-prior", fit_policy = "capped100",
  tissues = lapply(tissues, function(x) list(status = if (isTRUE(x$fit_slide_prior$converged)) "ok" else "iteration_cap",
    snps = colnames(x$fit_slide_prior$alpha), sample_ids = paste0("id", 1:50), n = 50L,
    n_snps = ncol(x$fit_slide_prior$alpha), fit_slide_prior = x$fit_slide_prior)))
cp1 <- checkpoint(out, 1L, "GENE1")
cp1$tissues$C <- list(status = "too_few_samples", n = 12L, n_snps = 0L, sample_ids = character(), snps = character())
cp2 <- checkpoint(out2, 2L, "GENE2")
cp2$tissues$A$status <- "iteration_cap"; cp2$tissues$A$fit_slide_prior$converged <- FALSE
cp3 <- checkpoint(out2, 3L, "GENE3", FALSE)
for (i in 1:3) saveRDS(get(paste0("cp", i)), file.path(s_cp$results_dir, sprintf("gene_%06d.rds", i)))
d_cp <- sem_summarize_delta(s_cp)
stopifnot(nrow(d_cp$errors) == 0L, nrow(d_cp$results) == 5L,
          sum(d_cp$files$status == "incomplete_checkpoint") == 1L,
          any(d_cp$results$gene == "GENE2" & d_cp$results$fit_status == "iteration_cap" & !d_cp$results$converged),
          all(d_cp$results$prior_md5 == "per-gene-prior"),
          all(grepl("^gene_[0-9]+[.]rds$", d_cp$results$file)),
          any(d_cp$audit$fit_status == "too_few_samples"))
# A previously partial gene finishing later must not alter this frozen analysis cohort.
cp3$complete <- TRUE; saveRDS(cp3, file.path(s_cp$results_dir, "gene_000003.rds"))
c_cp <- sem_cross_tissue(s_cp)
stopifnot(!"GENE3" %in% c_cp$results$gene,
          all(c_cp$results$status[c_cp$results$gene == "GENE1" & c_cp$results$tissue == "C"] == "tissue_skipped"),
          any(c_cp$results$fit_status == "iteration_cap", na.rm = TRUE))
p_cp <- sem_comparisons(s_cp)
stopifnot(nrow(p_cp$errors) == 0L, nrow(p_cp$cases) == 4L,
          any(p_cp$cases$gene == "GENE2" & p_cp$cases$slider_fit_status == "iteration_cap"),
          all(p_cp$cases$min_pv_source == "unavailable"), basename(s_cp$prior_file) == "latest_priors.csv")
bad_cp <- cp3; bad_cp$gene <- "WRONG"; saveRDS(bad_cp, file.path(s_cp$results_dir, "gene_000003.rds"))
stopifnot(inherits(try(sem_read_gene(file.path(s_cp$results_dir, "gene_000003.rds"), s_cp), silent = TRUE), "try-error"))
cp1$test_changed <- rep("changed", 1000); saveRDS(cp1, file.path(s_cp$results_dir, "gene_000001.rds"))
stopifnot(inherits(try(sem_assert_snapshot(d_cp$metadata, s_cp), silent = TRUE), "try-error"))

source(file.path(here, "tests/test_checkpoint_resume.R"))

# Use the installed slider fitter for an actual two-lead regression smoke test.
if (requireNamespace("susieRSlidePrior", quietly = TRUE)) {
  set.seed(807)
  X <- cbind(SNP1 = rbinom(350, 2, .4), SNP2 = rbinom(350, 2, .35))
  y <- 1.8 * (X[, 1] - .6 * (X[, 1] == 1)) + 1.4 * (X[, 2] + .5 * (X[, 2] == 1)) + rnorm(nrow(X))
  grid <- seq(-1, 1, length.out = 17); prior <- rep(.03, 17); prior[9] <- .52
  reg <- sem_slider_regression(X, y, prior, grid, 5L, s)
  stopifnot(max(abs(reg$adjusted[, 1] + reg$contribution[, 2] - y)) < 1e-10,
            max(abs(reg$adjusted[, 2] + reg$contribution[, 1] - y)) < 1e-10,
            max(abs(rowSums(reg$contribution) + reg$coefficients[1, "additive"] - predict(reg$fit, newx = X))) < 1e-8)
  fig <- gridExtra::arrangeGrob(
    sem_plot_pip(pip_for_plot, "SuSiE 1.0"), sem_plot_pip(pip_for_plot, "SuSiE slider"),
    sem_expression_plot(X[, 1], reg$adjusted[, 1], "CS1 adjusted for CS2", "SNP1", TRUE),
    sem_expression_plot(X[, 2], reg$adjusted[, 2], "CS2 adjusted for CS1", "SNP2", TRUE), ncol = 2)
  preview <- file.path(root, "tmp/slider_analysis_test_preview.png")
  dir.create(dirname(preview), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(preview, fig, width = 14, height = 10, dpi = 120, bg = "white")
  cat("Real slider regression passed; preview:", preview, "\n")

  # Exercise the complete expression-plot path with synthetic transported GTEx
  # data. Only the file/PLINK transport is replaced; tissue reconstruction,
  # posterior regression, plotting, prior freezing and audit writing are real.
  sem_load_expression_helpers(s)
  X3 <- cbind(X, rbinom(nrow(X), 2, .4)); colnames(X3) <- ids
  rownames(X3) <- paste0("subject", seq_len(nrow(X3)))
  ph <- data.frame(SUBJID = rownames(X3), SMTS = "A", count = exp(y / 3) * 50,
                   total_read_count = rep(1e6, nrow(X3)), SEX = rep(0:1, length.out = nrow(X3)))
  normalized <- inverse_normal_transform(log1p(ph$count))
  yy <- inverse_normal_transform(resid(lm(normalized ~ SEX, data = ph)))
  gd <- list(geno_all = X3, pheno_gene = do.call(rbind, lapply(c("A", "B", "C", "D"), function(t) { z <- ph; z$SMTS <- t; z })))
  for (cf in cmp$cases$cache_file) {
    z <- readRDS(file.path(s$output_dir, "case_data", cf))
    z$slider_meta$sample_ids <- rownames(X3); z$slider_meta$n_ind <- nrow(X3); z$slider_meta$mean_phe <- mean(yy)
    z$slider_meta$snps <- ids; z$slider_meta$genotype_counts <- cbind(`0` = colSums(X3 == 0), `1` = colSums(X3 == 1), `2` = colSums(X3 == 2))
    z$slider_meta$delta_grid <- grid
    saveRDS(z, file.path(s$output_dir, "case_data", cf))
  }
  z <- readRDS(file.path(s$output_dir, "case_data", cf))
  d <- sem_prepare_tissue(gd, "A", z$slider_meta, s)
  stopifnot(max(abs(d$y - yy)) < 1e-10)
  bad_meta <- z$slider_meta; bad_meta$sample_ids <- rev(bad_meta$sample_ids)
  stopifnot(inherits(try(sem_prepare_tissue(gd, "A", bad_meta, s), silent = TRUE), "try-error"))
  prior_table <- data.frame(tissue = c("A", "B", "C", "D"), matrix(rep(prior, each = 4), 4))
  names(prior_table)[-1] <- sprintf("w_%02d", 1:17)
  s_expr <- s; s_expr$expression_plots <- TRUE; s_expr$prior_file <- file.path(test_dir, "latest_prior.csv")
  write.csv(prior_table, s_expr$prior_file, row.names = FALSE)
  env <- new.env(parent = globalenv())
  source(file.path(here, "expression_functions.R"), local = env)
  env$sem_load_expression_helpers <- function(s) invisible(TRUE)
  env$sem_load_expression_inputs <- function(s) list()
  env$sem_prepare_gene <- function(...) gd
  full <- env$sem_plot_cases(s_expr)
  stopifnot(all(full$status == "plotted"), !is.na(full$prior_md5[full$case_type == "additive_1_cs_vs_slider_2_cs"]))
  stopifnot(!length(list.files(s$plot_dir, pattern = "\\.rds$", recursive = TRUE)),
    length(list.files(file.path(s$output_dir, "plot_data/additive_1_cs_vs_slider_2_cs"), pattern = "_regression\\.rds$")) == 1L)
  # Keep a full titled case image for visual inspection, separate from summaries.
  image_row <- full[full$case_type == "additive_1_cs_vs_slider_2_cs", ]
  file.copy(file.path(s$plot_dir, image_row$case_type, image_row$file),
            file.path(root, "tmp/slider_analysis_full_case_preview.png"), overwrite = TRUE)
} else stop("susieRSlidePrior is required for the real regression smoke test.")
cat("PASS: delta/lfsr, CS membership, cross-tissue NA reasons, case selection, plotting and regression.\n")
on.exit_cleanup()
