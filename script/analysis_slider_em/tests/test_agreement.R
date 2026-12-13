# Run from project root with Rscript --vanilla.
root <- normalizePath(getwd(), winslash = "/")
here <- file.path(root, "script/analysis_slider_em")
for (f in c("settings.R", "slider_em_utils.R", "checkpoint_utils.R", "summary_functions.R",
            "model_comparison_functions.R", "agreement_functions.R", "plot_functions.R",
            "agreement_tss_plot_functions.R", "agreement_likelihood_plot_functions.R",
            "agreement_plot_functions.R")) source(file.path(here, f))
test_dir <- tempfile("slider_agreement_"); dir.create(test_dir)
pdf(file.path(test_dir, "interactive.pdf"))
ids <- paste0("chr1_", seq(100, 600, 100), "_A_G_b38_G")
make_fit <- function(cs, leads = seq_along(cs)) {
  n <- max(1, length(cs)); a <- matrix(1 / 6, n, 6, dimnames = list(NULL, ids))
  for (i in seq_along(cs)) { a[i, ] <- .02; a[i, leads[i]] <- .9 }
  if (length(cs)) names(cs) <- paste0("L", seq_along(cs))
  w <- array(0, c(n, 6, 3))
  for (i in seq_len(n)) for (j in 1:6) w[i, j, ] <- a[i, j] * c(.98, .01, .01)
  list(alpha = a, pip = 1 - apply(1 - a, 2, prod), alpha_delta = w, delta_grid = c(-1, 0, 1),
    delta_forced = rep(FALSE, 6), genotype_counts = cbind(`0` = rep(25, 6), `1` = rep(20, 6), `2` = rep(5, 6)),
    min_obs = 5L, sets = list(cs = cs, cs_index = seq_along(cs),
      purity = data.frame(min.abs.corr = rep(.9, length(cs)), row.names = names(cs))),
    converged = TRUE, elbo = c(-110, -100), KL = 5)
}
map <- data.frame(predictor_index = 1:6, predictor_name = ids, snp = ids)
make_models <- function(acs, bcs, al = seq_along(acs), bl = seq_along(bcs)) {
  af <- make_fit(acs, al); bf <- make_fit(bcs, bl); bf$elbo <- c(-102, -90); bf$KL <- 3
  list(a = list(susie_add = af, add_predictor_map = map, n_ind = 50L),
       b = list(fit_slide_prior = bf, predictor_map = map, n_ind = 50L))
}
s0 <- slider_settings; s0$project_dir <- root
s0$results_root <- file.path(test_dir, "fits"); s0$baseline_dir <- file.path(test_dir, "baseline")
s0$summary_root <- file.path(test_dir, "summary"); s0$expression_plots <- FALSE
s <- sem_context(s0); dir.create(s$results_dir, recursive = TRUE); dir.create(s$baseline_dir)
models <- list(A_ZERO = make_models(list(), list()), B_LOST = make_models(list(1L), list()),
  C_THREE_ONE = make_models(list(1L, 2L, 3L), list(1:3), bl = 2L),
  D_ONE_THREE = make_models(list(1:3), list(1L, 2L, 3L), al = 2L),
  E_CHANGED_PLUS = make_models(list(1:3), list(1:3), 1L, 2L),
  F_CHANGED_MINUS = make_models(list(1:3), list(1:3), 1L, 3L),
  G_UNAVAILABLE = make_models(list(1L), list()), H_BAD_SAMPLE = make_models(list(1L), list(1L)))
models$G_UNAVAILABLE$b <- list(status = "too_few_samples", n_ind = 12L)
models$H_BAD_SAMPLE$a$sample_ids <- paste0("a", 1:50); models$H_BAD_SAMPLE$b$sample_ids <- paste0("b", 1:50)
for (g in names(models)) {
  z <- list(Tissue = models[[g]]$b); attr(z, "em_iteration") <- 1L
  saveRDS(z, file.path(s$results_dir, paste0(g, ".rds")))
  saveRDS(list(Tissue = models[[g]]$a), file.path(s$baseline_dir, paste0(g, ".rds")))
}
s$agreement_annotations <- data.frame(gene_name = names(models), chromosome = "1", start = 100, end = 400,
  strand = ifelse(names(models) == "F_CHANGED_MINUS", "-", "+"))
delta <- sem_summarize_delta(s)
stopifnot(sum(delta$files$status == "included") == 8, !"B_LOST" %in% delta$results$gene)
# Interrupt after committed genes, then plot the newest shards even though the
# periodically exported RDS still has no rows. Zero-CS fits must survive.
options(slider_summary_after_checkpoint = function(stage, i, task) if (stage == "agreement" && i == 2L) stop("test interruption"))
interrupted <- try(sem_summarize_agreement(s), silent = TRUE)
options(slider_summary_after_checkpoint = NULL)
stopifnot(inherits(interrupted, "try-error"))
partial <- sem_load_summary(s, "agreement_summary")
stopifnot(partial$metadata$progress$processed == 2L, partial$metadata$progress$total == 8L, !sem_is_complete(partial),
  identical(partial$results$n_cs_slider, c(0L, 0L)), identical(partial$results$n_cs_additive, c(0L, 1L)))
partial_plots <- sem_explore_agreement(s, partial)
stopifnot(sum(partial_plots$count_distribution$n_gene_tissues) == 2,
  sum(partial_plots$high_purity_counts$count_distribution$n_gene_tissues) == 2,
  partial_plots$high_purity_counts$summary$n_both_zero[1] == 1L,
  partial_plots$likelihood$summary$n_plotted == 0L,
  nrow(partial_plots$likelihood$bins) == 0L)
shards <- list.files(file.path(s$output_dir, "checkpoints/agreement/genes"), full.names = TRUE)
before <- tools::md5sum(shards)
complete <- sem_summarize_agreement(s)
stopifnot(identical(before, tools::md5sum(shards)), sem_is_complete(complete), nrow(complete$results) == 8L, nrow(complete$errors) == 0L)
d <- complete$results; rownames(d) <- d$gene
stopifnot(d["G_UNAVAILABLE", "status"] == "fit_unavailable", is.na(d["G_UNAVAILABLE", "n_cs_slider"]),
  d["H_BAD_SAMPLE", "status"] == "sample_mismatch", is.na(d["H_BAD_SAMPLE", "likelihood_difference"]),
  d["B_LOST", "count_relation"] == "slider_fewer", d["B_LOST", "n_additive_unmatched"] == 1,
  d["C_THREE_ONE", "n_matched_cs"] == 1, d["C_THREE_ONE", "n_slider_to_multiple_additive"] == 1,
  d["D_ONE_THREE", "n_matched_cs"] == 1, d["D_ONE_THREE", "n_additive_to_multiple_slider"] == 1,
  d["E_CHANGED_PLUS", "additive_tss_signed_bp"] == 0, d["E_CHANGED_PLUS", "slider_tss_signed_bp"] == 100,
  d["F_CHANGED_MINUS", "additive_tss_signed_bp"] == 300, d["F_CHANGED_MINUS", "slider_tss_signed_bp"] == 100,
  all(d$likelihood_difference[d$status == "comparable"] == 16))
plots <- sem_explore_agreement(s, complete)
stopifnot(nrow(plots$regions) == 6L, sum(plots$count_distribution$n_gene_tissues) == 6L,
  nrow(plots$complex_cases) == 2L, plots$tss_summary$n_paired_tss_regions == 2L,
  plots$tss_summary$fraction_slider_closer == .5,
  !length(list.files(s$plot_dir, pattern = "[.]rds$", recursive = TRUE)))
# All-CS curves include multi-CS regions and the additive-only B_LOST region,
# but not unavailable or sample-mismatched pairs. Each model has its own total.
stopifnot(identical(plots$all_cs_tss_summary$n_plotted_leads, c(7L, 6L)),
  sum(plots$all_cs_tss$included & plots$all_cs_tss$gene == "B_LOST") == 1L,
  all(plots$all_cs_tss$tss_signed_bp[plots$all_cs_tss$gene == "F_CHANGED_MINUS"] == c(300, 100)),
  all(tapply(plots$all_cs_tss_bins$proportion, plots$all_cs_tss_bins$model, sum) == 1))
hp <- plots$high_purity_counts
sq <- plots$cs_size_quantiles[plots$cs_size_quantiles$tissue == "All tissues", ]
stopifnot(identical(sq$n_cs, c(7L, 6L)), identical(sq$q50, c(1, 2)),
  all(sq$q75 == 3), all(sq$q100 == 3),
  all(sq$q0 == 1), file.exists(file.path(s$output_dir, "agreement_cs_size_quantiles.csv")))
stopifnot(nrow(hp$regions) == 6L, sum(hp$count_distribution$n_gene_tissues) == 6L,
  hp$summary$n_cs_additive[1] == 7L, hp$summary$n_cs_slider[1] == 6L,
  hp$summary$cs_difference[1] == -1L, hp$summary$n_slider_more[1] == 1L,
  hp$summary$n_slider_fewer[1] == 2L, hp$summary$n_equal[1] == 3L,
  hp$summary$n_both_zero[1] == 1L,
  sum(as.matrix(hp$count_table[-1])) == 6L,
  file.exists(file.path(s$plot_dir, "agreement_high_purity_cs_counts.png")),
  file.exists(file.path(s$output_dir, "agreement_high_purity_cs_count_table.csv")))
stopifnot(identical(plots$P_counts$labels$title, "CS counts with purity > 0.5"),
  is.null(plots$P_counts_reported),
  !file.exists(file.path(s$plot_dir, "agreement_reported_cs_counts.png")),
  plots$likelihood$summary$n_plotted == 4L,
  all(plots$likelihood$data$likelihood_difference == 16),
  sum(plots$likelihood$bins$n_gene_tissues) == 4L,
  file.exists(file.path(s$plot_dir, "agreement_likelihood_both_high_purity_cs.png")))
# Exactly 0.5 and unknown purity do not pass the requested strict cutoff.
purity_fixture <- complete
jj <- which(purity_fixture$cs$gene == "C_THREE_ONE" & purity_fixture$cs$model == "additive")
purity_fixture$cs$purity[jj] <- c(.5, .49, NA_real_)
purity_leads <- sem_all_cs_tss(s, purity_fixture, plots$regions, .5)
stopifnot(!any(purity_leads$included[purity_leads$gene == "C_THREE_ONE" & purity_leads$model == "additive"]),
  sum(purity_leads$included & purity_leads$model == "additive") == 4L)
hp_filtered <- sem_high_purity_cs_counts(plots$regions, purity_fixture$cs, .5)
sq_filtered <- sem_agreement_cs_size_quantiles(plots$regions, purity_fixture$cs)$quantiles
stopifnot(identical(sq_filtered$n_cs[sq_filtered$tissue == "All tissues"], c(4L, 6L)))
missing_size <- complete$cs; missing_size$n_snps[1] <- NA_real_
sq_missing <- sem_agreement_cs_size_quantiles(plots$regions, missing_size)$quantiles
stopifnot(sq_missing$n_size_excluded[sq_missing$tissue == "All tissues" & sq_missing$model == "additive"] == 1L)
sq_empty <- sem_agreement_cs_size_quantiles(plots$regions, complete$cs, 1)$quantiles
stopifnot(all(sq_empty$n_cs == 0L), all(is.na(sq_empty$q50)),
  inherits(try(sem_agreement_cs_size_quantiles(plots$regions, complete$cs, probs = c(-.1, 1)), silent = TRUE), "try-error"))
stopifnot(hp_filtered$summary$n_cs_additive[1] == 4L, hp_filtered$summary$n_cs_slider[1] == 6L,
  hp_filtered$summary$slider_percent_change[1] == 50,
  hp_filtered$summary$n_at_or_below_threshold_additive[1] == 2L,
  hp_filtered$summary$n_missing_purity_additive[1] == 1L,
  hp_filtered$regions$n_cs_additive[hp_filtered$regions$gene == "C_THREE_ONE"] == 0L,
  hp_filtered$regions$n_cs_slider[hp_filtered$regions$gene == "C_THREE_ONE"] == 1L)
hp_zero <- sem_high_purity_cs_counts(plots$regions, complete$cs, 1)
stopifnot(hp_zero$summary$n_both_zero[1] == 6L, hp_zero$count_table$additive_0_cs == 6L,
  is.na(hp_zero$summary$slider_percent_change[1]))
# Missing CS rows must not silently turn a fit into a zero-CS fit.
stopifnot(inherits(try(sem_high_purity_cs_counts(plots$regions, complete$cs[-1, ]), silent = TRUE), "try-error"))
# The default filename and CSV now use purity-filtered counts; the explicit
# reported view remains available separately. Low-purity regions move to zero.
filtered_plots <- sem_explore_agreement(s, purity_fixture, plot_reported_cs_counts = TRUE)
saved_counts <- read.csv(file.path(s$output_dir, "agreement_cs_count_distribution.csv"))
saved_reported <- read.csv(file.path(s$output_dir, "agreement_reported_cs_count_distribution.csv"))
stopifnot(sum(saved_counts$n_cs_additive * saved_counts$n_gene_tissues) == 4L,
  sum(saved_reported$n_cs_additive * saved_reported$n_gene_tissues) == 7L,
  filtered_plots$P_counts$labels$title == "CS counts with purity > 0.5",
  grepl("Unfiltered", filtered_plots$P_counts_reported$labels$title),
  filtered_plots$likelihood$summary$n_plotted == 3L,
  !"C_THREE_ONE" %in% filtered_plots$likelihood$data$gene)
# Retain negative/zero scores, exclude unavailable metrics and unsupported
# sample comparisons, and do not change counts or summaries when zooming.
metric_regions <- plots$regions
metric_regions$likelihood_difference[match(c("D_ONE_THREE", "E_CHANGED_PLUS", "F_CHANGED_MINUS"), metric_regions$gene)] <- c(-4, 0, 9)
lh <- sem_agreement_likelihood_histogram(metric_regions, hp_filtered$regions, bins = 10L, xlim = c(-1, 1))
stopifnot(identical(lh$data$likelihood_difference, c(-4, 0, 9)),
  lh$summary$n_plotted == 3L, lh$summary$n_positive == 1L, lh$summary$n_negative == 1L,
  lh$summary$n_zero == 1L, lh$summary$n_outside_view == 2L, sum(lh$bins$n_gene_tissues) == 3L)
metric_regions$likelihood_difference[metric_regions$gene == "F_CHANGED_MINUS"] <- NA_real_
metric_regions$sample_check[metric_regions$gene == "D_ONE_THREE"] <- "unavailable"
lh_missing <- sem_agreement_likelihood_histogram(metric_regions, hp_filtered$regions)
stopifnot(lh_missing$summary$n_plotted == 1L, lh_missing$summary$n_excluded_samples == 1L,
  lh_missing$summary$n_excluded_missing_metric == 1L,
  lh_missing$data$gene == "E_CHANGED_PLUS",
  inherits(try(sem_agreement_likelihood_histogram(metric_regions, hp_filtered$regions, bins = 0), silent = TRUE), "try-error"))
# The all-CS path checks chromosomes and cannot silently substitute a new TSS.
bad_tss <- complete
bad_tss$cs$lead_snp[bad_tss$cs$gene == "B_LOST"] <- "chr2_100_A_G_b38_G"
bad_leads <- sem_all_cs_tss(s, bad_tss, plots$regions)
stopifnot(bad_leads$tss_status[bad_leads$gene == "B_LOST"] == "chromosome_mismatch",
  identical(sem_high_purity_cs_counts(plots$regions, bad_tss$cs), hp))
moved <- plots$regions; moved$tss[moved$gene == "B_LOST"] <- 150
bad_leads <- sem_all_cs_tss(s, complete, moved)
stopifnot(bad_leads$tss_status[bad_leads$gene == "B_LOST"] == "annotation_mismatch")
# A copied standalone summary can use its recorded annotation configuration.
standalone <- s; standalone$output_dir <- file.path(test_dir, "without_checkpoints")
stopifnot(identical(sem_all_cs_tss(standalone, complete, plots$regions), plots$all_cs_tss),
  !any(sem_all_cs_tss(s, complete, plots$regions, 1)$included))
# Shared, zero-centred bins; a narrower viewing window must not renormalize.
bins <- sem_tss_proportion_bins(list(`SuSiE 1.0` = c(-1000, -12.5, 0, 12.5, 1000),
  `SuSiE slider` = c(-25, 0, 25, NA_real_)), 25, c(-100, 100))
ba <- bins[bins$model == "SuSiE 1.0", ]; bs <- bins[bins$model == "SuSiE slider", ]
stopifnot(identical(ba$distance_kb, bs$distance_kb), ba$n_leads[ba$distance_kb == 0] == 2L,
  ba$n_leads[ba$distance_kb == 25] == 1L, all(ba$denominator == 5L), all(bs$denominator == 3L),
  all(ba$n_outside_view == 2L), abs(sum(ba$proportion) - 1) < 1e-12,
  abs(sum(ba$proportion[abs(ba$distance_kb) <= 100]) - .6) < 1e-12)
stopifnot(inherits(try(sem_tss_proportion_bins(list(A = 1), 0), silent = TRUE), "try-error"))
stopifnot(nrow(sem_load_summary(s, "agreement_summary")$matches) == nrow(complete$matches))
# A greedy strongest-overlap choice loses a valid match in this example.
weights <- matrix(c(4, 3.2, 3.1, 0), 2, byrow = TRUE)
assignment <- sem_maximum_assignment(weights)
stopifnot(nrow(assignment) == 2, abs(sum(weights[assignment]) - 6.3) < 1e-12)
# Check the rectangular Hungarian solver against exhaustive enumeration.
exhaustive <- function(w) {
  rec <- function(i, unused) if (i > nrow(w)) 0 else max(c(rec(i + 1, unused),
    vapply(unused, function(j) w[i, j] + rec(i + 1, setdiff(unused, j)), numeric(1))))
  rec(1L, seq_len(ncol(w)))
}
set.seed(99)
for (nr in 1:4) for (nc in 1:4) for (replicate in 1:4) {
  w <- matrix(sample(0:8, nr * nc, replace = TRUE), nr, nc)
  got <- sem_maximum_assignment(w)
  stopifnot(sum(w[got]) == exhaustive(w), !anyDuplicated(got[, 1]), !anyDuplicated(got[, 2]))
}
bad <- models$A_ZERO$a$susie_add; bad$KL <- c(5, NA_real_)
stopifnot(is.na(sem_likelihood_metric(bad)))
bad$KL <- 5; bad$elbo <- c(-100, NA_real_)
stopifnot(is.na(sem_likelihood_metric(bad)))
z <- sem_get_model_comparison(s, "E_CHANGED_PLUS")
cache <- list(input_signature = list(input = z$signature$slider, baseline = z$signature$additive))
stopifnot(sem_case_model_metric(cache, z, "Tissue")$value == 16)
cache$input_signature <- NULL
stopifnot(is.na(sem_case_model_metric(cache, z, "Tissue")$value))
# A valid compact cache must avoid loading either original RDS again.
original_reader <- sem_read_gene
sem_read_gene <- function(...) stop("should reuse cache")
stopifnot(identical(sem_get_model_comparison(s, "E_CHANGED_PLUS"), z))
sem_read_gene <- original_reader
# Stable IDs take precedence over renamed gene symbols; ambiguity and
# chromosome mismatch must give missing distances, not a guessed TSS.
ann <- s$agreement_annotations[1, ]; ann$ensembl <- "ENSG00001"; ann$gene_name <- "NEW_NAME"
si <- s; si$gene_index <- data.frame(gene = "OLD_NAME", expression_id = "ENSG00001.2")
stopifnot(sem_agreement_tss("OLD_NAME", si, ann)$tss == 100)
ann2 <- ann; ann2$start <- 120
stopifnot(sem_agreement_tss("OLD_NAME", si, rbind(ann, ann2))$status == "ambiguous_annotation",
  sem_tss_distance("chr2_100_A_G", sem_agreement_tss("OLD_NAME", si, ann))$status == "chromosome_mismatch")
# Actual entry scripts can be sourced on an existing partial/complete summary.
fixture <- file.path(test_dir, "project"); dir.create(file.path(fixture, "script/analysis_slider_em"), recursive = TRUE)
invisible(file.copy(list.files(here, pattern = "[.]R$", full.names = TRUE), file.path(fixture, "script/analysis_slider_em")))
sc <- s0; sc$project_dir <- fixture
dump <- capture.output(dput(sc)); writeLines(c("slider_settings <-", dump), file.path(fixture, "script/analysis_slider_em/settings.R"))
old_env <- Sys.getenv("SUSIE_MIX_PROJECT_DIR", unset = NA_character_); Sys.setenv(SUSIE_MIX_PROJECT_DIR = fixture)
source(file.path(fixture, "script/analysis_slider_em/08_explore_agreement.R"), local = new.env(parent = globalenv()))
if (is.na(old_env)) Sys.unsetenv("SUSIE_MIX_PROJECT_DIR") else Sys.setenv(SUSIE_MIX_PROJECT_DIR = old_env)
invisible(file.copy(file.path(s$plot_dir, "agreement_changed_lead_tss_proportion.png"), file.path(root, "tmp/slider_agreement_tss_test_preview.png"), overwrite = TRUE))
invisible(file.copy(file.path(s$plot_dir, "agreement_high_purity_cs_counts.png"), file.path(root, "tmp/slider_agreement_cs_counts_test_preview.png"), overwrite = TRUE))
invisible(file.copy(file.path(s$plot_dir, "agreement_likelihood_both_high_purity_cs.png"), file.path(root, "tmp/slider_agreement_likelihood_test_preview.png"), overwrite = TRUE))
dev.off(); unlink(test_dir, recursive = TRUE)
cat("Agreement checks passed: zero-CS denominators, missing fits, mismatched samples, partial/resume, exact matching, TSS, plots and entry script.\n")
