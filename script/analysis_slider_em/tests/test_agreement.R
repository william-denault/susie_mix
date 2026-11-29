# Run from project root with Rscript --vanilla.
root <- normalizePath(getwd(), winslash = "/")
here <- file.path(root, "script/analysis_slider_em")
for (f in c("settings.R", "slider_em_utils.R", "checkpoint_utils.R", "summary_functions.R",
            "model_comparison_functions.R", "agreement_functions.R", "plot_functions.R", "agreement_plot_functions.R")) source(file.path(here, f))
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
stopifnot(sum(partial_plots$count_distribution$n_gene_tissues) == 2)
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
invisible(file.copy(file.path(s$plot_dir, "agreement_changed_lead_tss_density.png"), file.path(root, "tmp/slider_agreement_tss_test_preview.png"), overwrite = TRUE))
dev.off(); unlink(test_dir, recursive = TRUE)
cat("Agreement checks passed: zero-CS denominators, missing fits, mismatched samples, partial/resume, exact matching, TSS, plots and entry script.\n")
