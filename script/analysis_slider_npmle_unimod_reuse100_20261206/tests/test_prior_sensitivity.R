# Synthetic integration tests. No RCC production fits are available locally.
.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6", "C:/Users/willi/AppData/Local/R/win-library/4.5", .libPaths()))
project <- normalizePath(getwd(), winslash = "/")
here <- file.path(project, "script/analysis_slider_npmle_unimod_reuse100_20261206")
source(file.path(here, "slider_em_utils.R"))
source(file.path(here, "prior_sensitivity_functions.R"))
invisible(parse(file.path(here, "run_analysis.R")))
fixture <- tempfile("prior_sensitivity_", tmpdir = file.path(project, "tmp"))
dir.create(fixture, recursive = TRUE)
dir.create(file.path(fixture, "a/inputs"), recursive = TRUE)
dir.create(file.path(fixture, "a/iteration_001/results"), recursive = TRUE)
dir.create(file.path(fixture, "b/iteration_025/results"), recursive = TRUE)
grid <- seq(-1, 1, length.out = 17)
ids <- paste0("chr1_", c(100, 200, 300), "_A_G_b38")
prior_a <- .8 * dnorm(grid, sd = .2) / sum(dnorm(grid, sd = .2)) + .2/17
prior_b <- rep(0, 17); prior_b[c(8, 9, 10)] <- c(.1, .6, .3)
make <- function(prior, lead = 1L, ncs = 1L, order = 1:3, converged = TRUE) {
  alpha <- matrix(c(.8, .15, .05), 1L)
  if (lead == 2L) alpha <- matrix(c(.15, .8, .05), 1L)
  alpha <- alpha[, order, drop = FALSE]; colnames(alpha) <- ids[order]
  joint <- array(0, c(1L, 3L, 17L))
  post <- rep(0, 17); post[c(8, 9, 10)] <- c(.2, .3, .5)
  for (j in 1:3) joint[1, j, ] <- alpha[1, j] * post
  members <- if (ncs) list(L1 = as.integer(match(c(lead, 3), order))) else list()
  f <- list(alpha = alpha, alpha_delta = joint, delta_grid = grid, delta_prior = prior,
    pip = as.numeric(alpha), converged = converged, sigma2 = 1, V = 1, elbo = -12,
    sets = list(cs = members, cs_index = if (ncs) 1L else integer(),
      purity = if (ncs) data.frame(min.abs.corr = .9, row.names = "L1") else NULL))
  list(fit_slide_prior = f, snps = colnames(alpha), sample_ids = paste0("s", 1:5),
    n = 5L, n_ind = 5L, status = if (converged) "ok" else "iteration_cap")
}
genes <- c("MATCH", "SHIFT", "ZERO", "SAMPLES", "INVALID", "ONLY_A", "NO_TISSUE", "CAPPED")
write.csv(data.frame(index = seq_along(genes), gene = genes), file.path(fixture, "a/inputs/genes.csv"), row.names = FALSE)
for (i in seq_along(genes)) {
  g <- genes[i]
  a <- make(prior_a, ncs = if (g == "ZERO") 0L else 1L, converged = g != "CAPPED")
  b <- make(prior_b, lead = if (g == "SHIFT") 2L else 1L, ncs = if (g == "ZERO") 0L else 1L, order = 3:1)
  if (g == "SAMPLES") b$sample_ids[5] <- "other"
  if (g == "INVALID") b$fit_slide_prior$delta_prior <- NULL
  cp <- list(complete = TRUE, iteration = 1L, index = i, gene = g, stage = i, batch = i,
    prior_md5 = "synthetic", tissues = list(Brain = a))
  saveRDS(cp, file.path(fixture, "a/iteration_001/results", sprintf("gene_%06d.rds", i)))
  if (g != "ONLY_A") {
    z <- if (g == "NO_TISSUE") list(Liver = b) else list(Brain = b)
    attr(z, "em_iteration") <- 25L; attr(z, "online_stage") <- 1000L + i; attr(z, "online_batch") <- 40L + i
    saveRDS(z, file.path(fixture, "b/iteration_025/results", paste0(g, ".rds")))
  }
}
write.csv(data.frame(tissue = "Brain", as.list(setNames(prior_a, sprintf("w_%02d", 1:17)))), file.path(fixture, "a/initial_priors.csv"), row.names = FALSE)
saveRDS(list(weights = data.frame(tissue = "Brain", model = "Smooth", delta = grid,
  fitted_mass = dnorm(grid, sd = .2)/sum(dnorm(grid, sd = .2)))), file.path(fixture, "a/inputs/source_comparison.rds"))
s <- list(project_dir = project, root_a = file.path(fixture, "a"), root_b = file.path(fixture, "b"),
  iteration_a = 1L, iteration_b = 25L, label_a = "Smooth-start: 001", label_b = "Minibatch: 025",
  output_dir = file.path(fixture, "comparison"), tissues = NULL, cs_purity_min = NULL,
  converged_only = FALSE, pip_threshold = .5, top_snps_per_pair = 3L, plot_zero_tol = 1e-6,
  resume = TRUE, publish_every_genes = 3L, display_plots = FALSE,lfsr_threshold=.05,extraction_cache=file.path(fixture,"compact"))
inputs <- list.files(fixture, pattern = "\\.(rds|csv)$", recursive = TRUE, full.names = TRUE)
before <- tools::md5sum(inputs)
result <- ps_run(s)
p <- result$tables$pairs
stopifnot(nrow(p) == 5L, sum(p$primary_comparable) == 4L,
  p$max_abs_pip_change[p$gene == "MATCH"] == 0,
  abs(p$max_abs_pip_change[p$gene == "SHIFT"] - .65) < 1e-12,
  p$one_cs_lead_distance_bp[p$gene == "SHIFT"] == 100,
  !p$primary_comparable[p$gene == "SAMPLES"],
  p$n_cs_a[p$gene == "ZERO"] == 0L, is.na(p$cs_delta_mean_a[p$gene == "ZERO"]),
  !p$converged_a[p$gene == "CAPPED"],
  all(result$tables$audit$batch_a[result$tables$audit$paired] != result$tables$audit$batch_b[result$tables$audit$paired]),
  any(grepl("invalid_fit", result$tables$audit$status_b)),
  identical(before, tools::md5sum(inputs)),
  result$metadata$analysis_complete,
  file.exists(file.path(s$output_dir, "priors_used.png")),
  file.exists(file.path(s$output_dir, "slider_posterior.pdf")))
curves <- read.csv(file.path(s$output_dir, "prior_curves.csv"))
stopifnot(max(abs(curves$mean[curves$side == "a"] - prior_a)) < 1e-12,
  max(abs(curves$mean[curves$side == "b"] - prior_b)) < 1e-12)
again <- ps_run(s)
stopifnot(again$metadata$reused_checkpoints == 7L, identical(result$tables, again$tables))
# Different purity setting invalidates cached extraction, and no-CS pairs remain.
s$cs_purity_min <- .95
high <- ps_run(s)
stopifnot(high$metadata$reused_checkpoints == 0L, all(high$tables$pairs$n_cs_a == 0L))
# Missing posterior arrays are audited without manufacturing zero posteriors.
x <- make(prior_a); x$fit_slide_prior$alpha_delta <- NULL
ex <- ps_extract(x, s)
stopifnot(ex$status == "ok", ex$delta_status == "missing_alpha_delta", all(is.na(ex$average)))
# Exchangeable components: reorder effects and CS labels; identity is via SNPs.
x <- make(prior_a); f <- x$fit_slide_prior
f$alpha <- rbind(f$alpha, f$alpha[, 3:1]); colnames(f$alpha) <- ids
f$alpha_delta <- array(0, c(2L, 3L, 17L))
for (ell in 1:2) for (j in 1:3) f$alpha_delta[ell, j, ] <- f$alpha[ell, j] * prior_a
f$pip <- 1 - apply(1 - f$alpha, 2, prod)
f$sets <- list(cs = list(L1 = 1L, L2 = 3L), cs_index = c(1L, 2L))
x$fit_slide_prior <- f; y <- x
y$fit_slide_prior$alpha <- f$alpha[2:1, , drop = FALSE]
y$fit_slide_prior$alpha_delta <- f$alpha_delta[2:1, , , drop = FALSE]
y$fit_slide_prior$sets <- list(cs = list(L1 = 3L, L2 = 1L), cs_index = c(1L, 2L))
ss <- s; ss$cs_purity_min <- NULL
exchange <- ps_pair(ps_extract(x, ss), ps_extract(y, ss), "EXCHANGE", "Brain", ss)
stopifnot(exchange$pairs$same_lead_set, exchange$pairs$max_abs_pip_change == 0,
  sum(exchange$cs_overlaps$jaccard == 1) == 2L,
  all(exchange$cs_overlaps$component_a[exchange$cs_overlaps$jaccard == 1] !=
        exchange$cs_overlaps$component_b[exchange$cs_overlaps$jaccard == 1]))
# No eligible paired fits must still publish the audit without plotting errors.
empty <- list(pairs = data.frame(), priors_used = data.frame())
stopifnot(length(ps_plots(empty, data.frame(), s, s$output_dir)$plots) == 0L)
# Bad iteration metadata cannot be silently attributed to iteration 025.
f <- file.path(fixture, "b/iteration_025/results/MATCH.rds")
z <- readRDS(f); attr(z, "em_iteration") <- 24L; saveRDS(z, f)
wrong <- ps_run(s)
stopifnot(any(grepl("iteration tag", wrong$tables$audit$status_b)), nrow(wrong$tables$pairs) == 4L)
# Restore production-like plots for visual inspection, keeping the fixture.
attr(z, "em_iteration") <- 25L; saveRDS(z, f); s$cs_purity_min <- NULL
invisible(ps_run(s))
cat("PASS: matching by gene/tissue and SNP identity, unequal batches, saved priors, CS/lead changes,\n",
    "sample mismatch, missing/invalid fits, zero CS, capped fits, checkpoint reuse/invalidation,\n",
    "wrong iteration rejection, read-only inputs, CSV/RDS and PDF/PNG plots.\nFixture: ", fixture, "\n", sep = "")

stopifnot(identical(as.character(ps_significance(c(.04,.1,.04,.05,NA),c(.1,.04,.04,.05,.01))),c("X only","Y only","Both","Neither","Unavailable")))
stopifnot(ps_lfsr(c(rep(0,8),.02,.98,rep(0,7)))==.02)
# Use the entire averaged posterior for the gene-level lfsr, never min(CS-lfsr).
stopifnot(ps_lfsr(c(.49,rep(0,7),.02,rep(0,7),.49))==.51)
ca<-ps_context(s,"a");ff<-ps_inventory(ca)$file[1]
one<-ps_cached_extract(ff,ca,s)
oldreader<-sem_read_gene;sem_read_gene<-function(...)stop("Unexpected large fit reread")
two<-ps_cached_extract(ff,ca,s);stopifnot(identical(one,two));sem_read_gene<-oldreader
cat("PASS: exact lfsr boundary/colors and shared compact cache avoids raw fit rereads.\n")
