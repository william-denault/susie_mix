# Synthetic bookkeeping test from the project root. Real scan normalization,
# summary helpers and deterministic mock fits, no GTEx files or packages.
local({
  source("slider_fit_npmle_unimod/runtime/scan/scan_core.R", local = TRUE)
  source("script/analysis_slider_npmle_unimod/slider_em_utils.R", local = TRUE)
  source("script/analysis/case_studies/primary_refit/subsample.R", local = TRUE)
  set.seed(70)
  ids <- sprintf("synthetic-%03d", seq_len(180))
  X <- matrix(rbinom(180 * 5, 2, .36), nrow = 180,
              dimnames = list(ids, c(unname(sub_tags), "marker")))
  X[, 4] <- 0
  X[1:5, 4] <- 1
  cov <- data.frame(SUBJID = ids, SMTS = "Thyroid", total_read_count = runif(180, 10, 20),
                    SEX = rep(1:2, 90), count = rpois(180, 10))
  g <- list(X = X, cov = cov, gene = "CYP4F11", ia_pheno = ia_pheno)
  settings <- list(seed = 1L, min_n_rec = 5L, min_samples = 50L)
  z <- list(gene = g$gene, complete = TRUE, method = "npmle", settings = settings,
            tissues = list(Thyroid = list(n = nrow(X))))
  check_slider <- function(v, d) {
    stopifnot(identical(X, d$X), v$n == nrow(X))
    list(delta_prior = c(.1, .8, .1))
  }
  hold <- new.env()
  fit_additive <- function(d) {
    hold$d <- d
    a <- diag(ncol(d$X))[1:3, , drop = FALSE]
    colnames(a) <- colnames(d$X)
    list(alpha = a, pip = colSums(a), V = rep(1, 3),
         sets = list(cs = list(1L, 2L, 3L), cs_index = 1:3,
                     purity = data.frame(min.abs.corr = c(1, .5, .4))))
  }
  em_fit <- function(X, y, prior, s, warm) {
    stopifnot(identical(X, hold$d$X), identical(y, hold$d$y), identical(s, settings),
              is.null(warm), identical(prior, c(.1, .8, .1)))
    f <- fit_additive(hold$d)
    f$sets <- list(cs = list(1L, 2L), cs_index = 1:2,
                   purity = data.frame(min.abs.corr = c(1, 1)))
    f$delta_forced <- seq_len(ncol(X)) == 2L
    f$delta_grid <- -1:1
    f$alpha_delta <- array(0, c(dim(f$alpha), 3L))
    f$alpha_delta[, , 2] <- f$alpha
    f$genotype_counts <- sapply(0:2, function(k) colSums(X == k))
    colnames(f$genotype_counts) <- as.character(0:2)
    f
  }
  shared <- list(impl = list(em_fit = em_fit, spe_prior = function(priors, tissue) priors),
                 m = list(priors = list(npmle = c(.1, .8, .1))))
  res <- sub_run(g, z, shared, 3L, c(115L, 141L, 40L))
  x <- res$subsample_draws
  y <- res$subsample_summary
  again <- sub_run(g, z, shared, 3L)$subsample_draws
  a <- x[x$n == 115, ]
  b <- x[x$n == 141, ]
  rownames(a) <- NULL
  stopifnot(nrow(x) == 72L, nrow(y) == 12L, identical(a, again),
            all(a$n0 <= b$n0 & a$n1 <= b$n1 & a$n2 <= b$n2),
            all(x$n0 + x$n1 + x$n2 == x$n), all(y$planned == y$failed_qc + y$paired),
            all(y$failed_qc[y$n == 40] == 3L), all(y$shared_pair_npmle_only[y$n != 40] == 3L),
            all(y$forced[y$tag == "secondary"] == y$paired[y$tag == "secondary"]),
            all(y$npmle_low_only[y$tag == "partner"] == y$paired[y$tag == "partner"]),
            all(y$additive_low_only[y$tag == "secondary"] == y$paired[y$tag == "secondary"]),
            any(!a$tag_retained), !any(grepl("synthetic-", unlist(x))))
  d <- sub_design(g, settings)
  f <- fit_additive(d)
  row <- data.frame(tag = names(sub_tags), snp = unname(sub_tags), tag_retained = TRUE)
  f$sets <- list(cs = list(1:2), cs_index = 1L, purity = data.frame(min.abs.corr = .8))
  merged <- sub_score(row, d, f, "additive")
  f$sets <- NULL
  empty <- sub_score(row, d, f, "additive")
  stopifnot(all(merged$high[1:2]), !any(merged$primary_and_shared),
            !any(empty$high), !any(empty$any_cs), !any(empty$primary_and_shared))
  message("Passed nested reprocessing, paired outcomes, purity, forced status, SNP and draw QC.")
})
