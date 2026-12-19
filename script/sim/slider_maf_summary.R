# Summarize paired trials from script/sim/slider_maf.R. No refits.
# Rscript --vanilla script/sim/slider_maf_summary.R
# Reported power refers to the fixed simulated effect grid.
maf_sim_summary <- function(out = "output/slider_maf", cutoffs = c(.05, .10), plots = TRUE) {
  audit <- read.csv(file.path(out, "eligibility.csv"))
  x <- readRDS(file.path(out, "trials.rds"))
  stopifnot(NROW(x) > 0, !anyDuplicated(audit[c("rep","maf")]),
            !anyDuplicated(x[c("rep","maf","arm","prior","truth","beta")]),
            all(cutoffs > 0 & cutoffs < .5), !anyDuplicated(cutoffs))
  key <- function(d) paste(d$maf,d$rep)
  j <- match(key(x), key(audit))
  stopifnot(!anyNA(j), all(audit$eligible[j]), all(x$n0 == audit$n0[j]),
            all(x$n1 == audit$n1[j]), all(x$n2 == audit$n2[j]),
            all(x$beta != 0), all(is.finite(x$truth)), all(is.finite(x$V)))
  n_beta <- length(unique(x$beta))
  n_delta <- length(unique(x$truth[x$truth != 0]))
  stopifnot(all(tabulate(j, nbins = nrow(audit)) ==
                  audit$eligible * n_beta * (n_delta + 1L) * 4L))
  bind <- function(parts) {
    z <- do.call(rbind, unname(parts))
    rownames(z) <- NULL
    z
  }
  pct <- function(n, d) if (d > 0) 100*n/d else NA_real_
  # Use independent draws, not the many paired effects within each draw,
  # for the Monte Carlo uncertainty of a ratio of two counts.
  mcse <- function(num, den) {
    if (sum(den) == 0 || sum(den > 0) < 2L) return(NA_real_)
    r <- sum(num)/sum(den)
    if (r == 0 || r == 1) return(NA_real_)
    100 * sd(num - r * den) / (sqrt(length(den))*mean(den))
  }
  groups <- split(audit, audit$maf)
  eligibility <- bind(lapply(groups, function(a) {
    n <- unique(a$n0 + a$n1 + a$n2)
    stopifnot(length(n) == 1L)
    p <- a$maf[1]
    data.frame(maf = p, draws = nrow(a), global_pass = sum(a$global_pass),
               eligible = sum(a$eligible), pct_eligible = 100*mean(a$eligible),
               expected_n2 = n * p^2, median_n2 = median(a$n2),
               # Simple HWE benchmark before cohort QC and allele orientation.
               pct_n2_ge5_hwe = 100*pbinom(4L,n,p^2,lower.tail = FALSE))
  }))
  rates <- function(a, z, cut, truth_group, per_draw) {
    known <- truth_group != "additive"
    ok <- with(z, cs & V > 0 & is.finite(lfsr) & lfsr < cut)
    y <- z[ok, ]
    stopifnot(nrow(z) == per_draw*sum(a$eligible), all(is.finite(y$bhat)), all(is.finite(y$dhat)))
    n <- nrow(y)
    negative <- y$dhat < 0
    same <- y$bhat*y$dhat > 0
    beta_ok <- y$beta*y$bhat > 0
    both_ok <- beta_ok & y$truth*y$dhat > 0
    idx <- match(y$rep,a$rep)
    counts <- tabulate(idx,nbins = nrow(a))
    data.frame(truth_group, per_draw, attempted = nrow(a)*per_draw, estimable = nrow(z), calls = n,
      pct_all = pct(n, nrow(a)*per_draw), pct_eligible = pct(n, nrow(z)),
      mcse_eligible = mcse(counts, a$eligible*per_draw),
      negative = sum(negative), pct_negative = pct(sum(negative), n),
      mcse_negative = mcse(tabulate(idx[negative], nbins = nrow(a)), counts),
      pct_same = pct(sum(same), n), pct_beta_correct = pct(sum(beta_ok), n),
      pct_delta_correct = if (known) pct(sum(y$truth*y$dhat > 0), n) else NA_real_,
      both_correct = if (known) sum(both_ok) else NA_integer_,
      pct_both_correct = if (known) pct(sum(both_ok), n) else NA_real_,
      mean_delta = if (n) mean(y$dhat) else NA_real_, median_abs_delta = median(abs(y$dhat)),
      same_sign = sum(same),
      mean_abs_true_beta_all = if (nrow(z)) mean(abs(z$beta)) else NA_real_,
      mean_abs_true_beta_called = if (n) mean(abs(y$beta)) else NA_real_)
  }
  design <- expand.grid(maf = eligibility$maf, prior = c("npmle","unimodal"),
                        arm = c("raw","gtex"), cutoff = cutoffs, stringsAsFactors = FALSE)
  parts <- split(x, paste(x$maf,x$arm,x$prior))
  tables <- lapply(seq_len(nrow(design)), function(i) {
    d <- design[i, ]
    a <- groups[[as.character(d$maf)]]
    z <- parts[[paste(d$maf,d$arm,d$prior)]]
    if (is.null(z)) z <- x[FALSE, ]
    b <- z[z$truth != 0, ]
    sign_pairs <- b$truth*b$beta > 0
    rate <- function(u, label, k) cbind(d, rates(a,u,d$cutoff,label,k))
    all <- n_beta*n_delta
    rbind(rate(b, "nonadditive", all),
          rate(z[z$truth == 0, ], "additive", n_beta),
          rate(b[b$truth < 0, ], "delta_negative", all/2),
          rate(b[b$truth > 0, ], "delta_positive", all/2),
          rate(b[sign_pairs, ], "same_signs", all/2),
          rate(b[!sign_pairs, ], "opposite_signs", all/2))
  })
  ans <- list(eligibility_by_maf = eligibility, rates = bind(tables))
  # Keep the full grid for comparing equal absolute effect sizes.
  ans$by_effect <- bind(lapply(cutoffs, function(cut) {
    d <- transform(x, called = as.integer(cs & V > 0 & is.finite(lfsr) & lfsr < cut),
                   negative = as.integer(cs & V > 0 & is.finite(lfsr) & lfsr < cut & dhat < 0),
                   estimable = 1L)
    z <- aggregate(cbind(estimable,called,negative) ~ prior+arm+maf+truth+beta, d, sum)
    transform(z, cutoff = cut, pct_called = 100*called/estimable)
  }))
  for (nm in names(ans)) write.csv(ans[[nm]], file.path(out,paste0(nm,".csv")), row.names = FALSE)
  if (plots) {
    source("script/figure_manuscript/13_slider_maf.R", local = TRUE)
    plot_maf_sim(ans, cutoffs, out)
  }
  invisible(ans)
}

if (sys.nframe() == 0L) {
  result <- maf_sim_summary()
  print(result$eligibility_by_maf, row.names = FALSE, digits = 3)
  print(subset(result$rates, truth_group == "nonadditive" & arm == "gtex" & cutoff == .05,
      select = c(prior,maf,estimable,calls,pct_all,pct_eligible,pct_negative,pct_same,pct_both_correct)),
      row.names = FALSE, digits = 4)
}
