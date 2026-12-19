#!/usr/bin/env Rscript
# From the susie_mix root with susieRSlidePrior 0.3.0 installed:
#   Rscript --vanilla script/sim/run_slider_maf.R 4
# Or in R:
#   source("script/sim/run_slider_maf.R")
#   tab <- run_slider_maf(workers = 4)
#   tab$pooled
# Optional positional arguments are workers, replicates per MAF, output directory.
# A quick check with 1 replicate uses its own output directory by default.
if (!file.exists("script/sim/slider_maf.R"))
  stop("Run from the susie_mix project root.")
source("script/sim/slider_maf.R")
source("script/sim/slider_maf_summary.R")

# Pool counts over MAF before dividing. The arms use their own selected calls.
# Additive controls have no true delta sign but their estimated signs can agree.
pool_maf_calls <- function(rates) {
  x <- rates[rates$truth_group %in% c("nonadditive", "additive"), ]
  counts <- c("estimable", "calls", "same_sign", "both_correct")
  keys <- c("truth_group", "cutoff", "prior", "arm")
  a <- aggregate(x[counts], by = x[keys], FUN = sum)
  pct <- function(n, d) ifelse(d > 0, 100 * n / d, NA_real_)
  a$pct_called <- pct(a$calls, a$estimable)
  a$pct_same <- pct(a$same_sign, a$calls)
  a$pct_both_correct <- pct(a$both_correct, a$calls)
  a <- a[order(a$truth_group == "additive", a$cutoff, a$prior, a$arm == "gtex"), ]
  rownames(a) <- NULL
  a
}

run_slider_maf <- function(workers = 1L, reps = 100L, out = NULL,
                           resume = TRUE, plots = FALSE) {
  positive_integer <- function(x)
    length(x) == 1L && is.finite(x) && x > 0 && x <= .Machine$integer.max && x == floor(x)
  if (!positive_integer(workers) || !positive_integer(reps))
    stop("Use positive integers for workers and replicates per MAF.")
  if (is.null(out))
    out <- if (reps == 100L) "output/slider_maf" else paste0("output/slider_maf_reps_", reps)
  message("Simulating or resuming ", reps, if (reps == 1) " draw" else " draws", " per MAF in ", out)
  slider_maf(workers = as.integer(workers), reps = as.integer(reps), out = out, resume = resume)
  tab <- maf_sim_summary(out, cutoffs = c(.05, .10), plots = plots)
  tab$pooled <- pool_maf_calls(tab$rates)
  write.csv(tab$pooled, file.path(out, "pooled.csv"), row.names = FALSE)
  message("Pooled calls at each slider lfsr threshold. Full tables in ", normalizePath(out))
  print(tab$pooled, digits = 5, row.names = FALSE, width = 140)
  invisible(tab)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 3L)
    stop("Usage: Rscript --vanilla script/sim/run_slider_maf.R [workers] [reps] [out]")
  run_slider_maf(workers = if (length(args)) as.numeric(args[1]) else 1L,
                 reps = if (length(args) >= 2L) as.numeric(args[2]) else 100L,
                 out = if (length(args) >= 3L) args[3] else NULL)
}
