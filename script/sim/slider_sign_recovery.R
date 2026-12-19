#!/usr/bin/env Rscript
# From susie_mix, run Rscript --vanilla script/sim/slider_sign_recovery.R
# or source this file and call slider_sign_recovery()$overall.
# Reuse the paired single-SNP fits. Generate them if they are missing.
slider_sign_recovery <- function(out = "output/single_snp_partial",
                                 trials = NULL, cutoffs = c(.05, .10)) {
  if (is.null(trials)) {
    path <- file.path(out, "trials.csv")
    if (!file.exists(path)) {
      source("script/sim/run_single_snp_partial.R", local = TRUE)
      run_single_snp_partial(out = out, render = FALSE)
    }
    trials <- read.csv(path)
  }

  # Both true signs must exist. Keep the additive controls out of accuracy.
  x <- subset(trials, is.finite(beta) & beta != 0 & is.finite(truth) & truth != 0)
  stopifnot(nrow(x) > 0, length(cutoffs) > 0, all(cutoffs > 0 & cutoffs < .5),
            !anyDuplicated(cutoffs), !anyNA(x[c("prior", "arm", "cs")]))
  x$true_beta_sign <- sign(x$beta)
  x$true_delta_sign <- sign(x$truth)
  x$abs_delta <- abs(x$truth)
  x$true_pair <- ifelse(x$true_beta_sign == x$true_delta_sign, "same", "opposite")
  x$beta_right <- sign(x$bhat) == x$true_beta_sign
  x$delta_right <- sign(x$dhat) == x$true_delta_sign
  # Recompute calls in each arm. The saved 'call' flag uses only 0.05.
  x$eligible <- with(x, cs & is.finite(V) & V > 0 & is.finite(lfsr))
  selected <- x$eligible & x$lfsr < max(cutoffs)
  stopifnot(all(is.finite(x$bhat[selected])), all(is.finite(x$dhat[selected])))

  summarize <- function(extra = NULL) {
    fields <- c("prior", "arm", extra)
    parts <- split(x, x[fields], drop = TRUE)
    tab <- do.call(rbind, lapply(parts, function(d) {
      do.call(rbind, lapply(cutoffs, function(cut) {
        keep <- d$eligible & d$lfsr < cut
        b <- d$beta_right[keep]
        s <- d$delta_right[keep]
        data.frame(d[1, fields, drop = FALSE], cutoff = cut, simulated = nrow(d),
                   called = sum(keep), beta_correct = sum(b), delta_correct = sum(s),
                   both_correct = sum(b & s))
      }))
    }))
    tab$called_pct <- 100 * tab$called / tab$simulated
    for (what in c("beta", "delta", "both")) {
      n <- tab[[paste0(what, "_correct")]]
      tab[[paste0(what, "_pct")]] <- ifelse(tab$called > 0, 100 * n / tab$called, NA_real_)
    }
    tab <- tab[order(tab$cutoff, tab$prior, tab$arm != "raw"), ]
    rownames(tab) <- NULL
    tab
  }
  result <- list(overall = summarize(),
                 by_sign = summarize(c("true_beta_sign", "true_delta_sign")),
                 by_delta = summarize(c("abs_delta", "true_pair")))
  if (!is.null(out)) {
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    for (nm in names(result))
      write.csv(result[[nm]], file.path(out, paste0("sign_recovery_", nm, ".csv")),
                row.names = FALSE)
  }
  invisible(result)
}

if (sys.nframe() == 0L) print(slider_sign_recovery()$overall, row.names = FALSE)
