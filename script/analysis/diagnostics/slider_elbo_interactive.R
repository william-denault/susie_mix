# Paste into the RCC R console at the susie_mix root after loading
# slider_stability.R. The original interactive definitions also work.
# Everything runs serially. Repeating the block reuses completed genes.
if (!exists("process_gene", mode = "function")) {
  source("script/analysis/slider_stability.R")
}

out <- "output/slider_stability/elbo_interactive"
elbo_summary <- local({
  cutoff <- 1e-3
  batches <- 20L
  prepare(out, "elbo", batches, "interactive-v1")
  for (i in seq_len(batches)) {
    message("ELBO batch ", i, " of ", batches)
    try(suppressMessages(worker(out, i)))
  }
  # Writes per-fit details and the ten signed increments. Stops on any
  # missing or invalid fits after writing issues.csv.
  report(out)
  z <- read.csv(file.path(out, "fits.csv"))
  stopifnot(all(z$diagnostic == "elbo_only"), all(z$n_cs > 0),
            all(!z$converged), all(is.finite(z$last_elbo_delta)),
            all(is.finite(z$max_abs_elbo_step)))

  groups <- split(z, z[c("method", "fit_max_iter", "fit_tol")], drop = TRUE)
  ans <- bind(lapply(groups, function(d) {
    x <- d$last_elbo_delta
    small <- abs(x) < cutoff
    data.frame(
      method = d$method[1], cap = d$fit_max_iter[1], tol = d$fit_tol[1],
      n = nrow(d), cutoff = cutoff,
      median_abs = median(abs(x)),
      p95_abs = quantile(abs(x), 0.95, names = FALSE),
      n_negative = sum(x < 0),
      n_small = sum(small),
      pct_small = round(100 * mean(small), 2),
      pct_small_nonnegative = round(100 * mean(small & x >= 0), 2),
      pct_all10_small = round(100 * mean(d$max_abs_elbo_step < cutoff), 2)
    )
  }))
  csv(ans, out, "elbo_threshold")
  ans
})
print(elbo_summary, row.names = FALSE)
