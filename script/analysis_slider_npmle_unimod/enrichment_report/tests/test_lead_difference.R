# From the project root: Rscript --vanilla script/analysis_slider_npmle_unimod/enrichment_report/tests/test_lead_difference.R
script <- "script/analysis_slider_npmle_unimod/enrichment_report/lead_difference.R"
source(script)
f <- tempfile(fileext = ".csv")
save_pairs <- function(x) write.csv(x, f, row.names = FALSE)
stopifnot(identical(er_lead_difference(f), data.frame()))

# Locus A has three changed leads across tissues. Both loci have a within-locus
# contrast of 1, but the pooled pair-weighted difference is 5 - 6 = -1.
x <- data.frame(gene = letters[1:8], tissue = rep(c("Blood", "Liver"), 4),
                method = "npmle", locus = c("A", "A", "A", "B", "A", "B", "C", "D"),
                annotation = "continuous", changed_lead = c(TRUE, TRUE, TRUE, TRUE,
                                                            FALSE, FALSE, NA, FALSE),
                delta_A = c(3, 3, 3, 11, 2, 10, 999, NA), delta_score = -100)
all_pairs <- rbind(x, transform(x, method = "unimodal", delta_A = -delta_A),
                   transform(x, annotation = "unmeasured", delta_A = NA_real_),
                   transform(x, annotation = "one_side", changed_lead = TRUE))
save_pairs(all_pairs)
set.seed(804)
before <- .Random.seed
result <- er_lead_difference(f, 200L, 941L)
stopifnot(identical(before, .Random.seed), identical(result, er_lead_difference(f, 200L, 941L)),
          nrow(result) == 4L,
          identical(names(result), c("method", "annotation", "changed", "same", "difference",
                    "low", "high", "n_changed", "n_same", "loci_changed", "loci_same", "valid_draws")))
r <- subset(result, method == "npmle" & annotation == "continuous")
stopifnot(nrow(r) == 1L, r$n_changed == 4, r$n_same == 2, r$loci_changed == 2, r$loci_same == 2,
          r$changed == 5, r$same == 6, r$difference == -1, r$valid_draws == 200,
          r$low == -1, r$high == 1, result$difference[result$method == "unimodal"] == 1)
none <- subset(result, annotation == "unmeasured")
one <- subset(result, annotation == "one_side")
stopifnot(none$n_changed == 0, none$n_same == 0, is.na(none$difference), none$valid_draws == 0,
          is.na(one$same), is.na(one$difference), is.na(one$low), one$n_same == 0)

# Also exercise the base-R selected-column fallback when data.table is installed.
fallback <- new.env()
sys.source(script, envir = fallback)
fallback$requireNamespace <- function(...) FALSE
stopifnot(identical(result, fallback$er_lead_difference(f, 200L, 941L)))

save_pairs(x)
zero <- er_lead_difference(f, 0, 1)
stopifnot(zero$difference == -1, is.na(zero$low), is.na(zero$high), zero$valid_draws == 0)
save_pairs(x[x$locus == "A", ])
single <- er_lead_difference(f, 100, 1)
stopifnot(single$difference == 1, is.na(single$low), is.na(single$high))

# Two disjoint sets of two loci. Compare the actual draw count and quantiles
# with a direct resample of rows (each row here is a distinct locus).
d <- transform(x[c(1, 4, 5, 6), ], locus = LETTERS[1:4])
save_pairs(d)
for (seed in c(1, 2)) {
  set.seed(seed)
  draws <- replicate(10L, {
    i <- sample.int(4L, 4L, replace = TRUE)
    mean(d$delta_A[i[i <= 2]]) - mean(d$delta_A[i[i > 2]])
  })
  draws <- draws[is.finite(draws)]
  ans <- er_lead_difference(f, 10L, seed)
  stopifnot(ans$valid_draws == length(draws))
  if (seed == 1) {
    stopifnot(length(draws) < 9L, is.na(ans$low), is.na(ans$high))
  } else {
    ci <- quantile(draws, c(.025, .975), names = FALSE)
    stopifnot(length(draws) == 9L, isTRUE(all.equal(c(ans$low, ans$high), ci)))
  }
}
save_pairs(x[0, ])
stopifnot(identical(er_lead_difference(f), data.frame()))
for (bad in list(subset(x, select = -delta_A), transform(x, changed_lead = "unknown"),
                 transform(x, locus = NA))) {
  save_pairs(bad)
  stopifnot(inherits(try(er_lead_difference(f), silent = TRUE), "try-error"))
}
cat("PASS pooled lead differences, joint locus bootstrap, sparse counts, thresholds and CSV input\n")
