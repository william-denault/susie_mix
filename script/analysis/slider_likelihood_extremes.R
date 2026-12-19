#!/usr/bin/env Rscript
# From the susie_mix root, run
#   source("script/analysis/slider_likelihood_extremes.R")
#   z <- slider_likelihood_extremes(top = 20)
#   subset(z$extremes, prior == "npmle" & rank <= 3)
# or Rscript --vanilla script/analysis/slider_likelihood_extremes.R
#
# D = 2 * (Slider - SuSiE 1.0), using the full fit's expected log
# likelihood = last ELBO + sum(KL) as in model_comparison_functions.R.
# Descriptive in-sample comparison only. Neither chi-square calibration nor
# out-of-sample interpretation applies. Thresholds +/-10 are descriptive.
# Purity > 0.5 selects regions, without dropping terms from the fitted models.
# Each region is a gene/tissue pair. Alternative priors share the same data.
# No original genotype data or refitting required. data.table is optional.

slider_likelihood_extremes <- function(
    top = 20L, summaries = "slider_fit_npmle_unimod/summaries",
    expression = "output/slider_expression", out = "output/slider_likelihood_extremes") {
  stopifnot(length(top) == 1L, is.finite(top), top > 0, top == floor(top))
  key <- function(d) paste(d$gene, d$tissue, sep = "\r")
  stack <- function(x) do.call(rbind, unname(x))
  read_table <- function(path, cols = NULL) {
    if (!file.exists(path)) stop("Missing summary file ", path)
    if (requireNamespace("data.table", quietly = TRUE))
      return(data.table::fread(path, select = cols, data.table = FALSE,
                               na.strings = "NA", showProgress = FALSE))
    fields <- names(read.csv(path, nrows = 0L))
    cl <- if (is.null(cols)) NA else ifelse(fields %in% cols, NA_character_, "NULL")
    read.csv(path, colClasses = cl, stringsAsFactors = FALSE)
  }
  # All rows in a subset contribute to the denominator. Subsets can overlap.
  describe <- function(prior, group, d) {
    stopifnot(all(is.finite(d)))
    data.frame(prior, group, n = length(d), positive = sum(d > 0),
      negative = sum(d < 0), pct_positive = 100 * mean(d > 0),
      median_D = median(d), mean_D = mean(d), min_D = if (length(d)) min(d) else NA,
      max_D = if (length(d)) max(d) else NA, below_minus10 = sum(d < -10),
      above_10 = sum(d > 10), pct_above_10 = 100 * mean(d > 10))
  }
  analyse <- function(prior) {
    root <- file.path(summaries, prior, "vs_susie1.0")
    get_csv <- function(name, fields = NULL) read_table(file.path(root, paste0(name, ".csv")), fields)
    # Validate the plotted values against the complete four-way CS audit.
    a <- get_csv("agreement_likelihood_audit", c("gene", "tissue", "n_cs_additive",
      "n_cs_slider", "likelihood_difference", "included"))
    x <- get_csv("agreement_likelihood_values")
    D <- x$likelihood_difference
    hit <- a$n_cs_additive > 0 & a$n_cs_slider > 0
    stopifnot(!anyDuplicated(key(a)), all(a$included == hit),
      identical(key(a[hit, ]), key(x)), all(D == a$likelihood_difference[hit]),
      all(x$purity_threshold == .5 & x$purity_rule == ">"), all(x$n_additive == x$n_slider),
      all(x$n_snps_slider == x$n_common_snps & x$n_snps_additive == x$n_common_snps))
    cohorts <- list(histogram = D,
      neither_high_purity = with(a, likelihood_difference[n_cs_additive == 0 & n_cs_slider == 0]),
      slider_only = with(a, likelihood_difference[n_cs_additive == 0 & n_cs_slider > 0]),
      additive_only = with(a, likelihood_difference[n_cs_additive > 0 & n_cs_slider == 0]))
    rm(a)

    # Expression data include all fits. Check the n, high-purity set count
    # and number of high-purity lfsr < .05 calls against separate exports.
    e <- read_table(file.path(expression, prior, "gene_tissue.csv"),
      c("gene", "tissue", "n", "n_hp", "n_positive", "mean_cpm", "zero_fraction"))
    j <- match(key(x), key(e))
    stopifnot(!anyDuplicated(key(e)), !anyNA(j))
    e <- e[j, ]
    pos <- get_csv("plot/slider_cs_lfsr_lt_0.05/selected_cs")
    pos <- subset(pos, purity > .5 & cs_lfsr < .05)
    stopifnot(all(e$n == x$n_slider), all(e$n_hp == x$n_cs_slider),
      all(e$n_positive == tabulate(match(key(pos), key(x)), nrow(x))),
      all(e$zero_fraction >= 0 & e$zero_fraction <= 1))
    called <- e$n_positive > 0

    # Hold the reported set count and the lead SNP fixed. In this narrower
    # comparison keep only estimable lead sliders and at most 5% zero counts.
    b <- get_csv("comparison_summary")
    stopifnot(!anyDuplicated(key(b)))
    b <- b[match(key(x), key(b)), ]
    one <- x$reported_n_cs_additive == 1 & x$reported_n_cs_slider == 1
    stopifnot(all(b$n_cs_additive[one] == 1 & b$n_cs_slider[one] == 1))
    same <- one & b$additive_lead_snp == b$slider1_lead_snp
    fixed <- same & !b$slider1_lead_delta_forced & e$zero_fraction <= .05
    high_pip <- fixed & b$slider1_lead_pip >= .5 & b$additive_lead_pip >= .5
    stopifnot(!anyNA(same), !anyNA(fixed), !anyNA(high_pip))
    cohorts$same_lead_forced_additive <- D[same & b$slider1_lead_delta_forced]
    cohorts$slider_more <- D[x$cs_difference > 0]
    cohorts$slider_fewer <- D[x$cs_difference < 0]
    cohorts$equal_counts <- D[x$cs_difference == 0]
    cohorts$zero_in_at_most_5pct <- D[e$zero_fraction <= .05]
    cohorts$no_zeros <- D[e$zero_fraction == 0]
    subsets <- list(histogram = rep(TRUE, nrow(x)), one_same_lead = same,
                    one_same_free_low_zero = fixed, one_same_free_low_zero_high_pip = high_pip)
    for (name in names(subsets)) {
      s <- subsets[[name]]
      cohorts[[paste0(name, "_cs05")]] <- D[s & called]
      cohorts[[paste0(name, "_no_cs05")]] <- D[s & !called]
    }
    summary <- stack(lapply(names(cohorts), function(g) describe(prior, g, cohorts[[g]])))

    # Inspect both tails in the original cohort and in the restricted
    # high-PIP subset. Rank by the score, retaining the per-donor score too.
    case <- get_csv("plot/slider_case_credible_sets")
    pages <- subset(get_csv("plot/slider_page_index"), status == "ok")
    page <- match(key(x), key(pages))
    pick <- function(group, keep) {
      idx <- which(keep)
      tail_rows <- function(up) {
        i <- head(idx[order(if (up) -D[idx] else D[idx], x$gene[idx], x$tissue[idx])], top)
        data.frame(prior, group, tail = if (up) "upper" else "lower", rank = seq_along(i),
          gene = x$gene[i], tissue = x$tissue[i], D = D[i], per_donor = D[i] / e$n[i],
          additive_hp = x$n_cs_additive[i], slider_hp = e$n_hp[i], slider_cs05 = e$n_positive[i],
          donors = e$n[i], with_reads = round(e$n[i] * (1 - e$zero_fraction[i])),
          zero_fraction = e$zero_fraction[i], mean_cpm = e$mean_cpm[i],
          sample_check = x$sample_check[i],
          existing_plot = ifelse(is.na(page[i]), NA, file.path(root, "plot", pages$pdf[page[i]])),
          page = pages$page[page[i]])
      }
      rbind(tail_rows(TRUE), tail_rows(FALSE))
    }
    extremes <- rbind(pick("histogram", subsets$histogram),
                      pick("one_same_free_low_zero_high_pip", high_pip))
    # The CSVs include D and the leads for both priors. Where per-gene
    # caches exist, independently verify D and retain the two component
    # likelihoods. Missing component scores stay NA.
    idx <- match(unique(key(extremes)), key(x))
    h <- get_csv("agreement_cs", c("gene","tissue","model","cs","n_snps","purity","lead_snp","lead_pip"))
    h <- h[which(h$purity > .5 & key(h) %in% key(extremes)), ]
    rows <- match(key(h), key(x))
    for (m in c("additive", "slider")) {
      totals <- tabulate(rows[h$model == m], nbins = nrow(x))
      stopifnot(all(totals[idx] == x[[paste0("n_cs_",m)]][idx]))
    }
    p <- get_csv("agreement_counts_by_gene_tissue", c("gene","tissue","pip_correlation"))
    detail <- data.frame(prior, h[c("gene","tissue")], D = D[rows], expected_log_likelihood = NA_real_,
      pip_correlation = p$pip_correlation[match(key(h), key(p))],
      h[c("model","cs","n_snps","purity","lead_snp","lead_pip")])
    for (i in idx) {
      file <- file.path(root, "model_comparison", "genes", paste0(x$gene[i], ".rds"))
      if (!file.exists(file)) next
      fit <- readRDS(file)$tissues[[x$tissue[i]]]
      stopifnot(abs(D[i] - 2 * (fit$slider$likelihood_metric - fit$additive$likelihood_metric)) < 1e-6)
      for (m in c("additive","slider"))
        detail$expected_log_likelihood[rows == i & h$model == m] <- fit[[m]]$likelihood_metric
    }
    detail <- detail[order(match(rows, idx), h$model, h$cs), ]
    # Only selected regions have full CS posterior exports locally. Preserve
    # missing scores as NA. For the other single-CS fits the lead statistics
    # still exist in comparison_summary.csv.
    cskey <- function(d) paste(key(d), d$cs, d$lead_snp, sep = "\r")
    stopifnot(!anyDuplicated(cskey(case)))
    j <- match(cskey(detail), cskey(case))
    j[detail$model == "additive"] <- NA_integer_
    cols <- c("lead_n0","lead_n1","lead_n2","lead_delta_forced","lead_delta_mean",
              "lead_lfsr","cs_forced_mass","cs_delta_mean","cs_lfsr")
    detail[cols] <- case[j, cols]
    i <- match(key(detail), key(x))
    missing <- which(is.na(j) & detail$model == "slider" & one[i])
    stopifnot(all(detail$lead_snp[missing] == b$slider1_lead_snp[i[missing]]))
    for (v in c("lead_delta_forced","lead_delta_mean","lead_lfsr"))
      detail[[v]][missing] <- b[[paste0("slider1_",v)]][i[missing]]
    list(summary = summary, extremes = extremes, cs_details = detail,
         values = setNames(D, key(x)))
  }
  by_prior <- lapply(c("npmle", "unimodal"), analyse)
  a <- by_prior[[1]]$values
  b <- by_prior[[2]]$values
  common <- intersect(names(a), names(b))
  ans <- lapply(c("summary","extremes","cs_details"), function(n) stack(lapply(by_prior, "[[", n)))
  names(ans) <- c("summary","extremes","cs_details")
  ans$prior_comparison <- data.frame(common = length(common),
    pearson = cor(a[common], b[common]), spearman = cor(a[common], b[common], method = "spearman"),
    same_sign = sum(sign(a[common]) == sign(b[common])),
    median_abs_difference = median(abs(a[common] - b[common])))
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  for (n in names(ans)) write.csv(ans[[n]], file.path(out, paste0(n, ".csv")), row.names = FALSE)
  print(subset(ans$summary, group %in% c("histogram","neither_high_purity",
    "one_same_free_low_zero_cs05","one_same_free_low_zero_no_cs05"),
    select = c(prior,group,n,positive,pct_positive,median_D)), digits = 5, row.names = FALSE)
  message("Results in ", normalizePath(out))
  invisible(ans)
}

if (sys.nframe() == 0L) slider_likelihood_extremes()
