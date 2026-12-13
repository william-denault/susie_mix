# Descriptive expected-log-likelihood comparison from the saved full fits.
# Purity selects the gene/tissue cohort; it does not refit or prune a model.
sem_agreement_likelihood_histogram <- function(regions, counts, purity_threshold = .5,
    bins = 50L, xlim = NULL) {
  if (!is.numeric(bins) || length(bins) != 1L || !is.finite(bins) || bins < 1 || bins != floor(bins))
    stop("likelihood_hist_bins must be a positive integer.")
  if (!is.null(xlim) && (!is.numeric(xlim) || length(xlim) != 2L || any(!is.finite(xlim)) || xlim[1] >= xlim[2]))
    stop("likelihood_hist_xlim must be NULL or two increasing finite numbers.")
  keys <- paste(regions$gene, regions$tissue, sep = "\r")
  index <- match(paste(counts$gene, counts$tissue, sep = "\r"), keys)
  if (anyDuplicated(keys) || anyNA(index)) stop("Likelihood and CS-count regions do not match.")
  audit <- counts
  for (field in c("likelihood_difference", "sample_check", "additive_converged", "slider_converged",
                  "n_additive", "n_slider", "n_snps_additive", "n_snps_slider", "n_common_snps")) {
    audit[[field]] <- if (field %in% names(regions)) regions[[field]][index] else NA
  }
  both <- audit$n_cs_additive >= 1L & audit$n_cs_slider >= 1L
  sample_ok <- audit$sample_check %in% c("ids_match", "counts_match_ids_unavailable")
  finite <- is.finite(audit$likelihood_difference)
  audit$histogram_status <- ifelse(audit$n_cs_additive < 1 & audit$n_cs_slider < 1, "no_qualifying_cs_either",
    ifelse(audit$n_cs_additive < 1, "no_qualifying_cs_additive",
    ifelse(audit$n_cs_slider < 1, "no_qualifying_cs_slider",
    ifelse(!sample_ok, "samples_not_comparable", ifelse(!finite, "metric_unavailable", "included")))))
  audit$included <- both & sample_ok & finite
  used <- audit[audit$included, , drop = FALSE]
  x <- used$likelihood_difference; n <- length(x)
  summary <- data.frame(purity_threshold = purity_threshold, purity_rule = ">",
    n_comparable_regions = nrow(audit), n_both_have_qualifying_cs = sum(both),
    n_excluded_no_qualifying_cs = sum(!both), n_excluded_samples = sum(both & !sample_ok),
    n_excluded_missing_metric = sum(both & sample_ok & !finite), n_plotted = n,
    n_positive = sum(x > 0), n_zero = sum(x == 0), n_negative = sum(x < 0),
    fraction_positive = if (n) mean(x > 0) else NA_real_,
    mean_difference = if (n) mean(x) else NA_real_, median_difference = if (n) stats::median(x) else NA_real_,
    min_difference = if (n) min(x) else NA_real_, max_difference = if (n) max(x) else NA_real_,
    n_outside_view = if (is.null(xlim)) 0L else sum(x < xlim[1] | x > xlim[2]))
  p <- ggplot2::ggplot(used, ggplot2::aes(likelihood_difference))
  if (n) {
    p <- p + ggplot2::geom_histogram(bins = bins, fill = "#477A9B", colour = "white", linewidth = .25)
  } else {
    p <- p + ggplot2::annotate("text", x = if (is.null(xlim)) 0 else mean(xlim), y = .5,
      label = "No eligible gene/tissue pairs with an available metric yet")
  }
  p <- p + ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey35") +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::scale_y_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, .06))) +
    ggplot2::labs(x = "2(log lik slider - log lik SuSiE 1.0)", y = "Number of gene/tissue regions",
      title = "Fit comparison: at least one qualifying CS in both models",
      subtitle = paste0("Purity > ", purity_threshold, "; n = ", format(n, big.mark = ",", trim = TRUE),
        "; positive values favour slider"),
      caption = "Log lik = expected log likelihood from ELBO + sum(KL) of the full saved fit.\nDescriptive comparison; not a calibrated likelihood-ratio test.")
  if (!is.null(xlim)) p <- p + ggplot2::coord_cartesian(xlim = xlim)
  bin_table <- data.frame(left = numeric(), right = numeric(), midpoint = numeric(), n_gene_tissues = numeric())
  if (n) {
    z <- ggplot2::ggplot_build(p)$data[[1L]]
    bin_table <- data.frame(left = z$xmin, right = z$xmax, midpoint = z$x, n_gene_tissues = z$count)
  }
  list(audit = audit, data = used, summary = summary, bins = bin_table, P = p)
}
