# Recount saved CS rows before making a purity-filtered contingency table.
# Start with every comparable region, so filtering away all CSs gives zero
# and does not remove a region from the denominator. TSS is irrelevant here.
sem_high_purity_cs_counts <- function(regions, cs, purity_threshold = .5) {
  if (!is.numeric(purity_threshold) || length(purity_threshold) != 1L ||
      !is.finite(purity_threshold) || purity_threshold < 0 || purity_threshold > 1)
    stop("purity_threshold must be between 0 and 1.")
  keys <- paste(regions$gene, regions$tissue, sep = "\r")
  if (!length(keys) || anyDuplicated(keys)) stop("Expected nonempty, unique comparable gene/tissue regions.")
  if (NROW(cs)) {
    index <- match(paste(cs$gene, cs$tissue, sep = "\r"), keys)
    cs <- cs[!is.na(index), , drop = FALSE]; index <- index[!is.na(index)]
    if (any(!cs$model %in% c("additive", "slider")) ||
        anyDuplicated(paste(cs$gene, cs$tissue, cs$model, cs$cs, sep = "\r")))
      stop("Invalid or duplicated CS rows in agreement summary.")
  } else {
    cs <- data.frame(model = character(), purity = numeric()); index <- integer()
  }
  d <- regions[c("gene", "tissue")]
  d$purity_threshold <- purity_threshold; d$purity_rule <- ">"
  for (model in c("additive", "slider")) {
    selected <- cs$model == model
    reported <- tabulate(index[selected], nbins = nrow(d))
    expected <- regions[[paste0("n_cs_", model)]]
    if (length(expected) != nrow(d) || anyNA(expected) || any(reported != expected))
      stop("CS rows disagree with reported ", model, " counts; reload the agreement summary from 07.")
    finite <- is.finite(cs$purity)
    d[[paste0("reported_n_cs_", model)]] <- reported
    d[[paste0("n_cs_", model)]] <- tabulate(index[selected & finite & cs$purity > purity_threshold], nbins = nrow(d))
    d[[paste0("n_missing_purity_", model)]] <- tabulate(index[selected & !finite], nbins = nrow(d))
    d[[paste0("n_at_or_below_threshold_", model)]] <-
      tabulate(index[selected & finite & cs$purity <= purity_threshold], nbins = nrow(d))
  }
  d$cs_difference <- d$n_cs_slider - d$n_cs_additive
  d$count_relation <- ifelse(d$cs_difference > 0, "slider_more", ifelse(d$cs_difference < 0, "slider_fewer", "equal"))
  # Include intermediate count values and the zero row/column even if empty.
  counts <- as.data.frame(table(
    n_cs_additive = factor(d$n_cs_additive, levels = 0:max(d$n_cs_additive)),
    n_cs_slider = factor(d$n_cs_slider, levels = 0:max(d$n_cs_slider))))
  names(counts)[3] <- "n_gene_tissues"
  counts$n_cs_additive <- as.integer(as.character(counts$n_cs_additive))
  counts$n_cs_slider <- as.integer(as.character(counts$n_cs_slider))
  tab <- stats::xtabs(n_gene_tissues ~ n_cs_slider + n_cs_additive, data = counts)
  wide <- as.data.frame.matrix(tab)
  names(wide) <- paste0("additive_", colnames(tab), "_cs")
  wide <- data.frame(n_cs_slider = as.integer(rownames(tab)), wide, row.names = NULL)
  groups <- c(list(`All tissues` = d), split(d, d$tissue))
  totals <- sem_bind(lapply(names(groups), function(tissue) {
    x <- groups[[tissue]]; a <- sum(x$n_cs_additive); b <- sum(x$n_cs_slider)
    data.frame(tissue = tissue, purity_threshold = purity_threshold, purity_rule = ">",
      n_gene_tissues = nrow(x), n_cs_additive = a, n_cs_slider = b, cs_difference = b - a,
      slider_percent_change = if (a > 0) 100 * (b - a) / a else NA_real_,
      n_slider_more = sum(x$cs_difference > 0), n_equal = sum(x$cs_difference == 0),
      n_slider_fewer = sum(x$cs_difference < 0), n_both_zero = sum(x$n_cs_additive == 0 & x$n_cs_slider == 0),
      reported_n_cs_additive = sum(x$reported_n_cs_additive), reported_n_cs_slider = sum(x$reported_n_cs_slider),
      n_missing_purity_additive = sum(x$n_missing_purity_additive), n_missing_purity_slider = sum(x$n_missing_purity_slider),
      n_at_or_below_threshold_additive = sum(x$n_at_or_below_threshold_additive),
      n_at_or_below_threshold_slider = sum(x$n_at_or_below_threshold_slider))
  }))
  list(regions = d, count_distribution = counts, count_table = wide, summary = totals)
}

sem_agreement_cs_size_quantiles <- function(regions, cs, purity_threshold = .5,
    probs = c(0, .25, .5, .75, .9, .95, 1)) {
  if (!is.numeric(probs) || !length(probs) || any(!is.finite(probs)) ||
      any(probs < 0 | probs > 1) || anyDuplicated(probs))
    stop("cs_size_probs must contain distinct probabilities between 0 and 1.")
  values <- data.frame(gene = character(), tissue = character(), model = character(),
    cs = character(), purity = numeric(), n_snps = numeric())
  if (NROW(cs)) {
    keys <- paste(regions$gene, regions$tissue, sep = "\r")
    keep <- paste(cs$gene, cs$tissue, sep = "\r") %in% keys & is.finite(cs$purity) & cs$purity > purity_threshold
    values <- cs[keep, c("gene", "tissue", "model", "cs", "purity", "n_snps"), drop = FALSE]
  }
  values$size_available <- is.finite(values$n_snps) & values$n_snps >= 1 & values$n_snps == floor(values$n_snps)
  groups <- c(list(`All tissues` = values), setNames(lapply(sort(unique(regions$tissue)),
    function(tissue) values[values$tissue == tissue, , drop = FALSE]), sort(unique(regions$tissue))))
  qnames <- paste0("q", 100 * probs)
  quantiles <- sem_bind(lapply(names(groups), function(tissue) sem_bind(lapply(c("additive", "slider"), function(model) {
    z <- groups[[tissue]]; z <- z[z$model == model, , drop = FALSE]
    sizes <- z$n_snps[z$size_available]
    q <- if (length(sizes)) as.numeric(stats::quantile(sizes, probs = probs, type = 7, names = FALSE)) else rep(NA_real_, length(probs))
    data.frame(tissue = tissue, model = model, purity_threshold = purity_threshold, purity_rule = ">",
      n_qualifying_cs = nrow(z), n_cs = length(sizes), n_size_excluded = sum(!z$size_available),
      mean_size = if (length(sizes)) mean(sizes) else NA_real_,
      as.list(setNames(q, qnames)), check.names = FALSE)
  }))))
  list(values = values, quantiles = quantiles)
}

sem_explore_agreement <- function(s, result, keep_tissues = NULL, converged_only = FALSE,
    tss_bin_width_kb = 25, tss_xlim_kb = c(-500, 500), tss_purity_threshold = .5,
    plot_reported_cs_counts = FALSE, likelihood_hist_bins = 50L, likelihood_hist_xlim = NULL,
    cs_size_probs = c(0, .25, .5, .75, .9, .95, 1)) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2.")
  sem_tss_plot_options(tss_bin_width_kb, tss_xlim_kb, tss_purity_threshold)
  sem_prepare_plot_storage(s)
  dir.create(s$plot_dir, recursive = TRUE, showWarnings = FALSE)
  progress <- sem_progress_label(result); message("Agreement exploration: ", progress)
  d <- result$results
  if (!nrow(d)) { message("No agreement rows available yet."); return(invisible(NULL)) }
  if (!is.null(keep_tissues)) d <- d[d$tissue %in% keep_tissues, , drop = FALSE]
  valid <- d[d$status == "comparable", , drop = FALSE]
  if (converged_only) valid <- valid[which(valid$additive_converged & valid$slider_converged), , drop = FALSE]
  sem_write(d, file.path(s$output_dir, "agreement_counts_by_gene_tissue.csv"))
  if (!nrow(valid)) { message("No comparable regions after filtering; inspect agreement_counts_by_gene_tissue.csv."); return(invisible(NULL)) }
  save_plot <- function(p, name, width = 9, height = 6) {
    p <- p + ggplot2::labs(caption = paste(c(p$labels$caption, progress), collapse = "\n"))
    ggplot2::ggsave(file.path(s$plot_dir, paste0(name, ".png")), p, width = width, height = height, dpi = 180, bg = "white")
    p
  }
  reported_counts <- as.data.frame(table(n_cs_additive = valid$n_cs_additive, n_cs_slider = valid$n_cs_slider))
  names(reported_counts)[3] <- "n_gene_tissues"
  reported_counts$n_cs_additive <- as.integer(as.character(reported_counts$n_cs_additive))
  reported_counts$n_cs_slider <- as.integer(as.character(reported_counts$n_cs_slider))
  sem_write(reported_counts, file.path(s$output_dir, "agreement_reported_cs_count_distribution.csv"))
  p_counts_reported <- NULL
  if (isTRUE(plot_reported_cs_counts)) p_counts_reported <- save_plot(ggplot2::ggplot(reported_counts,
      ggplot2::aes(factor(n_cs_additive), factor(n_cs_slider), fill = n_gene_tissues)) +
    ggplot2::geom_tile(colour = "white") + ggplot2::geom_text(ggplot2::aes(label = n_gene_tissues), size = 3) +
    ggplot2::scale_fill_gradient(low = "white", high = "#91BCE2", name = "Gene/tissues") + ggplot2::coord_fixed() +
    ggplot2::theme_bw() + ggplot2::labs(x = "SuSiE 1.0: number of CSs", y = "Slider: number of CSs",
      title = "Unfiltered reported CS counts, including zero-CS fits"), "agreement_reported_cs_counts")
  high_purity <- sem_high_purity_cs_counts(valid, result$cs, tss_purity_threshold)
  cs_sizes <- sem_agreement_cs_size_quantiles(valid, result$cs, tss_purity_threshold, cs_size_probs)
  sem_write(cs_sizes$values, file.path(s$output_dir, "agreement_cs_size_values.csv"))
  sem_write(cs_sizes$quantiles, file.path(s$output_dir, "agreement_cs_size_quantiles.csv"))
  counts <- high_purity$count_distribution
  sem_write(counts, file.path(s$output_dir, "agreement_cs_count_distribution.csv"))
  sem_write(high_purity$count_table, file.path(s$output_dir, "agreement_cs_count_table.csv"))
  sem_write(high_purity$regions, file.path(s$output_dir, "agreement_high_purity_counts_by_gene_tissue.csv"))
  sem_write(high_purity$count_distribution, file.path(s$output_dir, "agreement_high_purity_cs_count_distribution.csv"))
  sem_write(high_purity$count_table, file.path(s$output_dir, "agreement_high_purity_cs_count_table.csv"))
  sem_write(high_purity$summary, file.path(s$output_dir, "agreement_high_purity_cs_count_summary.csv"))
  totals <- high_purity$summary[1, ]
  percentage <- if (is.finite(totals$slider_percent_change))
    paste0(" (", sprintf("%+.1f%%", totals$slider_percent_change), ")") else ""
  p_counts_base <- ggplot2::ggplot(high_purity$count_distribution,
      ggplot2::aes(factor(n_cs_additive), factor(n_cs_slider), fill = n_gene_tissues)) +
    ggplot2::geom_tile(colour = "white") + ggplot2::geom_text(ggplot2::aes(label = n_gene_tissues), size = 3) +
    ggplot2::scale_fill_gradient(low = "white", high = "#91BCE2", name = "Gene/tissues", trans = "sqrt") +
    ggplot2::coord_fixed() + ggplot2::theme_bw() +
    ggplot2::labs(x = "SuSiE 1.0: number of CSs", y = "Slider: number of CSs",
      title = paste0("CS counts with purity > ", tss_purity_threshold),
      subtitle = paste0("SuSiE 1.0: ", format(totals$n_cs_additive, big.mark = ",", trim = TRUE),
        " CSs; slider: ", format(totals$n_cs_slider, big.mark = ",", trim = TRUE), " CSs", percentage,
        "\nIncluding zero-CS regions; TSS annotation not required"))
  # Replace the old default filename, so opening it cannot show unfiltered CSs.
  p_counts <- save_plot(p_counts_base, "agreement_cs_counts")
  p_counts_high_purity <- save_plot(p_counts_base, "agreement_high_purity_cs_counts")

  likelihood <- sem_agreement_likelihood_histogram(valid, high_purity$regions, tss_purity_threshold,
    likelihood_hist_bins, likelihood_hist_xlim)
  sem_write(likelihood$audit, file.path(s$output_dir, "agreement_likelihood_audit.csv"))
  sem_write(likelihood$data, file.path(s$output_dir, "agreement_likelihood_values.csv"))
  sem_write(likelihood$summary, file.path(s$output_dir, "agreement_likelihood_summary.csv"))
  sem_write(likelihood$bins, file.path(s$output_dir, "agreement_likelihood_histogram_bins.csv"))
  p_likelihood <- save_plot(likelihood$P, "agreement_likelihood_both_high_purity_cs", 9, 6)

  count_groups <- c(list(`All tissues` = high_purity$regions), split(high_purity$regions, high_purity$regions$tissue))
  relations <- sem_bind(lapply(names(count_groups), function(tissue) {
    x <- count_groups[[tissue]]; v <- table(factor(x$count_relation, levels = c("slider_fewer", "equal", "slider_more")))
    data.frame(tissue = tissue, relation = names(v), n_gene_tissues = as.integer(v), denominator = nrow(x), fraction = as.integer(v) / nrow(x))
  }))
  sem_write(relations, file.path(s$output_dir, "agreement_more_fewer_by_tissue.csv"))
  save_plot(ggplot2::ggplot(relations, ggplot2::aes(tissue, fraction, fill = relation)) + ggplot2::geom_col() +
    ggplot2::coord_flip() + ggplot2::scale_fill_manual(values = c(slider_fewer = "#2166AC", equal = "grey75", slider_more = "#B2182B")) +
    ggplot2::theme_bw() + ggplot2::labs(x = NULL, y = "Fraction of comparable gene/tissue regions", fill = NULL,
      title = paste0("More or fewer CSs with purity > ", tss_purity_threshold)), "agreement_more_fewer_by_tissue",
    height = max(5, .3 * length(count_groups)))
  groups <- c(list(`All tissues` = valid), split(valid, valid$tissue))
  overlap <- sem_bind(lapply(names(groups), function(tissue) {
    x <- groups[[tissue]]; na <- sum(x$n_cs_additive); nb <- sum(x$n_cs_slider); nm <- sum(x$n_matched_cs)
    data.frame(tissue = tissue, n_regions = nrow(x), n_additive_cs = na, n_slider_cs = nb, n_matched_cs = nm,
      fraction_additive_matched = if (na) nm / na else NA_real_, fraction_slider_matched = if (nb) nm / nb else NA_real_,
      n_additive_with_any_overlap = sum(x$n_additive_with_overlap), n_slider_with_any_overlap = sum(x$n_slider_with_overlap),
      n_exact_matched_cs = sum(x$n_exact_matched_cs), n_same_lead_matches = sum(x$n_same_lead_matches),
      regions_with_one_additive_to_multiple_slider = sum(x$n_additive_to_multiple_slider > 0),
      regions_with_one_slider_to_multiple_additive = sum(x$n_slider_to_multiple_additive > 0))
  }))
  sem_write(overlap, file.path(s$output_dir, "agreement_overlap_summary.csv"))
  keys <- paste(valid$gene, valid$tissue, sep = "\r")
  matched <- result$matches
  if (nrow(matched)) matched <- matched[paste(matched$gene, matched$tissue, sep = "\r") %in% keys, , drop = FALSE]
  if (nrow(matched)) save_plot(ggplot2::ggplot(matched, ggplot2::aes(jaccard)) +
    ggplot2::geom_histogram(binwidth = .05, boundary = 0, fill = "#477A9B", colour = "white") + ggplot2::theme_bw() +
    ggplot2::labs(x = "Jaccard: shared SNPs / union of SNPs", y = "Matched CS pairs", title = "Overlap of one-to-one matched CSs"),
    "agreement_cs_overlap")
  complex <- valid[which(valid$complex_imbalance), , drop = FALSE]
  if (nrow(complex)) complex <- complex[order(-abs(complex$cs_difference), complex$mean_matched_jaccard), , drop = FALSE]
  sem_write(complex, file.path(s$output_dir, "agreement_complex_cases.csv"))

  changed <- valid[which(valid$n_cs_additive == 1 & valid$n_cs_slider == 1 & valid$different_lead), , drop = FALSE]
  sem_write(changed, file.path(s$output_dir, "agreement_one_cs_changed_lead_tss.csv"))
  paired <- changed[which(changed$tss_pair_available), , drop = FALSE]
  if (nrow(paired)) paired <- paired[is.finite(paired$additive_tss_signed_bp) &
    is.finite(paired$slider_tss_signed_bp), , drop = FALSE]
  tss_summary <- data.frame(n_changed_lead_regions = nrow(changed), n_paired_tss_regions = nrow(paired),
    n_excluded_tss_regions = nrow(changed) - nrow(paired),
    median_additive_absolute_kb = if (nrow(paired)) median(paired$additive_tss_absolute_bp) / 1000 else NA_real_,
    median_slider_absolute_kb = if (nrow(paired)) median(paired$slider_tss_absolute_bp) / 1000 else NA_real_,
    fraction_slider_closer = if (nrow(paired)) mean(paired$slider_tss_absolute_bp < paired$additive_tss_absolute_bp) else NA_real_)
  sem_write(tss_summary, file.path(s$output_dir, "agreement_tss_summary.csv"))
  values <- list(`SuSiE 1.0` = paired$additive_tss_signed_bp / 1000, `SuSiE slider` = paired$slider_tss_signed_bp / 1000)
  tss_bins <- sem_tss_proportion_bins(values, tss_bin_width_kb, tss_xlim_kb)
  sem_write(tss_bins, file.path(s$output_dir, "agreement_changed_lead_tss_bins.csv"))
  p_tss <- save_plot(sem_tss_proportion_plot(tss_bins, "One CS per model, different lead SNPs",
    "Paired gene/tissue regions", tss_bin_width_kb, tss_xlim_kb), "agreement_changed_lead_tss_proportion", 8, 5.5)

  all_cs <- sem_all_cs_tss(s, result, valid, tss_purity_threshold)
  sem_write(all_cs, file.path(s$output_dir, "agreement_all_cs_tss_leads.csv"))
  all_values <- list(`SuSiE 1.0` = all_cs$tss_signed_bp[all_cs$included & all_cs$model == "additive"] / 1000,
    `SuSiE slider` = all_cs$tss_signed_bp[all_cs$included & all_cs$model == "slider"] / 1000)
  all_bins <- sem_tss_proportion_bins(all_values, tss_bin_width_kb, tss_xlim_kb)
  sem_write(all_bins, file.path(s$output_dir, "agreement_all_cs_tss_bins.csv"))
  all_summary <- sem_bind(lapply(c("additive", "slider"), function(model) {
    x <- all_cs[all_cs$model == model, , drop = FALSE]
    data.frame(model = model, purity_threshold = tss_purity_threshold, purity_rule = ">",
      n_reported_cs = nrow(x), n_missing_purity = sum(!is.finite(x$purity)),
      n_at_or_below_threshold = sum(is.finite(x$purity) & !x$purity_pass),
      n_pass_purity = sum(x$purity_pass), n_missing_tss_after_purity = sum(x$purity_pass & !x$included),
      n_plotted_leads = sum(x$included))
  }))
  sem_write(all_summary, file.path(s$output_dir, "agreement_all_cs_tss_summary.csv"))
  p_tss_all <- save_plot(sem_tss_proportion_plot(all_bins, paste0("All CSs with purity > ", tss_purity_threshold),
    "Comparable gene/tissue regions; one lead per CS", tss_bin_width_kb, tss_xlim_kb),
    "agreement_all_cs_tss_proportion", 8, 5.5)
  sem_save(list(keep_tissues = keep_tissues, converged_only = converged_only, summary_progress = progress,
    tss_bin_width_kb = tss_bin_width_kb, tss_xlim_kb = tss_xlim_kb, tss_purity_threshold = tss_purity_threshold,
    plot_reported_cs_counts = plot_reported_cs_counts, likelihood_hist_bins = likelihood_hist_bins,
    likelihood_hist_xlim = likelihood_hist_xlim, cs_size_probs = cs_size_probs),
    file.path(s$output_dir, "plot_data", "agreement_exploration_settings.rds"))
  invisible(list(regions = valid, count_distribution = counts, relations = relations, overlap = overlap,
    high_purity_counts = high_purity, P_counts_high_purity = p_counts_high_purity,
    reported_count_distribution = reported_counts, P_counts_reported = p_counts_reported,
    likelihood = likelihood, P_likelihood = p_likelihood,
    cs_size_values = cs_sizes$values, cs_size_quantiles = cs_sizes$quantiles,
    complex_cases = complex, changed_lead_tss = changed, tss_summary = tss_summary, tss_bins = tss_bins,
    all_cs_tss = all_cs, all_cs_tss_summary = all_summary, all_cs_tss_bins = all_bins,
    P_counts = p_counts, P_tss = p_tss, P_tss_all_cs = p_tss_all))
}
