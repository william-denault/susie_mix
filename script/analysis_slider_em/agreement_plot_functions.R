sem_explore_agreement <- function(s, result, keep_tissues = NULL, converged_only = FALSE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2.")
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
    p <- p + ggplot2::labs(caption = progress)
    ggplot2::ggsave(file.path(s$plot_dir, paste0(name, ".png")), p, width = width, height = height, dpi = 180, bg = "white")
    p
  }
  counts <- as.data.frame(table(n_cs_additive = valid$n_cs_additive, n_cs_slider = valid$n_cs_slider))
  names(counts)[3] <- "n_gene_tissues"
  counts$n_cs_additive <- as.integer(as.character(counts$n_cs_additive))
  counts$n_cs_slider <- as.integer(as.character(counts$n_cs_slider))
  sem_write(counts, file.path(s$output_dir, "agreement_cs_count_distribution.csv"))
  p_counts <- save_plot(ggplot2::ggplot(counts, ggplot2::aes(factor(n_cs_additive), factor(n_cs_slider), fill = n_gene_tissues)) +
    ggplot2::geom_tile(colour = "white") + ggplot2::geom_text(ggplot2::aes(label = n_gene_tissues), size = 3) +
    ggplot2::scale_fill_gradient(low = "white", high = "#91BCE2", name = "Gene/tissues") + ggplot2::coord_fixed() +
    ggplot2::theme_bw() + ggplot2::labs(x = "SuSiE 1.0: number of CSs", y = "Slider: number of CSs",
      title = "Reported CS counts, including zero-CS fits"), "agreement_cs_counts")
  groups <- c(list(`All tissues` = valid), split(valid, valid$tissue))
  relations <- sem_bind(lapply(names(groups), function(tissue) {
    x <- groups[[tissue]]; v <- table(factor(x$count_relation, levels = c("slider_fewer", "equal", "slider_more")))
    data.frame(tissue = tissue, relation = names(v), n_gene_tissues = as.integer(v), denominator = nrow(x), fraction = as.integer(v) / nrow(x))
  }))
  sem_write(relations, file.path(s$output_dir, "agreement_more_fewer_by_tissue.csv"))
  save_plot(ggplot2::ggplot(relations, ggplot2::aes(tissue, fraction, fill = relation)) + ggplot2::geom_col() +
    ggplot2::coord_flip() + ggplot2::scale_fill_manual(values = c(slider_fewer = "#2166AC", equal = "grey75", slider_more = "#B2182B")) +
    ggplot2::theme_bw() + ggplot2::labs(x = NULL, y = "Fraction of comparable gene/tissue regions", fill = NULL,
      title = "Does slider report more or fewer CSs?"), "agreement_more_fewer_by_tissue", height = max(5, .3 * length(groups)))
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
  tss_summary <- data.frame(n_changed_lead_regions = nrow(changed), n_paired_tss_regions = nrow(paired),
    n_excluded_tss_regions = nrow(changed) - nrow(paired),
    median_additive_absolute_kb = if (nrow(paired)) median(paired$additive_tss_absolute_bp) / 1000 else NA_real_,
    median_slider_absolute_kb = if (nrow(paired)) median(paired$slider_tss_absolute_bp) / 1000 else NA_real_,
    fraction_slider_closer = if (nrow(paired)) mean(paired$slider_tss_absolute_bp < paired$additive_tss_absolute_bp) else NA_real_)
  sem_write(tss_summary, file.path(s$output_dir, "agreement_tss_summary.csv"))
  p_tss <- ggplot2::ggplot() + ggplot2::theme_void() +
    ggplot2::annotate("text", x = 0, y = 0, label = "Fewer than two paired changed-lead regions with valid TSS distances")
  if (nrow(paired) >= 2L) {
    values <- list(`SuSiE 1.0` = paired$additive_tss_absolute_bp / 1000, `SuSiE slider` = paired$slider_tss_absolute_bp / 1000)
    bw <- stats::bw.nrd0(unlist(values)); xmax <- max(unlist(values)) + 4 * bw
    # Reflection at zero avoids placing density on impossible negative absolute distances.
    dens <- sem_bind(lapply(names(values), function(model) {
      dd <- stats::density(c(-values[[model]], values[[model]]), bw = bw, from = 0, to = xmax, n = 512)
      data.frame(distance_kb = dd$x, density = 2 * dd$y, model = model)
    }))
    p_tss <- ggplot2::ggplot(dens, ggplot2::aes(distance_kb, density, colour = model)) + ggplot2::geom_line(linewidth = .9) +
      ggplot2::scale_colour_manual(values = c(`SuSiE 1.0` = "#2166AC", `SuSiE slider` = "#B2182B")) + ggplot2::theme_bw() +
      ggplot2::labs(x = "Absolute lead-SNP distance to gene TSS (kb)", y = "Density", colour = NULL,
        title = "Different leads: exactly one CS in each model",
        subtitle = paste(nrow(paired), "paired gene/tissue regions; shared bandwidth; boundary correction at zero"))
  }
  p_tss <- save_plot(p_tss, "agreement_changed_lead_tss_density")
  sem_save(list(keep_tissues = keep_tissues, converged_only = converged_only, summary_progress = progress),
    file.path(s$output_dir, "plot_data", "agreement_exploration_settings.rds"))
  invisible(list(regions = valid, count_distribution = counts, relations = relations, overlap = overlap,
    complex_cases = complex, changed_lead_tss = changed, tss_summary = tss_summary, P_counts = p_counts, P_tss = p_tss))
}
