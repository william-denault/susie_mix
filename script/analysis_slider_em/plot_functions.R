sem_delta_scale <- function(na_colour = "black") ggplot2::scale_fill_gradient2(
  low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1),
  na.value = na_colour, name = "Slider delta")

sem_plot_pip <- function(tab, model, threshold = 0.05, xlim = NULL) {
  d <- tab[tab$model == model, , drop = FALSE]
  if (!nrow(d) || any(!is.finite(d$position))) stop("Cannot parse SNP coordinates for a PIP panel.")
  d$significant <- is.finite(d$lfsr) & d$lfsr < threshold
  # Every SNP occurs once. CS assignment is max alpha among its containing CSs.
  d$point_fill <- ifelse(d$significant, d$delta_mean, NA_real_)
  label <- d[!is.na(d$cs), , drop = FALSE]
  if (nrow(label)) label <- do.call(rbind, lapply(split(label, label$cs), function(z) z[which.max(z$alpha), , drop = FALSE]))
  p <- ggplot2::ggplot(d, ggplot2::aes(position / 1e6, pip)) +
    ggplot2::geom_point(ggplot2::aes(fill = point_fill), colour = "black", shape = 21, size = 1.8, stroke = 0.3) +
    sem_delta_scale() +
    ggplot2::scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.25)) +
    ggplot2::labs(title = model, x = "Genomic position (Mb)", y = "Marginal SNP PIP",
      subtitle = paste0("Gradient: slider delta lfsr < ", threshold, "; solid black: otherwise")) + ggplot2::theme_bw(base_size = 11)
  if (nrow(label)) p <- p + ggplot2::geom_text(data = label, ggplot2::aes(label = cs), vjust = -0.8, size = 3)
  if (!is.null(xlim)) p <- p + ggplot2::coord_cartesian(xlim = xlim)
  p
}

sem_expression_plot <- function(g, y, title, snp, adjusted = FALSE) {
  if (length(g) != length(y) || any(!is.finite(y)) || any(!g %in% 0:2)) stop("Invalid expression panel data.")
  d <- data.frame(genotype = factor(g, levels = 0:2), expression = y)
  counts <- table(d$genotype)
  ggplot2::ggplot(d, ggplot2::aes(genotype, expression)) +
    ggplot2::geom_boxplot(outlier.shape = NA, fill = "#DCEAF7", width = 0.65) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.16, height = 0, seed = 1),
                        shape = 21, size = 1.1, stroke = 0.25, alpha = 0.5, fill = "white") +
    ggplot2::stat_summary(fun = mean, geom = "point", shape = 23, size = 2.8, fill = "#F28E2B") +
    ggplot2::scale_x_discrete(drop = FALSE, labels = paste0(0:2, "\n(n = ", counts, ")")) +
    ggplot2::labs(title = title, x = paste0("Observed minor-allele genotype: ", snp),
      y = if (adjusted) "Expression adjusted for the other lead" else "Normalized expression") +
    ggplot2::theme_bw(base_size = 11) + ggplot2::theme(plot.title = ggplot2::element_text(size = 10))
}

sem_tissue_pair <- function(cross, tissue_x, tissue_y, require_significant = "none", threshold = 0.05,
                            seed_in_pair = TRUE) {
  require_significant <- match.arg(require_significant, c("none", "either", "both"))
  d <- cross$results
  if (!nrow(d)) return(data.frame())
  a <- d[d$tissue == tissue_x, , drop = FALSE]; b <- d[d$tissue == tissue_y, , drop = FALSE]
  pair <- merge(a, b, by = c("gene", "snp"), suffixes = c("_x", "_y"), all = TRUE)
  if (seed_in_pair) {
    z <- cross$seeds[cross$seeds$tissue %in% c(tissue_x, tissue_y), c("gene", "lead_snp"), drop = FALSE]
    names(z)[2] <- "snp"
    pair <- merge(pair, unique(z), by = c("gene", "snp"))
  }
  good <- is.finite(pair$delta_mean_x) & is.finite(pair$delta_mean_y)
  sigx <- is.finite(pair$lfsr_x) & pair$lfsr_x < threshold
  sigy <- is.finite(pair$lfsr_y) & pair$lfsr_y < threshold
  if (require_significant == "either") good <- good & (sigx | sigy)
  if (require_significant == "both") good <- good & sigx & sigy
  pair[which(good), , drop = FALSE]
}
sem_joint_plot <- function(pair, tissue_x, tissue_y, bins = 35L) {
  if (!nrow(pair)) return(ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = "No eligible SNP pairs") +
    ggplot2::labs(title = paste(tissue_x, "vs", tissue_y)) + ggplot2::theme_void())
  ggplot2::ggplot(pair, ggplot2::aes(delta_mean_x, delta_mean_y)) +
    ggplot2::geom_bin_2d(bins = bins) + ggplot2::scale_fill_gradient(low = "#DEEBF7", high = "#08519C", name = "Gene/SNPs") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linetype = 2) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60", linetype = 2) +
    ggplot2::coord_fixed(xlim = c(-1, 1), ylim = c(-1, 1)) +
    ggplot2::labs(title = paste(tissue_x, "vs", tissue_y), subtitle = paste(nrow(pair), "unique gene/SNP pairs"),
                  x = paste(tissue_x, "posterior delta"), y = paste(tissue_y, "posterior delta")) + ggplot2::theme_bw()
}

sem_distance_plots <- function(cases, s, progress = NULL) {
  d <- if (nrow(cases)) cases[which(cases$case_type == "one_cs_delta"), , drop = FALSE] else data.frame()
  output <- file.path(s$plot_dir, "one_cs_delta")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  if (!nrow(d)) { sem_write(data.frame(), file.path(output, "lead_distance_summary.csv")); return(invisible(NULL)) }
  d$delta_sign <- ifelse(d$slider1_lead_delta_mean < 0, "Negative", ifelse(d$slider1_lead_delta_mean > 0, "Positive", "Zero"))
  d$distance_kb <- d$distance1_bp / 1000
  stats <- sem_bind(lapply(split(d, d$delta_sign), function(z) {
    distances <- z$distance_kb[is.finite(z$distance_kb)]
    data.frame(delta_sign = z$delta_sign[1], n_cases = nrow(z), n_valid_distances = length(distances),
      n_lfsr_below_threshold = sum(z$slider1_lead_lfsr < s$lfsr_threshold),
      n_forced = sum(z$slider1_lead_delta_forced),
      median_kb = if (length(distances)) median(distances) else NA_real_,
      max_kb = if (length(distances)) max(distances) else NA_real_,
      n_over_10kb = sum(distances > 10), n_over_100kb = sum(distances > 100),
      summary_progress = if (is.null(progress)) NA_character_ else progress)
  }))
  sem_write(d, file.path(output, "lead_distances.csv")); sem_write(stats, file.path(output, "lead_distance_summary.csv"))
  valid <- d[is.finite(d$distance_kb), , drop = FALSE]
  if (!nrow(valid)) return(invisible(stats))
  p <- ggplot2::ggplot(valid, ggplot2::aes(distance_kb, fill = delta_sign)) +
    ggplot2::geom_histogram(bins = 40, show.legend = FALSE) + ggplot2::facet_wrap(~ delta_sign, scales = "free_y") +
    ggplot2::scale_fill_manual(values = c(Negative = "#2166AC", Positive = "#B2182B", Zero = "grey60")) +
    ggplot2::labs(x = "Absolute distance from additive lead to slider lead (kb)", y = "Gene/tissue pairs",
                  title = "Changed single-CS leads, conditional on slider delta sign", caption = progress) + ggplot2::theme_bw()
  ggplot2::ggsave(file.path(output, "lead_distance_by_delta_sign.png"), p, width = 10, height = 5, dpi = 180)
  valid$point_fill <- ifelse(is.finite(valid$slider1_lead_lfsr) & valid$slider1_lead_lfsr < s$lfsr_threshold,
                             valid$slider1_lead_delta_mean, NA_real_)
  q <- ggplot2::ggplot(valid, ggplot2::aes(distance_kb, slider1_lead_pip, fill = point_fill)) +
    ggplot2::geom_point(shape = 21, size = 2) + sem_delta_scale() + ggplot2::facet_wrap(~ delta_sign) +
    ggplot2::labs(x = "Absolute lead distance (kb)", y = "Slider lead PIP", caption = progress) + ggplot2::theme_bw()
  ggplot2::ggsave(file.path(output, "lead_distance_vs_pip.png"), q, width = 10, height = 5, dpi = 180)
  invisible(stats)
}
