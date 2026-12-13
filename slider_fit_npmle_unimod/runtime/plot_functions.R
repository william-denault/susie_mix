# Move legacy RDS outputs out of plot/, preserving relative paths and conflicts.
# New R objects are written to the sibling plot_data/ directory.
sem_prepare_plot_storage <- function(s) {
  plot_root <- normalizePath(s$plot_dir, winslash = "/", mustWork = FALSE)
  expected <- normalizePath(file.path(s$output_dir, "plot"), winslash = "/", mustWork = FALSE)
  if (!identical(plot_root, expected)) stop("Plot cleanup is restricted to output_dir/plot.")
  data_root <- file.path(s$output_dir, "plot_data")
  dir.create(data_root, recursive = TRUE, showWarnings = FALSE)
  data_root <- normalizePath(data_root, winslash = "/", mustWork = TRUE)
  paths <- list.files(plot_root, pattern = "\\.rds$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  for (path in paths) {
    path <- normalizePath(path, winslash = "/", mustWork = TRUE)
    if (!startsWith(path, paste0(plot_root, "/"))) stop("RDS source is outside the plot directory.")
    relative <- substring(path, nchar(plot_root) + 2L)
    destination <- file.path(data_root, relative)
    dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
    destination <- normalizePath(destination, winslash = "/", mustWork = FALSE)
    if (!startsWith(destination, paste0(data_root, "/"))) stop("RDS destination is outside plot_data.")
    if (file.exists(destination)) {
      stem <- tools::file_path_sans_ext(destination); i <- 1L
      repeat {
        destination <- paste0(stem, "_from_plot_", i, ".rds")
        if (!file.exists(destination)) break
        i <- i + 1L
      }
    }
    if (!file.rename(path, destination)) stop("Cannot move plot RDS: ", path)
  }
  if (length(paths)) message("Moved ", length(paths), " RDS file(s) from plot/ to ", data_root)
  invisible(data_root)
}

sem_delta_scale <- function(na_colour = "black") ggplot2::scale_fill_gradient2(
  low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1),
  na.value = na_colour, name = "Slider delta")

sem_pip_ymax <- function(tab, column = "pip") {
  pip <- tab[[column]][tab$model %in% c("SuSiE 1.0", "SuSiE slider")]
  if (!length(pip) || any(!is.finite(pip)) || any(pip < 0 | pip > 1)) stop("Invalid marginal PIPs for plotting.")
  # A panel with no retained components has zero PIPs; keep its axis readable.
  if (max(pip) > 0) max(pip) else .01
}

sem_plot_pip <- function(tab, model, threshold = 0.10, xlim = NULL, ymax = NULL, n_cs = NULL) {
  d <- tab[tab$model == model, , drop = FALSE]
  if (!nrow(d) || any(!is.finite(d$position))) stop("Cannot parse SNP coordinates for a PIP panel.")
  if (!"pip_cs_pruned" %in% names(d)) stop("CS-pruned PIPs are missing; load them from the original fits before plotting.")
  panel_ymax <- sem_pip_ymax(d, "pip_cs_pruned")
  if (is.null(ymax)) ymax <- panel_ymax
  is_slider <- identical(model, "SuSiE slider")
  d$significant <- is.finite(d$lfsr) & d$lfsr < threshold
  # Every SNP occurs once. CS assignment is max alpha among its containing CSs.
  d$point_fill <- ifelse(d$significant, d$delta_mean, NA_real_)
  label <- d[!is.na(d$cs), , drop = FALSE]
  cs_levels <- unique(as.character(label$cs[order(label$component)]))
  # Match the first colours of susieR::susie_plot's credible-set outlines.
  cs_colours <- setNames(rep(c("dodgerblue2", "green4", "#6A3D9A", "#FF7F00", "gold1", "skyblue2"),
                            length.out = length(cs_levels)), cs_levels)
  if (nrow(label)) label <- do.call(rbind, lapply(split(label, label$cs), function(z) z[which.max(z$alpha), , drop = FALSE]))
  p <- ggplot2::ggplot(d, ggplot2::aes(position / 1e6, pip_cs_pruned))
  if (is_slider) {
    p <- p + ggplot2::geom_point(ggplot2::aes(fill = point_fill), colour = "black", shape = 21, size = 2.1, stroke = 0.15) +
      sem_delta_scale()
  } else p <- p + ggplot2::geom_point(colour = "black", shape = 16, size = 2.1)
  if (length(cs_levels)) p <- p +
    ggplot2::geom_point(data = d[!is.na(d$cs), , drop = FALSE], ggplot2::aes(colour = cs),
                        shape = 1, size = 3.5, stroke = 1) +
    ggplot2::scale_colour_manual(values = cs_colours, breaks = cs_levels, name = "Credible set")
  p <- p +
    ggplot2::scale_y_continuous(limits = c(0, ymax), expand = ggplot2::expansion(mult = c(.02, .12)),
      breaks = function(limits) { ticks <- pretty(c(0, ymax), n = 4); ticks[ticks >= 0 & ticks <= ymax] }) +
    ggplot2::labs(title = if (is.null(n_cs)) model else paste0(model, ": ", n_cs, " credible set", if (n_cs == 1) "" else "s"),
      x = "Genomic position (Mb)", y = "CS-pruned PIP",
      subtitle = if (is_slider) paste0("Dot colour: delta lfsr < ", threshold, "; black otherwise") else NULL) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", hjust = .5, size = 13),
      plot.subtitle = ggplot2::element_text(hjust = .5, size = 10),
      legend.position = "bottom", legend.box = "horizontal", legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.text = ggplot2::element_text(size = 9), legend.title = ggplot2::element_text(size = 10)) +
    ggplot2::guides(colour = "none",
                    fill = ggplot2::guide_colourbar(barwidth = grid::unit(3.5, "cm"), barheight = grid::unit(.22, "cm"),
                      title.position = "top", title.hjust = .5))
  if (nrow(label)) p <- p + ggplot2::geom_text(data = label, ggplot2::aes(label = cs), vjust = -0.8, size = 3)
  if (!is.null(xlim)) p <- p + ggplot2::coord_cartesian(xlim = xlim)
  p
}

sem_align_pip_panels <- function(plots) {
  grobs <- lapply(plots, ggplot2::ggplotGrob)
  widths <- do.call(grid::unit.pmax, lapply(grobs, `[[`, "widths"))
  heights <- do.call(grid::unit.pmax, lapply(grobs, `[[`, "heights"))
  lapply(grobs, function(g) { g$widths <- widths; g$heights <- heights; g })
}

sem_expression_plot <- function(g, y, title, snp, adjusted = FALSE, ylim = NULL) {
  if (length(g) != length(y) || any(!is.finite(y)) || any(!g %in% 0:2)) stop("Invalid expression panel data.")
  d <- data.frame(genotype = factor(g, levels = 0:2), expression = y)
  counts <- table(d$genotype)
  p <- ggplot2::ggplot(d, ggplot2::aes(genotype, expression)) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = genotype), outlier.shape = NA,
                          colour = "#254E70", width = 0.65, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = c(`0` = "#DCEAF7", `1` = "#91BCE2", `2` = "#4C78A8"), drop = FALSE) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.16, height = 0, seed = 1),
                        shape = 21, size = 1.1, stroke = 0.25, alpha = 0.5, fill = "white") +
    ggplot2::stat_summary(fun = mean, geom = "point", shape = 23, size = 2.8, fill = "#F28E2B", colour = "#7F2704") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey75", linetype = "dotted", linewidth = .4) +
    ggplot2::scale_x_discrete(drop = FALSE, labels = paste0(0:2, "\n(n = ", counts, ")")) +
    ggplot2::labs(title = title, x = paste0("Minor-allele genotype: ", snp),
      y = if (adjusted) "Conditional normalized gene expression" else "Normalized gene expression") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), plot.title = ggplot2::element_text(size = 10, face = "bold", hjust = .5))
  if (!is.null(ylim)) p <- p + ggplot2::coord_cartesian(ylim = ylim)
  p
}

sem_closest_lead <- function(additive_lead, slider_leads) {
  distances <- vapply(slider_leads$lead_snp, function(snp) sem_distance(additive_lead, snp), numeric(1))
  closest <- if (any(is.finite(distances))) which.min(replace(distances, !is.finite(distances), Inf)) else NA_integer_
  list(distance_bp = if (is.na(closest)) NA_real_ else distances[closest],
       slider_cs = if (is.na(closest)) NA_character_ else as.character(slider_leads$cs[closest]),
       slider_snp = if (is.na(closest)) NA_character_ else as.character(slider_leads$lead_snp[closest]))
}

sem_case_plot_distances <- function(cases) {
  if (!nrow(cases)) return(cases)
  snp_fields <- grep("^slider[0-9]+_lead_snp$", names(cases), value = TRUE)
  cs_fields <- sub("_lead_snp$", "_cs", snp_fields)
  closest <- lapply(seq_len(nrow(cases)), function(i) {
    snps <- as.character(unlist(cases[i, snp_fields, drop = FALSE], use.names = FALSE))
    labels <- as.character(unlist(cases[i, cs_fields, drop = FALSE], use.names = FALSE))
    keep <- !is.na(snps) & nzchar(snps)
    sem_closest_lead(cases$additive_lead_snp[i], data.frame(cs = labels[keep], lead_snp = snps[keep]))
  })
  cases$closest_lead_distance_bp <- vapply(closest, `[[`, numeric(1), "distance_bp")
  cases$closest_slider_cs <- vapply(closest, `[[`, character(1), "slider_cs")
  cases$closest_slider_lead_snp <- vapply(closest, `[[`, character(1), "slider_snp")
  cases
}

sem_case_header <- function(gene, tissue, cache, metric) {
  closest <- sem_closest_lead(cache$additive_lead, cache$slider_leads)
  distance_text <- if (!is.finite(closest$distance_bp)) "Closest lead distance unavailable" else sprintf(
    "Closest lead distance: additive -> %s = %s bp (GRCh38)", closest$slider_cs,
    format(closest$distance_bp, big.mark = ",", scientific = FALSE, trim = TRUE))
  metric_text <- if (is.finite(metric$value)) sprintf("2(log lik slider - log lik additive) = %.2f", metric$value) else
    paste0("2(log lik slider - log lik additive): unavailable (", metric$status, ")")
  note <- "ELBO + sum(KL) metric; positive favours slider; no calibrated p-value"
  if (identical(metric$sample_check, "counts_match_ids_unavailable")) note <- paste0(note, "; baseline sample IDs unavailable")
  gridExtra::arrangeGrob(
    grid::textGrob(paste(gene, "-", tissue), gp = grid::gpar(fontsize = 15, fontface = "bold")),
    grid::textGrob(paste("Additive lead:", cache$additive_lead), gp = grid::gpar(fontsize = 10)),
    grid::textGrob(distance_text, gp = grid::gpar(fontsize = 10)),
    grid::textGrob(metric_text, gp = grid::gpar(fontsize = 11)),
    grid::textGrob(note, gp = grid::gpar(fontsize = 8, col = "grey40")),
    ncol = 1, heights = grid::unit(c(.29, .22, .22, .24, .22), "in"))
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
sem_joint_plot <- function(pair,tissue_x,tissue_y,bins=35L) {
  if(!nrow(pair))return(ggplot2::ggplot()+ggplot2::theme_void()+ggplot2::labs(title="No eligible SNP pairs"))
  pair$significance<-ifelse(!is.finite(pair$lfsr_x)|!is.finite(pair$lfsr_y),"Unavailable",ifelse(pair$lfsr_x<.05 & pair$lfsr_y<.05,"Both",ifelse(pair$lfsr_x<.05,"X only",ifelse(pair$lfsr_y<.05,"Y only","Neither"))))
  ggplot2::ggplot(pair,ggplot2::aes(delta_mean_x,delta_mean_y,color=significance))+
    ggplot2::geom_point(size=.8,alpha=.65)+ggplot2::scale_color_manual(values=c("X only"="#2166AC","Y only"="#D73027","Both"="#1A9850","Neither"="grey75","Unavailable"="grey30"))+
    ggplot2::geom_hline(yintercept=0,colour="grey60",linetype=2)+ggplot2::geom_vline(xintercept=0,colour="grey60",linetype=2)+
    ggplot2::coord_fixed(xlim=c(-1,1),ylim=c(-1,1))+ggplot2::theme_bw()+
    ggplot2::labs(title=paste(tissue_x,"vs",tissue_y),x=paste(tissue_x,"posterior delta"),y=paste(tissue_y,"posterior delta"),color="lfsr < 0.05")
}

sem_distance_plots <- function(cases, s, progress = NULL) {
  cases <- sem_case_plot_distances(cases)
  d <- if (nrow(cases)) cases[which(cases$case_type == "one_cs_delta"), , drop = FALSE] else data.frame()
  output <- file.path(s$plot_dir, "one_cs_delta")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  if (!nrow(d)) { sem_write(data.frame(), file.path(output, "lead_distance_summary.csv")); return(invisible(NULL)) }
  d$delta_sign <- ifelse(d$slider1_lead_delta_mean < 0, "Negative", ifelse(d$slider1_lead_delta_mean > 0, "Positive", "Zero"))
  d$distance_kb <- d$closest_lead_distance_bp / 1000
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
