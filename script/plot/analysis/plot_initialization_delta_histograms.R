# Open in RStudio, edit SETTINGS below, and click Source.
# To load only the function: options(slider_histograms.run = FALSE).

plot_delta_histograms <- function(summary, lead_type = c("add", "slider"),
                                  p_cutoff = NULL, binwidth = 0.1, ncol = 4L) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Install ggplot2 first: install.packages('ggplot2')")
  lead_type <- match.arg(lead_type)
  d <- as.data.frame(summary)
  required <- c("gene", "tissue", "lead_type", "p_additive", "posterior_mean_slider")
  if (!all(required %in% names(d))) stop("Expected the lead_snps_all summary columns.")
  if (!is.null(p_cutoff) && (length(p_cutoff) != 1L || !is.finite(p_cutoff) ||
                            p_cutoff <= 0 || p_cutoff > 1))
    stop("p_cutoff must be NULL or a number in (0, 1].")
  stopifnot(length(binwidth) == 1L, is.finite(binwidth), binwidth > 0, binwidth <= 2,
            length(ncol) == 1L, is.finite(ncol), ncol >= 1, ncol == as.integer(ncol))

  d <- d[which(d$lead_type == lead_type & !is.na(d$tissue)), , drop = FALSE]
  tissues <- sort(unique(as.character(d$tissue)))
  d <- d[which(is.finite(d$posterior_mean_slider)), , drop = FALSE]
  if (!length(tissues) || !nrow(d))
    stop("No usable slider estimates for this lead type. Check that the summary is from the repaired scan.")
  if (any(abs(d$posterior_mean_slider) > 1 + 1e-10))
    stop("Slider estimates outside [-1, 1].")
  if (!is.null(p_cutoff))
    d <- d[which(is.finite(d$p_additive) & d$p_additive < p_cutoff), , drop = FALSE]
  d$tissue <- factor(d$tissue, levels = tissues)
  counts <- table(d$tissue)
  labels <- setNames(paste0(tissues, "\n(n = ", as.integer(counts), ")"), tissues)
  panels <- data.frame(tissue = factor(tissues, levels = tissues), x = 0, y = 0)
  title <- if (lead_type == "add") "Lead SNP: smallest additive p-value" else
    "Lead SNP: largest uniform-prior slider Bayes factor"
  subtitle <- if (is.null(p_cutoff)) "All available estimates; no p-value filtering" else
    paste0("Selected SNP's additive p-value < ", format(p_cutoff, scientific = TRUE))
  colour <- c(add = "#2563EB", slider = "#DC5A33")[[lead_type]]

  ggplot2::ggplot(d, ggplot2::aes(x = posterior_mean_slider)) +
    ggplot2::geom_blank(data = panels, ggplot2::aes(x = x, y = y), inherit.aes = FALSE) +
    ggplot2::geom_histogram(binwidth = binwidth, center = 0,
                           fill = colour, colour = "white", linewidth = 0.2) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey35", linewidth = 0.3) +
    ggplot2::facet_wrap(~ tissue, ncol = min(ncol, length(tissues)), scales = "free_y",
                        drop = FALSE, labeller = ggplot2::as_labeller(labels)) +
    ggplot2::scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1)) +
    ggplot2::coord_cartesian(xlim = c(-1 - binwidth/2, 1 + binwidth/2)) +
    ggplot2::labs(title = title, subtitle = subtitle, x = "Posterior mean slider (delta)",
                  y = "Number of genes",
                  caption = "Delta: -1 = recessive; 0 = additive; +1 = dominant (globally minor allele coding).") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(fill = "grey95", colour = "grey80"),
                   strip.text = ggplot2::element_text(size = 9),
                   plot.title = ggplot2::element_text(face = "bold"),
                   plot.caption = ggplot2::element_text(hjust = 0))
}

if (isTRUE(getOption("slider_histograms.run", TRUE))) {
  # SETTINGS ---------------------------------------------------------------
  root <- "/project2/mstephens/wdenault/susie_mix/initialization_attempt/repair_memory_2026-11-18"
  report <- "full"    # Use "smoke" to view the three test genes.
  p_cutoff <- NULL    # All available rows. Change to 1e-6, 1e-8, etc.
  binwidth <- 0.1
  facet_columns <- 4L
  save_plots <- TRUE

  summary_file <- file.path(root, "reports", report, "summary", "lead_snps_all.rds")
  if (!file.exists(summary_file))
    stop("Summary not found: ", summary_file,
         "\nThe full summary is generated after the scan finishes; use report='smoke' for the test genes.")
  lead_summary <- readRDS(summary_file)

  plot_add <- plot_delta_histograms(lead_summary, "add", p_cutoff, binwidth, facet_columns)
  plot_slider <- plot_delta_histograms(lead_summary, "slider", p_cutoff, binwidth, facet_columns)
  print(plot_add)
  print(plot_slider)  # RStudio's plot-history arrows show both plots.

  if (save_plots) {
    filter_tag <- if (is.null(p_cutoff)) "unfiltered" else paste0("p_lt_", format(p_cutoff, scientific = TRUE))
    outdir <- file.path(dirname(summary_file), paste0("delta_histograms_", filter_tag))
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    ntissues <- length(unique(as.character(lead_summary$tissue[!is.na(lead_summary$tissue)])))
    height <- max(4.5, 2.1 * ceiling(ntissues / facet_columns) + 1.5)
    for (type in c("add", "slider")) {
      p <- if (type == "add") plot_add else plot_slider
      ggplot2::ggsave(file.path(outdir, paste0(type, "_delta_histograms.pdf")), p,
                      width = 14, height = height, units = "in", limitsize = FALSE)
      ggplot2::ggsave(file.path(outdir, paste0(type, "_delta_histograms.png")), p,
                      width = 14, height = height, units = "in", dpi = 160, limitsize = FALSE)
    }
    message("Saved histograms in: ", outdir)
  }
}
