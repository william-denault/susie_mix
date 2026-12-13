# Plot-only TSS helpers. Read compact agreement output and its frozen gene
# annotations; never reopen model fits or change the running 07 checkpoints.
sem_tss_plot_options <- function(bin_width_kb, xlim_kb, purity_threshold) {
  if (!is.numeric(bin_width_kb) || length(bin_width_kb) != 1L ||
      !is.finite(bin_width_kb) || bin_width_kb <= 0)
    stop("tss_bin_width_kb must be one positive number.")
  if (!is.numeric(xlim_kb) || length(xlim_kb) != 2L ||
      any(!is.finite(xlim_kb)) || xlim_kb[1] >= xlim_kb[2])
    stop("tss_xlim_kb must be two increasing finite numbers.")
  if (!is.numeric(purity_threshold) || length(purity_threshold) != 1L ||
      !is.finite(purity_threshold) || purity_threshold < 0 || purity_threshold > 1)
    stop("tss_purity_threshold must be between 0 and 1.")
}

sem_tss_proportion_bins <- function(values, bin_width_kb = 25, xlim_kb = c(-500, 500)) {
  sem_tss_plot_options(bin_width_kb, xlim_kb, .5)
  values <- lapply(values, function(x) x[is.finite(x)])
  # Bin centres include zero: with 25 kb bins, the central bin is [-12.5, 12.5).
  ids <- lapply(values, function(x) floor(x / bin_width_kb + .5))
  limits <- range(c(floor(xlim_kb / bin_width_kb), ceiling(xlim_kb / bin_width_kb), unlist(ids)))
  if (diff(limits) > 100000) stop("Too many TSS bins; increase tss_bin_width_kb or check distance units.")
  grid <- seq(limits[1], limits[2])
  sem_bind(lapply(names(values), function(model) {
    n <- length(values[[model]])
    counts <- tabulate(match(ids[[model]], grid), nbins = length(grid))
    data.frame(model = model, distance_kb = grid * bin_width_kb,
      bin_left_kb = (grid - .5) * bin_width_kb, bin_right_kb = (grid + .5) * bin_width_kb,
      n_leads = counts, denominator = n, proportion = if (n) counts / n else NA_real_,
      n_outside_view = sum(values[[model]] < xlim_kb[1] | values[[model]] > xlim_kb[2]))
  }))
}

sem_tss_proportion_plot <- function(bins, title, cohort, bin_width_kb, xlim_kb) {
  models <- c("SuSiE 1.0", "SuSiE slider")
  n <- vapply(models, function(model) {
    z <- bins$denominator[bins$model == model]; if (length(z)) z[1] else 0
  }, numeric(1))
  p <- ggplot2::ggplot(bins, ggplot2::aes(distance_kb, proportion, colour = model, linetype = model)) +
    ggplot2::geom_line(linewidth = .85, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = c(`SuSiE 1.0` = "#E68613", `SuSiE slider` = "#00A6D6"),
      breaks = models, labels = paste0(models, " (n = ", format(n, trim = TRUE, big.mark = ","), ")"), drop = FALSE) +
    ggplot2::scale_linetype_manual(values = c(`SuSiE 1.0` = "dashed", `SuSiE slider` = "solid"),
      breaks = models, labels = paste0(models, " (n = ", format(n, trim = TRUE, big.mark = ","), ")"), drop = FALSE) +
    ggplot2::scale_y_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, .06))) +
    ggplot2::coord_cartesian(xlim = xlim_kb) + ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(legend.position = "top", legend.justification = "left",
      plot.title = ggplot2::element_text(face = "bold"), plot.subtitle = ggplot2::element_text(size = 10)) +
    ggplot2::labs(x = "Distance to TSS (kb)", y = "Proportion of lead SNPs", colour = NULL, linetype = NULL,
      title = title, subtitle = paste0(cohort, "; ", bin_width_kb, " kb bins\nNegative: upstream; positive: downstream (gene strand)"))
  if (!any(n > 0)) p <- p + ggplot2::annotate("text", x = mean(xlim_kb), y = .5, label = "No eligible lead SNPs with valid TSS distances")
  if (any(bins$n_outside_view > 0)) p <- p + ggplot2::labs(caption = "Leads outside the displayed range remain in the denominator.")
  p
}

sem_tss_plot_annotations <- function(s, result, genes) {
  path <- sem_manifest_path(s, "agreement")
  out <- list()
  if (file.exists(path)) {
    manifest <- readRDS(path)
    if (!identical(manifest$identity, sem_stage_identity(s, "agreement")))
      stop("Agreement checkpoint settings differ; restore the settings used by 07.")
    task_genes <- vapply(manifest$tasks, function(task) task$gene, character(1))
    keep <- task_genes %in% genes
    out <- setNames(lapply(manifest$tasks[keep], function(task) task$signature$upstream$annotation), task_genes[keep])
    out <- Filter(function(a) !is.null(a), out)
  }
  missing <- setdiff(genes, names(out))
  if (length(missing)) {
    # Standalone exported summaries may have been copied without checkpoints.
    # Fall back to the annotation configuration recorded by 07, not a new fit.
    settings <- result$metadata$settings
    if (is.null(settings)) settings <- s
    annotations <- sem_agreement_annotations(settings)
    for (gene in missing) out[[gene]] <- sem_agreement_tss(gene, settings, annotations)
  }
  out
}

sem_all_cs_tss <- function(s, result, regions, purity_threshold = .5) {
  empty <- data.frame(gene = character(), tissue = character(), model = character(), cs = character(),
    purity = numeric(), lead_snp = character(), purity_pass = logical(), tss_signed_bp = numeric(),
    tss_absolute_bp = numeric(), tss_status = character(), included = logical())
  cs <- result$cs
  if (!NROW(cs)) return(empty)
  keys <- paste(regions$gene, regions$tissue, sep = "\r")
  cs <- cs[paste(cs$gene, cs$tissue, sep = "\r") %in% keys,
    c("gene", "tissue", "model", "cs", "purity", "lead_snp"), drop = FALSE]
  if (!nrow(cs)) return(empty)
  cs$purity_pass <- is.finite(cs$purity) & cs$purity > purity_threshold
  cs$tss_signed_bp <- cs$tss_absolute_bp <- NA_real_
  cs$tss_status <- ifelse(is.finite(cs$purity), "purity_filtered", "purity_missing")
  by_gene <- split(which(cs$purity_pass), cs$gene[cs$purity_pass])
  genes <- names(by_gene)
  annotations <- sem_tss_plot_annotations(s, result, genes)
  region_index <- setNames(match(genes, regions$gene), genes)
  for (gene in genes) {
    a <- annotations[[gene]]
    # Prevent a changed fallback GTF/manifest from silently changing the TSS
    # relative to the already saved agreement rows.
    expected <- regions[region_index[[gene]], , drop = FALSE]
    if (!identical(a$status, as.character(expected$annotation_status)) ||
        (a$status == "ok" && (!isTRUE(a$tss == expected$tss) || !isTRUE(a$strand == expected$strand))))
      a$status <- "annotation_mismatch"
    ii <- by_gene[[gene]]
    for (i in ii) {
      distance <- sem_tss_distance(cs$lead_snp[i], a)
      cs$tss_signed_bp[i] <- distance$signed_bp; cs$tss_absolute_bp[i] <- distance$absolute_bp
      cs$tss_status[i] <- distance$status
    }
  }
  cs$included <- cs$purity_pass & cs$tss_status == "ok" & is.finite(cs$tss_signed_bp)
  cs
}
