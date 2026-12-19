# From the susie_mix root on RCC, using the existing data frame or home cache.
# source("script/analysis/plot_slider_vs_beta.R")
# p <- plot_slider_vs_beta(lead_effects, cutoff = .05)
# print(p)
# ggplot2::ggsave("slider_vs_beta.pdf", p, device = grDevices::cairo_pdf, width = 8, height = 5.5)
# plot_slider_vs_beta(prior = "unimodal", cutoff = .10)
# plot_slider_vs_beta(prior = "npmle", cutoff = .05, by_tissue = TRUE)
# Or make a pooled PDF directly from the matching RCC cache, e.g.
# Rscript --vanilla script/analysis/plot_slider_vs_beta.R unimodal 0.05
#
# One point per reported CS. Both means condition on its lead SNP in the
# same component. Use the lead SNP's delta lfsr, not the CS-level lfsr.
plot_slider_vs_beta <- function(data = NULL, cutoff = .05, prior = NULL,
                                tissues = NULL, by_tissue = FALSE, absolute = FALSE,
                                min_pip = 0, one_cs_only = FALSE, include_forced = FALSE,
                                sex_specific = c("Ovary", "Prostate", "Testis", "Uterus", "Vagina")) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    .libPaths(c(path.expand("~/R/frozen_slider_001_R42"), .libPaths()))
  library(ggplot2)
  stopifnot(length(cutoff) == 1L, is.finite(cutoff), cutoff > 0, cutoff <= 1,
            length(sex_specific) > 0, !anyNA(sex_specific))
  if (!is.null(prior)) prior <- match.arg(prior, c("unimodal", "npmle"))
  if (is.null(data)) {
    if (is.null(prior)) prior <- "unimodal"
    path <- file.path("~", paste0("slider_lead_effects_", prior, ".rds"))
    if (!file.exists(path)) stop("Missing ", path, ". Supply lead_effects instead.")
    data <- readRDS(path)$data
  }
  fields <- c("tissue", "beta", "lead_delta_mean", "lead_delta_forced", "lead_lfsr",
              if (min_pip > 0) "lead_pip", if (one_cs_only) "n_cs")
  if (!all(fields %in% names(data))) stop("Missing ", paste(setdiff(fields, names(data)), collapse = ", "))
  d <- as.data.frame(data)
  if (anyNA(d$tissue) || anyNA(d$lead_delta_forced)) stop("Missing tissue or forced-zero indicator.")
  if (!is.null(tissues)) {
    if (!all(tissues %in% d$tissue)) stop("Unknown tissue. Check the names in data$tissue.")
    d <- d[d$tissue %in% tissues, ]
  }
  if (one_cs_only) d <- d[which(d$n_cs == 1), ]
  if (min_pip > 0) d <- d[which(d$lead_pip >= min_pip), ]
  if (!include_forced) d <- d[!d$lead_delta_forced, ]
  if (!nrow(d)) stop("No leads remain after filtering.")
  if (any(!is.finite(d$beta)) || any(!is.finite(d$lead_delta_mean)) ||
      any(!is.finite(d$lead_lfsr[!d$lead_delta_forced])))
    stop("Incomplete lead cache. Check beta, lead_delta_mean and lead_lfsr.")

  d$effect <- if (absolute) abs(d$beta) else d$beta
  d$called <- !d$lead_delta_forced & d$lead_lfsr < cutoff
  d$sex_specific <- d$tissue %in% sex_specific
  d$group <- factor(ifelse(!d$called, "background", ifelse(d$sex_specific, "sex", "other")),
                    levels = c("background", "other", "sex"))
  d <- d[order(d$group), ]  # Draw the highlighted triangles last.

  count <- function(n) format(n, big.mark = ",", trim = TRUE)
  subtitle <- paste0(if (!is.null(prior)) paste0(c(unimodal = "Unimodal", npmle = "NPMLE")[prior], " prior   |   "),
                     count(nrow(d)), " CS leads   |   ", count(sum(d$called)),
                     " calls at slider lfsr < ", format(cutoff, nsmall = 2))
  caption <- paste0("Sex-specific tissues include ", paste(tolower(sex_specific), collapse = ", "), ".")
  if (!absolute && any(d$called)) {
    # Count strictly opposite signs only. Zero estimates have no direction.
    signed <- d$called & d$beta != 0 & d$lead_delta_mean != 0
    opposite <- sign(d$beta) != sign(d$lead_delta_mean)
    ratio <- function(k, label) {
      use <- signed & k
      if (any(use)) paste0(count(sum(opposite[use])), "/", count(sum(use)), " ", label)
    }
    parts <- c(ratio(d$sex_specific, "in sex-specific tissues"),
               ratio(!d$sex_specific, "in other tissues"))
    if (length(parts)) caption <- paste0("Calls with opposite signs   ", paste(parts, collapse = "   |   "),
                                         "\n", caption)
  }

  ink <- "#132C3D"
  colours <- c(background = "#8294A1", other = "#046B75", sex = "#C24B12")
  labels <- c(background = "Uncalled leads", other = "Calls in other tissues", sex = "Calls in sex-specific tissues")
  title <- "Slider and allelic effects at lead SNPs"
  if (!by_tissue && !is.null(tissues)) title <- paste(title, "in", paste(tissues, collapse = ", "))
  p <- ggplot(d, aes(lead_delta_mean, effect)) +
    geom_hline(yintercept = 0, colour = "#AAB9C1", linetype = 2) +
    geom_vline(xintercept = 0, colour = "#AAB9C1", linetype = 2) +
    geom_point(aes(colour = group, shape = group, alpha = group, size = group), stroke = 0) +
    scale_colour_manual(NULL, values = colours, labels = labels) +
    scale_shape_manual(NULL, values = c(background = 16, other = 16, sex = 17), labels = labels) +
    scale_alpha_manual(values = c(background = .16, other = .66, sex = .95), guide = "none") +
    scale_size_manual(values = c(background = 1.3, other = 1.7, sex = 2.7) * if (by_tissue) .65 else 1,
                      guide = "none") +
    guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3))) +
    scale_x_continuous(breaks = if (by_tissue) -1:1 else seq(-1, 1, .5)) +
    coord_cartesian(xlim = c(-1, 1)) +
    labs(title = title, subtitle = subtitle, caption = caption,
         x = expression("Posterior mean slider " * delta),
         y = if (absolute) expression("Absolute conditional effect " * abs(beta))
             else expression("Conditional effect " * beta)) +
    theme_classic(base_size = 11) +
    theme(text = element_text(colour = ink), axis.text = element_text(colour = ink),
          plot.title = element_text(face = "bold"), plot.caption = element_text(hjust = 0, lineheight = 1.15),
          legend.position = "bottom", strip.background = element_blank(), strip.text = element_text(face = "bold"))
  if (by_tissue) p <- p + facet_wrap(~ tissue, labeller = label_wrap_gen(width = 16))
  p
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  prior <- if (length(args)) args[1] else "unimodal"
  cutoff <- if (length(args) > 1L) as.numeric(args[2]) else .05
  p <- plot_slider_vs_beta(prior = prior, cutoff = cutoff)
  dir.create("output/slider_vs_beta", recursive = TRUE, showWarnings = FALSE)
  path <- file.path("output/slider_vs_beta",
                    paste0("slider_vs_beta_", prior, "_", format(cutoff, nsmall = 2), ".pdf"))
  device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(path, p, device = device, width = 8, height = 5.5, bg = "white")
  message("Saved ", path)
}
