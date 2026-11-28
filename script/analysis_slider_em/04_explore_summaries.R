# Editable RStudio playground. Accepts completed or partial summaries.
slider_cli_args <- if (sys.nframe() == 0L) commandArgs(TRUE) else character()
slider_project <- if (length(slider_cli_args)) slider_cli_args[1] else Sys.getenv("SUSIE_MIX_PROJECT_DIR",
  if (dir.exists("script/analysis_slider_em")) getwd() else "/project2/mstephens/wdenault/susie_mix")
slider_analysis_dir <- file.path(slider_project, "script/analysis_slider_em")
source(file.path(slider_analysis_dir, "bootstrap.R"), local = TRUE)
source(file.path(slider_analysis_dir, "plot_functions.R"), local = TRUE)
library(ggplot2)

# Play with these filters; the saved summaries always retain forced SNPs.
exclude_forced <- FALSE
high_purity_only <- FALSE
keep_tissues <- NULL                        # e.g. c("Liver", "Blood") -- use exact saved names.
joint_significance <- "none"               # "none", "either", "both": lfsr < threshold.
joint_seed_in_pair <- TRUE                  # FALSE allows seeds discovered only in a third tissue.
joint_min_target_purity <- NULL             # NULL accepts any reported target CS.
write_all_tissue_pairs <- TRUE              # Export every unordered pair among keep_tissues (NULL = all).
write_pair_pngs <- TRUE                     # Also save joint_delta_<tissue1>_vs_<tissue2>.png.
threshold <- slider_context$lfsr_threshold

delta_summary <- sem_load_summary(slider_context, "delta_summary")
cross_tissue_summary <- sem_load_summary(slider_context, "cross_tissue_summary", required = FALSE)
comparison_summary <- sem_load_summary(slider_context, "comparison_summary", required = FALSE)
delta_progress <- sem_progress_label(delta_summary)
joint_progress <- sem_progress_label(cross_tissue_summary)
comparison_progress <- sem_progress_label(comparison_summary)
message("Delta: ", delta_progress, "\nCross tissue: ", joint_progress, "\nComparisons: ", comparison_progress)
results <- delta_summary$results
if (!nrow(results)) stop("No CSs in the summary; inspect delta_fit_audit.csv and delta_errors.csv.")
if (nrow(delta_summary$errors)) warning("Summary contains errors; inspect delta_errors.csv.")
if (exclude_forced) results <- results[!results$lead_delta_forced, , drop = FALSE]
if (high_purity_only) results <- results[results$high_purity, , drop = FALSE]
if (!is.null(keep_tissues)) results <- results[results$tissue %in% keep_tissues, , drop = FALSE]
if (!nrow(results)) stop("No CSs remain after your visualization filters.")
dir.create(slider_context$plot_dir, recursive = TRUE, showWarnings = FALSE)

# Counts and fractions with explicit denominators, separately for CS and lead lfsr.
lfsr_counts <- sem_bind(lapply(split(results, results$tissue), function(d) data.frame(
  tissue = d$tissue[1], n_cs = nrow(d), n_forced_leads = sum(d$lead_delta_forced),
  n_cs_lfsr = sum(d$cs_lfsr < threshold), fraction_cs_lfsr = mean(d$cs_lfsr < threshold),
  n_lead_lfsr = sum(d$lead_lfsr < threshold), fraction_lead_lfsr = mean(d$lead_lfsr < threshold),
  summary_progress = delta_progress)))
print(lfsr_counts)
sem_write(lfsr_counts, file.path(slider_context$plot_dir, "lfsr_counts_by_tissue.csv"))

delta_long <- rbind(data.frame(tissue = results$tissue, delta = results$lead_delta_mean,
                               lfsr = results$lead_lfsr, level = "Lead SNP"),
                    data.frame(tissue = results$tissue, delta = results$cs_delta_mean,
                               lfsr = results$cs_lfsr, level = "Credible set"))
delta_long$significance <- ifelse(delta_long$lfsr < threshold, "Below threshold", "At/above threshold")
P1 <- ggplot(delta_long, aes(delta, fill = significance)) +
  geom_histogram(binwidth = 0.025, boundary = 0, position = "stack") + facet_wrap(~ level) +
  scale_fill_manual(values = c("Below threshold" = "#2166AC", "At/above threshold" = "grey75")) +
  geom_vline(xintercept = 0, linetype = 2) + theme_bw() +
  labs(x = "Posterior mean delta", y = "CSs", fill = paste0("lfsr < ", threshold), title = "Slider posterior distributions",
       caption = delta_progress)
print(P1)
ggsave(file.path(slider_context$plot_dir, "delta_distributions.png"), P1, width = 10, height = 5, dpi = 180)

# Facet histograms work even for a tissue with only one CS.
P2 <- ggplot(delta_long, aes(delta, fill = significance)) + geom_histogram(binwidth = 0.05, boundary = 0) +
  facet_grid(tissue ~ level, scales = "free_y") +
  scale_fill_manual(values = c("Below threshold" = "#2166AC", "At/above threshold" = "grey75")) +
  geom_vline(xintercept = 0, linetype = 2) + theme_bw() + labs(x = "Posterior mean delta", y = "CSs", caption = delta_progress)
print(P2)
ggsave(file.path(slider_context$plot_dir, "delta_by_tissue.png"), P2, width = 10,
       height = max(5, length(unique(results$tissue)) * 1.15), limitsize = FALSE, dpi = 130)

# Optional density version, like the old script: tissue black, pooled red.
density_data <- delta_long[ave(delta_long$delta, interaction(delta_long$tissue, delta_long$level), FUN = length) >= 2, ]
P_density <- ggplot(density_data, aes(delta)) + geom_density() +
  geom_density(data = delta_long[, c("delta", "level")], colour = "red") +
  facet_grid(tissue ~ level, scales = "free_y") + theme_bw() + labs(x = "Posterior mean delta", caption = delta_progress)

# Cross-tissue values already use NA for forced SNPs and SNPs outside all CSs.
joint <- if (is.null(cross_tissue_summary)) list(results = data.frame(), seeds = data.frame()) else cross_tissue_summary
if (!is.null(joint_min_target_purity) && nrow(joint$results)) {
  bad <- !is.finite(joint$results$purity) | joint$results$purity < joint_min_target_purity
  joint$results$delta_mean[bad] <- NA_real_
}
tissues <- sort(unique(joint$results$tissue))
if (!is.null(keep_tissues)) tissues <- intersect(tissues, keep_tissues)
if (nrow(joint$results)) print(with(joint$results, table(tissue, status)))

# Select a pair here for interactive inspection. pair_data retains SNP IDs and lfsrs.
if (length(tissues) >= 2L) {
  tissue_x <- tissues[1]
  tissue_y <- tissues[2]
  pair_data <- sem_tissue_pair(joint, tissue_x, tissue_y, joint_significance, threshold, joint_seed_in_pair)
  P_joint <- sem_joint_plot(pair_data, tissue_x, tissue_y) + labs(caption = joint_progress)
  print(P_joint)
}

save_joint_pages <- function() {
  if (length(tissues) < 2L) return(invisible(NULL))
  pairs <- combn(tissues, 2, simplify = FALSE)
  # Keep names readable while removing spaces/slashes/other filename punctuation.
  # make.unique prevents two pairs with identical cleaned names overwriting each other.
  pair_names <- vapply(pairs, function(tt) paste0("joint_delta_",
    paste(gsub("[^A-Za-z0-9._-]+", "_", tt), collapse = "_vs_")), character(1))
  png_names <- paste0(make.unique(pair_names, sep = "_"), ".png")
  pdf(file.path(slider_context$plot_dir, "joint_delta_all_tissue_pairs.pdf"), width = 8, height = 7)
  on.exit(dev.off(), add = TRUE)
  stats <- lapply(seq_along(pairs), function(i) {
    tt <- pairs[[i]]
    d <- sem_tissue_pair(joint, tt[1], tt[2], joint_significance, threshold, joint_seed_in_pair)
    p <- sem_joint_plot(d, tt[1], tt[2]) + labs(caption = joint_progress)
    print(p)
    if (write_pair_pngs) ggsave(file.path(slider_context$plot_dir, png_names[i]), p,
      width = 8, height = 7, dpi = 180, bg = "white")
    data.frame(tissue_x = tt[1], tissue_y = tt[2], n_gene_snps = nrow(d),
      png_file = if (write_pair_pngs) png_names[i] else NA_character_,
      correlation = if (nrow(d) > 2 && sd(d$delta_mean_x) > 0 && sd(d$delta_mean_y) > 0)
        cor(d$delta_mean_x, d$delta_mean_y) else NA_real_, summary_progress = joint_progress)
  })
  pair_counts <- sem_bind(stats)
  sem_write(pair_counts, file.path(slider_context$plot_dir, "joint_delta_pair_counts.csv"))

  # Use the exact filtered observations behind each displayed panel. A single
  # wide-data cor() call would not reproduce the pair-specific seed/lfsr filters.
  correlation <- matrix(NA_real_, length(tissues), length(tissues), dimnames = list(tissues, tissues))
  n_pairs <- matrix(NA_integer_, length(tissues), length(tissues), dimnames = list(tissues, tissues))
  ij <- cbind(match(pair_counts$tissue_x, tissues), match(pair_counts$tissue_y, tissues))
  ji <- ij[, 2:1, drop = FALSE]
  correlation[ij] <- correlation[ji] <- pair_counts$correlation
  n_pairs[ij] <- n_pairs[ji] <- pair_counts$n_gene_snps
  # Self-correlation is shown as 1 by convention. There is no single per-tissue
  # sample size when inclusion depends on the other tissue, so leave N's diagonal NA.
  diag(correlation) <- 1
  sem_write(data.frame(tissue = tissues, correlation, check.names = FALSE),
    file.path(slider_context$plot_dir, "joint_delta_correlation_matrix.csv"))
  sem_write(data.frame(tissue = tissues, n_pairs, check.names = FALSE),
    file.path(slider_context$plot_dir, "joint_delta_pair_n_matrix.csv"))
  matrices <- list(correlation = correlation, n_pairs = n_pairs, pair_counts = pair_counts,
    method = "pearson", summary_progress = joint_progress,
    filters = list(keep_tissues = keep_tissues, threshold = threshold,
      joint_significance = joint_significance, joint_seed_in_pair = joint_seed_in_pair,
      joint_min_target_purity = joint_min_target_purity))
  sem_save(matrices, file.path(slider_context$plot_dir, "joint_delta_correlations.rds"))
  invisible(matrices)
}
joint_correlations <- if (write_all_tissue_pairs) save_joint_pages() else NULL

# Lead distances conditional on the slider lead's posterior delta sign.
distance_cases <- if (is.null(comparison_summary)) data.frame() else comparison_summary$cases
if (nrow(distance_cases)) {
  if (exclude_forced) distance_cases <- distance_cases[!distance_cases$slider1_lead_delta_forced, , drop = FALSE]
  if (!is.null(keep_tissues)) distance_cases <- distance_cases[distance_cases$tissue %in% keep_tissues, , drop = FALSE]
  if (high_purity_only) distance_cases <- distance_cases[which(distance_cases$slider1_purity >= slider_context$high_purity), , drop = FALSE]
}
sem_distance_plots(distance_cases, slider_context, comparison_progress)
sem_save(list(exclude_forced = exclude_forced, high_purity_only = high_purity_only,
  keep_tissues = keep_tissues, threshold = threshold, joint_significance = joint_significance,
  joint_seed_in_pair = joint_seed_in_pair, joint_min_target_purity = joint_min_target_purity,
  write_all_tissue_pairs = write_all_tissue_pairs, write_pair_pngs = write_pair_pngs,
  summary_progress = list(delta = delta_progress, cross_tissue = joint_progress, comparison = comparison_progress)),
  file.path(slider_context$plot_dir, "exploration_settings.rds"))
