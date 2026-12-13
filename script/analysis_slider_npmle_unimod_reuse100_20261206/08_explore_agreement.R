# Run on complete or partial output from 07; no rereading original model fits.
keep_tissues <- NULL
converged_only <- FALSE
# TSS plots: signed distance, one lead SNP per CS, shared bins centred on zero.
tss_bin_width_kb <- 25
tss_xlim_kb <- c(-500, 500) # Display only; out-of-range leads stay in denominators.
tss_purity_threshold <- 0.5 # Shared by all-CS TSS, CS counts and likelihood cohort; strictly >.
plot_reported_cs_counts <- FALSE # Optional unfiltered heatmap, saved with "reported" in its name.
likelihood_hist_bins <- 50L
likelihood_hist_xlim <- NULL # Optional zoom, e.g. c(-50, 100); all values stay in the summary.
cs_size_probs <- c(0, .25, .5, .75, .9, .95, 1)
slider_cli_args <- if (sys.nframe() == 0L) commandArgs(TRUE) else character()
slider_project <- if (length(slider_cli_args)) slider_cli_args[1] else Sys.getenv("SUSIE_MIX_PROJECT_DIR",
  if (dir.exists("script/analysis_slider_npmle_unimod_reuse100_20261206")) getwd() else "/project2/mstephens/wdenault/susie_mix")
slider_analysis_dir <- file.path(slider_project, "script/analysis_slider_npmle_unimod_reuse100_20261206")
source(file.path(slider_analysis_dir, "bootstrap.R"), local = TRUE)
source(file.path(slider_analysis_dir, "plot_functions.R"), local = TRUE)
source(file.path(slider_analysis_dir, "agreement_functions.R"), local = TRUE)
source(file.path(slider_analysis_dir, "agreement_tss_plot_functions.R"), local = TRUE)
source(file.path(slider_analysis_dir, "agreement_likelihood_plot_functions.R"), local = TRUE)
source(file.path(slider_analysis_dir, "agreement_plot_functions.R"), local = TRUE)
agreement_summary <- sem_load_summary(slider_context, "agreement_summary")
agreement <- sem_explore_agreement(slider_context, agreement_summary, keep_tissues, converged_only,
  tss_bin_width_kb, tss_xlim_kb, tss_purity_threshold,
  plot_reported_cs_counts, likelihood_hist_bins, likelihood_hist_xlim, cs_size_probs)
if (interactive() && !is.null(agreement)) {
  print(agreement$high_purity_counts$summary[1, c("n_gene_tissues", "n_cs_additive", "n_cs_slider",
    "cs_difference", "slider_percent_change")], row.names = FALSE)
  print(agreement$cs_size_quantiles[agreement$cs_size_quantiles$tissue == "All tissues", ], row.names = FALSE)
  print(agreement$P_counts)
  if (!is.null(agreement$P_counts_reported)) print(agreement$P_counts_reported)
  print(agreement$P_tss); print(agreement$P_tss_all_cs)
  print(agreement$P_likelihood)
}
