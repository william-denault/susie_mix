# RStudio: edit these settings, then Source. Reads saved fits; never refits.
# A and B are separate runs. Neither matching minibatches nor identical priors
# within an iteration are required. The actual prior is read from EVERY fit.
prior_sensitivity_settings <- list(
  project_dir = Sys.getenv("SUSIE_MIX_PROJECT_DIR", if (dir.exists("script/analysis_slider_em")) getwd() else
    "/project2/mstephens/wdenault/susie_mix"),
  root_a = "results_slide_prior_smooth_em_2026-11-19", iteration_a = 1L,
  root_b = "results_slide_prior_em", iteration_b = 25L,
  label_a = "Smooth-start run: iteration 001",
  label_b = "Minibatch EM: iteration 025",
  output_dir = "summary_slider_em/prior_sensitivity_001_vs_025",
  tissues = NULL,                   # NULL = all observed tissues; no P-value filter.
  cs_purity_min = NULL,             # NULL = every reported CS; e.g. 0.5 applies >= to BOTH.
  converged_only = FALSE,           # Includes completed iteration-capped fits by default.
  pip_threshold = 0.5,
  top_snps_per_pair = 5L,           # Largest absolute PIP changes, matched by SNP ID.
  plot_zero_tol = 1e-6,             # Dot below this, triangle otherwise; values unchanged.
  resume = TRUE,                   # Compatible per-gene analysis checkpoints only.
  publish_every_genes = 250L,
  display_plots = interactive()
)
ps_args <- if (sys.nframe() == 0L) commandArgs(TRUE) else character()
if (length(ps_args)) prior_sensitivity_settings$project_dir <- ps_args[1]
ps_code <- file.path(prior_sensitivity_settings$project_dir, "script/analysis_slider_em")
source(file.path(ps_code, "slider_em_utils.R"), local = TRUE)
source(file.path(ps_code, "prior_sensitivity_functions.R"), local = TRUE)
prior_sensitivity <- ps_run(prior_sensitivity_settings)
message("Prior sensitivity results: ", prior_sensitivity$output_dir)
