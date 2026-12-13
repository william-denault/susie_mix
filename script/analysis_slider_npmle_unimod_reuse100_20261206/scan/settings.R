ns_settings <- list(
  project_dir=Sys.getenv("SUSIE_MIX_PROJECT_DIR", "/project2/mstephens/wdenault/susie_mix"),
  bootstrap_dir="summary_slider_em/frozen_cs_refit/run_20261204_093837_ZYpes8",
  smooth_root="results_slide_prior_smooth_em_2026-11-19",
  em_root="results_slide_prior_em", em_iteration=25L,
  output_root="slider_fit_npmle_unimod_reuse100_20261206",
  summary_root="summary_slider_npmle_unimod_reuse100_20261206",
  # Prefer original completed fits; also recover completed fast100 fits if present.
  reuse_roots=c("slider_fit_npmle_unimod", "slider_fit_npmle_unimod_fast100_20261206"),
  baseline_dir="results",
  expected_genes=18263L, expected_tissues=27L,
  max_iter=100L, tol=1e-4, seed=1L,
  lfsr_threshold=0.05, plot_zero_tol=1e-6,
  # Full saved-bootstrap means, without a floor or extra uniform mixture.
  require_complete_bootstrap=TRUE,
  expression_plots=TRUE
)
