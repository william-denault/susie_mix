# RCC defaults. Both methods are fitted separately within each tissue/filter.
frozen_settings <- list(
  project_dir=Sys.getenv("SUSIE_MIX_PROJECT_DIR","/project2/mstephens/wdenault/susie_mix"),
  results_root=Sys.getenv("SUSIE_SLIDER_RESULTS_ROOT","results_slide_prior_smooth_em_2026-11-19"),
  iteration=1L,
  l1_root=Sys.getenv("SUSIE_L1_RESULTS_ROOT","experiments/slider_l1_initialization/run_susie_2026-11-19"),
  include_unfiltered=TRUE,
  p_cutoffs=c(1e-2,1e-4,1e-6), # Strict minimum additive p < cutoff.
  zero_pseudocount=2L,         # +2*log(pi_zero), ONCE per tissue fit in both methods.
  tissues=NULL,               # All observed tissues. No credible-set filtering.
  converged_only=FALSE,       # Completed iteration-cap fits included and audited.
  plot_zero_tol=1e-3,         # Display only: dots below this, triangles otherwise.
  output_dir=Sys.getenv("SUSIE_FROZEN_OUTPUT_DIR",""),
  resume=TRUE,
  publish_every_genes=100L,
  display_plots=interactive()
)
