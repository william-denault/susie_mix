cs_settings <- list(
  project_dir=Sys.getenv("SUSIE_MIX_PROJECT_DIR","/project2/mstephens/wdenault/susie_mix"),
  cache_dir=Sys.getenv("SUSIE_FROZEN_CACHE_DIR","summary_slider_em/frozen_refit_001/run_20261202_193218_CJwUPz"),
  cs_summary="script/analysis_slider_em/frozen_cs_refit/metadata/cs_labels_iteration001.rds",
  input_mode="auto", # Prefer complete tissue matrices; otherwise compact gene checkpoints.
  tissues=NULL,      # All tissues in the matching saved CS summary.
  purity_min=0.5,    # Strict min absolute within-CS correlation > 0.5.
  source_mtime_tz="America/Chicago", # Original RCC summary stored timestamps without a timezone.
  zero_pseudocount=2L,
  n_boot=100L,
  update_every=10L,
  conf_level=0.95,
  seed=20261203L,
  plot_zero_tol=1e-3,
  kkt_tol=1e-6,
  stage=Sys.getenv("SUSIE_FROZEN_CS_STAGE","all"), # prepare, refit, bootstrap, or all.
  output_dir=Sys.getenv("SUSIE_FROZEN_CS_OUTPUT_DIR",""),
  show_plots=interactive()
)
