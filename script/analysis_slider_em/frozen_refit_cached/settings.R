# Edit here, then Source run.R in RStudio, or use the dedicated Slurm launcher.
cached_settings <- list(
  project_dir=Sys.getenv("SUSIE_MIX_PROJECT_DIR","/project2/mstephens/wdenault/susie_mix"),
  cache_dir=Sys.getenv("SUSIE_FROZEN_CACHE_DIR","summary_slider_em/frozen_refit_001/run_20261202_193218_CJwUPz"),
  input_mode="gene_checkpoints", # Reuse ALL compact extraction checkpoints on RCC.
  # "tissue_matrices" explicitly processes only the already aggregated tissues.
  include_unfiltered=TRUE,
  p_cutoffs=c(1e-2,1e-4,1e-6),
  zero_pseudocount=2L,
  kkt_tol=1e-6,
  plot_zero_tol=1e-3,
  output_dir=Sys.getenv("SUSIE_FROZEN_CACHED_OUTPUT_DIR",""),
  resume=TRUE,
  display_plots=interactive()
)
