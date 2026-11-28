# Shared settings. Run entry scripts from the project root, or Source in RStudio.
# CLI for every numbered script: Rscript script/analysis_slider_em/01_....R [PROJECT] [ITERATION]
slider_settings <- list(
  project_dir = Sys.getenv("SUSIE_MIX_PROJECT_DIR", if (dir.exists("script/analysis_slider_em")) getwd() else
                            "/project2/mstephens/wdenault/susie_mix"),
  iteration = "iteration_001",
  results_root = Sys.getenv("SUSIE_SLIDER_RESULTS_ROOT", "results_slide_prior_smooth_em_2026-11-19"),
  baseline_dir = "results",                 # Original additive SuSiE 1.0 fits.
  summary_root = "summary_slider_em",       # Outputs go in iteration_001 below this.
  high_purity = 0.5,                        # min absolute within-CS correlation >= this.
  lfsr_threshold = 0.05,
  resume = TRUE,                            # Reuse compatible finished summaries and per-gene checkpoints.
  refresh_inputs = FALSE,                    # TRUE also discovers genes that arrived after the first run.
  publish_every_genes = 100L,                # Compact partial RDS/CSV exports; checkpoints save EVERY gene.
  publish_every_seconds = 300,
  tissues = NULL,                          # NULL: union of observed tissues and prior table.
  datadir = "/project2/mstephens/gtex",
  prior_file = NULL,                       # NULL: results_root/latest_priors.csv (legacy name also supported).
  slider_library = Sys.getenv("SLIDER_R_LIBRARY", ""),
  # Figures: no forced, P-value, convergence, read-count or sample-size filter by default.
  exclude_forced = FALSE,
  association_threshold = NULL,            # Set to 5e-8 to reproduce the old EM P-value screen.
  expression_plots = TRUE,                 # FALSE makes PIP-only case figures without GTEx.
  max_cases = Inf,
  regression_max_iter = 5000L,
  regression_tol = 1e-5,
  cis_window = 5e5, min_maf_plink = 0, min_maf = 0.05,
  hwe_thresh = 1e-8, min_n_rec = 5L
)
