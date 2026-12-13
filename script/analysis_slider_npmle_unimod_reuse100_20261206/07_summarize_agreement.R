# All fitted gene/tissue regions, including zero-CS fits. Per-gene resumable.
slider_cli_args <- if (sys.nframe() == 0L) commandArgs(TRUE) else character()
slider_project <- if (length(slider_cli_args)) slider_cli_args[1] else Sys.getenv("SUSIE_MIX_PROJECT_DIR",
  if (dir.exists("script/analysis_slider_npmle_unimod_reuse100_20261206")) getwd() else "/project2/mstephens/wdenault/susie_mix")
slider_analysis_dir <- file.path(slider_project, "script/analysis_slider_npmle_unimod_reuse100_20261206")
source(file.path(slider_analysis_dir, "bootstrap.R"), local = TRUE)
source(file.path(slider_analysis_dir, "model_comparison_functions.R"), local = TRUE)
source(file.path(slider_analysis_dir, "agreement_functions.R"), local = TRUE)
# NULL uses the same GRCh38 GTF as the expression plots. A CSV with gene_name,
# chromosome, start, end, strand (and optionally ensembl) is also accepted.
slider_context$agreement_annotation_file <- NULL
agreement_summary <- sem_summarize_agreement(slider_context)
message("Agreement summary: ", sem_progress_label(agreement_summary))
