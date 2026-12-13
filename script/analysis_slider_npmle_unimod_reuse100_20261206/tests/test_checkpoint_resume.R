# Sourced by test_slider_analysis.R, using its synthetic two-gene fixtures.
local({
  restart <- s; restart$output_dir <- file.path(test_dir, "restart")
  restart$plot_dir <- file.path(restart$output_dir, "plot")
  restart$publish_every_genes <- 10000L; restart$publish_every_seconds <- Inf
  runners <- list(delta = sem_summarize_delta, cross_tissue = sem_cross_tissue, comparison = sem_comparisons)
  expected <- list(delta = delta, cross_tissue = cross, comparison = cmp)
  on.exit(options(slider_summary_after_checkpoint = NULL), add = TRUE)
  for (stage in names(runners)) {
    options(slider_summary_after_checkpoint = function(stage, i, task) stop("simulated termination"))
    failure <- try(runners[[stage]](restart), silent = TRUE)
    stopifnot(inherits(failure, "try-error"), grepl("simulated termination", failure))
    # The compact export still has zero genes, but the newest atomic shard is readable.
    disk <- readRDS(file.path(restart$output_dir, paste0(stage, "_summary.rds")))
    partial <- sem_load_summary(restart, paste0(stage, "_summary"))
    stopifnot(disk$metadata$progress$processed == 0L, partial$metadata$progress$processed == 1L,
              !sem_is_complete(partial), nrow(partial$results) > 0)
    if (stage == "delta") {
      stopifnot(is.null(sem_load_summary(restart, "cross_tissue_summary", required = FALSE)),
                nrow(sem_plot_cases(restart)) == 0L)
      # Later stages can run on this partial upstream and must remain marked partial.
      options(slider_summary_after_checkpoint = NULL)
      downstream <- sem_cross_tissue(restart)
      stopifnot(!sem_is_complete(downstream), downstream$metadata$progress$stage_complete,
                !downstream$metadata$progress$source_complete)
      # Exercise 04 with only a partial delta summary and absent optional stages.
      explore <- restart; explore$output_dir <- file.path(test_dir, "partial_explore")
      explore$plot_dir <- file.path(explore$output_dir, "plot")
      sem_save(partial, file.path(explore$output_dir, "delta_summary.rds"))
      facade <- file.path(test_dir, "partial_project")
      dir.create(file.path(facade, "script/analysis_slider_npmle_unimod_reuse100_20261206"), recursive = TRUE)
      file.copy(list.files(here, pattern = "\\.R$", full.names = TRUE), file.path(facade, "script/analysis_slider_npmle_unimod_reuse100_20261206"))
      config <- s0; config$project_dir <- facade; config$summary_root <- dirname(explore$output_dir)
      # Use a separately named summary root with the required iteration subdirectory.
      config$summary_root <- file.path(test_dir, "partial_exploration_root")
      output <- config$summary_root
      sem_save(partial, file.path(output, "delta_summary.rds"))
      dput(config, file = file.path(test_dir, "partial_settings.R"))
      writeLines(c("slider_settings <-", readLines(file.path(test_dir, "partial_settings.R"))),
                 file.path(facade, "script/analysis_slider_npmle_unimod_reuse100_20261206/settings.R"))
      old_project <- Sys.getenv("SUSIE_MIX_PROJECT_DIR", unset = NA_character_)
      Sys.setenv(SUSIE_MIX_PROJECT_DIR = facade)
      source(file.path(facade, "script/analysis_slider_npmle_unimod_reuse100_20261206/04_explore_summaries.R"), local = new.env(parent = globalenv()))
      if (is.na(old_project)) Sys.unsetenv("SUSIE_MIX_PROJECT_DIR") else Sys.setenv(SUSIE_MIX_PROJECT_DIR = old_project)
      stopifnot(file.exists(file.path(output, "plot/delta_distributions.png")))
    }
    ran <- character()
    options(slider_summary_after_checkpoint = function(stage, i, task) ran <<- c(ran, task$gene))
    final <- runners[[stage]](restart)
    stopifnot(sem_is_complete(final), identical(ran, "GENE2"),
              isTRUE(all.equal(final$results, expected[[stage]]$results, check.attributes = FALSE)))
    ran <- character()
    runners[[stage]](restart)
    stopifnot(!length(ran)) # Fully completed stages do not process any gene again.
    # The earlier partial cross-tissue run already made GENE1; remove its manifest
    # and shard here so the next loop can independently test a fresh interruption.
    if (stage == "delta") unlink(sem_stage_dir(restart, "cross_tissue"), recursive = TRUE)
  }
  options(slider_summary_after_checkpoint = NULL)

  # Recover the old production workflow: finished 01/02, individual 03 case files.
  migrated <- s; migrated$output_dir <- file.path(test_dir, "old_format_migration")
  migrated$plot_dir <- file.path(migrated$output_dir, "plot")
  old_delta <- delta; old_delta$metadata$progress <- NULL
  old_cross <- cross; old_cross$metadata$progress <- NULL
  sem_save(old_delta, file.path(migrated$output_dir, "delta_summary.rds"))
  sem_save(old_cross, file.path(migrated$output_dir, "cross_tissue_summary.rds"))
  dir.create(file.path(migrated$output_dir, "case_data"))
  file.copy(list.files(file.path(s$output_dir, "case_data"), full.names = TRUE),
            file.path(migrated$output_dir, "case_data"), copy.date = TRUE)
  options(slider_summary_after_checkpoint = function(...) stop("A completed legacy stage was recomputed"))
  stopifnot(identical(sem_summarize_delta(migrated), old_delta), identical(sem_cross_tissue(migrated), old_cross))
  options(slider_summary_after_checkpoint = NULL)
  fallback <- sem_load_summary(migrated, "comparison_summary")
  stopifnot(nrow(fallback$cases) == 4L, !sem_is_complete(fallback), fallback$metadata$progress$case_cache_only)
  stopifnot(all(sem_plot_cases(migrated)$status == "pip_only"))
  recovered <- sem_comparisons(migrated)
  stopifnot(recovered$metadata$reused_case_files == 4L,
            isTRUE(all.equal(recovered$cases, cmp$cases, check.attributes = FALSE)))

  # An interrupted write keeps the old destination intact.
  atomic <- file.path(test_dir, "atomic.rds"); sem_save("old", atomic)
  failed <- try(sem_atomic_write(atomic, function(tmp) { saveRDS("new", tmp); stop("killed before rename") }), silent = TRUE)
  stopifnot(inherits(failed, "try-error"), identical(readRDS(atomic), "old"))
  sem_save("new", atomic); stopifnot(identical(readRDS(atomic), "new"))

  # A corrupt shard is recomputed without repeating the other gene.
  plan <- readRDS(sem_manifest_path(restart, "delta"))
  writeLines("broken checkpoint", sem_shard_path(restart, "delta", plan$tasks[[2]]))
  ran <- character()
  options(slider_summary_after_checkpoint = function(stage, i, task) ran <<- c(ran, task$gene))
  repaired <- sem_summarize_delta(restart)
  stopifnot(identical(ran, "GENE2"), sem_is_complete(repaired))
  options(slider_summary_after_checkpoint = NULL)
  # A new source file requires explicit refresh; a changed existing file is
  # recomputed automatically, without rereading the unchanged gene.
  changed <- s; changed$results_root <- file.path(test_dir, "changed_fits")
  changed$results_dir <- file.path(changed$results_root, changed$iteration, "results")
  changed$output_dir <- file.path(test_dir, "changed_summary")
  dir.create(changed$results_dir, recursive = TRUE)
  file.copy(list.files(s$results_dir, full.names = TRUE), changed$results_dir)
  sem_summarize_delta(changed)
  gene1 <- file.path(changed$results_dir, "GENE1.rds")
  changed_fit <- readRDS(gene1); attr(changed_fit, "test_modified") <- rep("changed", 200)
  saveRDS(changed_fit, gene1)
  ran <- character()
  options(slider_summary_after_checkpoint = function(stage, i, task) ran <<- c(ran, task$gene))
  sem_summarize_delta(changed)
  stopifnot(identical(ran, "GENE1"))
  file.copy(file.path(changed$results_dir, "GENE2.rds"), file.path(changed$results_dir, "GENE3.rds"))
  ran <- character(); frozen <- sem_summarize_delta(changed)
  stopifnot(!length(ran), frozen$metadata$progress$total == 2L)
  changed$refresh_inputs <- TRUE
  refreshed <- sem_summarize_delta(changed)
  stopifnot(identical(ran, "GENE3"), refreshed$metadata$progress$total == 3L)
  options(slider_summary_after_checkpoint = NULL)
  cat("PASS: interruption/resume in all three stages, partial readers/plots, old summary and case migration, atomic writes, corrupt-shard recovery.\n")
})
