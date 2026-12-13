# Per-gene checkpoints are authoritative. Compact RDS/CSV summaries are views
# periodically published from those checkpoints and can be rebuilt at any time.
sem_stage_name <- function(name) sub("_summary$", "", name)
sem_stage_dir <- function(s, stage) file.path(s$output_dir, "checkpoints", stage)
sem_manifest_path <- function(s, stage) file.path(sem_stage_dir(s, stage), "manifest.rds")
sem_stamp <- function(path) {
  f <- file.info(path)
  list(path = normalizePath(path, winslash = "/", mustWork = FALSE), bytes = unname(f$size), modified = unname(as.numeric(f$mtime)))
}
sem_stage_identity <- function(s, stage) {
  manifest <- file.path(s$results_root, "inputs/genes.csv")
  identity <- list(checkpoint_schema = 1L, stage = stage, iteration = s$iteration, results_root = s$results_root,
       baseline_dir = if (stage %in% c("comparison", "agreement")) s$baseline_dir else NULL,
       high_purity = s$high_purity, lfsr_threshold = s$lfsr_threshold,
       gene_manifest_md5 = if (file.exists(manifest)) unname(tools::md5sum(manifest)) else NULL)
  if (stage == "agreement") identity$agreement_schema <- 1L
  identity
}
sem_frame <- function(x) { rownames(x) <- NULL; x }
sem_task <- function(file, gene, upstream = NULL, baseline = NULL) {
  list(key = basename(file), gene = gene, file = file,
       signature = list(input = sem_stamp(file), upstream = if (is.data.frame(upstream)) sem_frame(upstream) else upstream,
                        baseline = if (is.null(baseline)) NULL else sem_stamp(baseline)))
}
sem_shard_path <- function(s, stage, task) file.path(sem_stage_dir(s, stage), "genes", task$key)
sem_read_shard <- function(s, manifest, task) {
  path <- sem_shard_path(s, manifest$stage, task)
  if (!file.exists(path)) return(NULL)
  x <- tryCatch(readRDS(path), error = function(e) NULL)
  if (is.null(x) || !identical(x$identity, manifest$identity) || !identical(x$signature, task$signature)) return(NULL)
  if (manifest$stage == "comparison" && NROW(x$result$cases)) {
    if (any(!file.exists(file.path(s$output_dir, "case_data", x$result$cases$cache_file)))) return(NULL)
  }
  x$result
}
sem_progress_label <- function(x) {
  if (is.null(x)) return("not available yet")
  p <- x$metadata$progress
  if (is.null(p)) return("saved complete summary")
  label <- paste0(if (isTRUE(p$complete)) "Complete" else "Partial", ": ", p$processed, "/", p$total, " genes processed")
  if (!isTRUE(p$source_complete)) label <- paste0(label, " (upstream summary is partial)")
  if (isTRUE(p$case_cache_only)) label <- paste0(label, "; selected case files only")
  label
}
sem_is_complete <- function(x) is.null(x$metadata$progress) || isTRUE(x$metadata$progress$complete)

sem_assemble_stage <- function(manifest, parts) {
  fields <- c("results", "audit", "files", "errors", "seeds", "cases")
  if (manifest$stage == "agreement") fields <- c(fields, "cs", "overlap_pairs", "matches")
  result <- setNames(lapply(fields, function(f) sem_bind(lapply(parts, function(p) p[[f]]))), fields)
  metadata <- manifest$metadata
  done <- sum(!vapply(parts, is.null, logical(1)))
  source_complete <- is.null(metadata$source_summary$progress) || isTRUE(metadata$source_summary$progress$complete)
  metadata$progress <- list(processed = done, total = length(manifest$tasks),
    stage_complete = done == length(manifest$tasks), source_complete = source_complete,
    complete = done == length(manifest$tasks) && source_complete,
    updated_at = format(Sys.time(), tz = "UTC", usetz = TRUE), checkpoint_schema = 1L)
  metadata$schema_version <- 3L
  if (manifest$stage == "delta") {
    metadata$discovered_files <- metadata$files
    included <- result$files$file[result$files$status == "included"]
    metadata$files <- sem_frame(metadata$files[metadata$files$file %in% included, , drop = FALSE])
    metadata$lfsr_definition <- "min(P(delta <= 0), P(delta >= 0)); zero mass counts against either nonzero sign"
    metadata$forced_filter <- "none"
  }
  metadata$reused_case_files <- sum(vapply(parts, function(p) if (is.null(p$reused_cases)) 0L else as.integer(p$reused_cases), integer(1)))
  result$metadata <- metadata
  result
}
sem_export_stage <- function(result, s, stage) {
  prefix <- switch(stage, delta = "delta", cross_tissue = "cross_tissue", comparison = "comparison", agreement = "agreement")
  sem_write(result$results, file.path(s$output_dir, paste0(prefix, "_summary.csv")))
  sem_write(result$errors, file.path(s$output_dir, paste0(prefix, "_errors.csv")))
  if (stage == "delta") {
    sem_write(result$audit, file.path(s$output_dir, "delta_fit_audit.csv"))
    sem_write(result$files, file.path(s$output_dir, "delta_file_audit.csv"))
  }
  if (stage == "cross_tissue") sem_write(result$seeds, file.path(s$output_dir, "cross_tissue_seed_cs.csv"))
  if (stage == "comparison") sem_write(result$cases, file.path(s$output_dir, "selected_cases.csv"))
  if (stage == "agreement") for (field in c("cs", "overlap_pairs", "matches"))
    sem_write(result[[field]], file.path(s$output_dir, paste0("agreement_", field, ".csv")))
  sem_save(result$metadata$progress, file.path(s$output_dir, paste0(prefix, "_progress.rds")))
  # Last: publish the self-contained RDS used by interactive readers.
  sem_save(result, file.path(s$output_dir, paste0(prefix, "_summary.rds")))
}
sem_load_checkpoint_summary <- function(s, name) {
  stage <- sem_stage_name(name); path <- sem_manifest_path(s, stage)
  if (!file.exists(path)) return(NULL)
  m <- readRDS(path)
  if (!identical(m$identity, sem_stage_identity(s, stage)))
    stop("Checkpoint settings differ for ", name, "; restore the original settings or rerun that stage.")
  parts <- lapply(m$tasks, function(t) sem_read_shard(s, m, t))
  ans <- sem_assemble_stage(m, parts)
  message(name, ": ", sem_progress_label(ans))
  ans
}

sem_finished_summary <- function(s, stage, source = NULL, tissues = NULL) {
  if (!isTRUE(s$resume) || isTRUE(s$refresh_inputs) || file.exists(sem_manifest_path(s, stage))) return(NULL)
  path <- file.path(s$output_dir, paste0(stage, "_summary.rds"))
  if (!file.exists(path)) return(NULL)
  x <- tryCatch(readRDS(path), error = function(e) NULL)
  if (is.null(x) || !sem_is_complete(x)) return(NULL)
  old <- x$metadata$settings
  keys <- c("results_root", "iteration", "high_purity", "lfsr_threshold", if (stage == "comparison") "baseline_dir")
  if (!all(vapply(keys, function(k) identical(old[[k]], s[[k]]), logical(1)))) return(NULL)
  origin <- if (stage == "delta") x$metadata else x$metadata$source_summary
  unchanged <- tryCatch({ sem_assert_snapshot(origin, s); TRUE }, error = function(e) FALSE)
  if (!unchanged) return(NULL)
  if (!is.null(source) && !identical(origin$files, source$metadata$files)) return(NULL)
  if (!is.null(tissues) && !identical(x$metadata$tissues, tissues)) return(NULL)
  if (stage == "comparison") {
    baselines <- file.path(s$baseline_dir, paste0(unique(x$results$gene), ".rds"))
    times <- as.numeric(file.info(baselines)$mtime)
    if (anyNA(times) || any(times > as.numeric(file.info(path)$mtime))) return(NULL)
    if (NROW(x$cases) && any(!file.exists(file.path(s$output_dir, "case_data", x$cases$cache_file)))) return(NULL)
  }
  # Older scripts wrote these RDS files only after their entire stage completed.
  # Reuse them directly: no expensive reread or artificial repartitioning.
  message("Reusing completed ", stage, " summary: ", path)
  x
}

sem_run_stage <- function(s, stage, tasks, metadata, worker) {
  manifest <- list(stage = stage, identity = sem_stage_identity(s, stage), tasks = tasks, metadata = metadata)
  sem_save(manifest, sem_manifest_path(s, stage))
  parts <- if (isTRUE(s$resume)) lapply(tasks, function(t) sem_read_shard(s, manifest, t)) else vector("list", length(tasks))
  reused <- processed <- sum(!vapply(parts, is.null, logical(1)))
  message(stage, ": reusing ", reused, "/", length(tasks), " gene checkpoints.")
  publish <- function() {
    x <- sem_assemble_stage(manifest, parts)
    sem_export_stage(x, s, stage)
    x
  }
  result <- publish()
  last_publish <- proc.time()[["elapsed"]]; since_publish <- 0L
  every <- if (is.null(s$publish_every_genes)) 100L else s$publish_every_genes
  seconds <- if (is.null(s$publish_every_seconds)) 300 else s$publish_every_seconds
  for (i in seq_along(tasks)) {
    if (!is.null(parts[[i]])) next
    task <- tasks[[i]]
    message(stage, " ", i, "/", length(tasks), ": ", task$gene)
    # No partial gene is committed. Input changes invalidate this attempt.
    if (!identical(sem_stamp(task$file), task$signature$input)) stop("Input changed before reading ", task$file, "; rerun to refresh its checkpoint.")
    payload <- worker(task, s)
    if (!identical(sem_stamp(task$file), task$signature$input)) stop("Input changed while reading ", task$file, "; completed gene checkpoints are preserved.")
    if (!is.null(task$signature$baseline) && !identical(sem_stamp(task$signature$baseline$path), task$signature$baseline))
      stop("Baseline changed while processing ", task$gene, "; completed gene checkpoints are preserved.")
    sem_save(list(identity = manifest$identity, signature = task$signature, result = payload), sem_shard_path(s, stage, task))
    parts[[i]] <- payload; since_publish <- since_publish + 1L; processed <- processed + 1L
    sem_save(list(stage = stage, processed = processed, total = length(tasks),
      last_gene = task$gene, updated_at = format(Sys.time(), tz = "UTC", usetz = TRUE)),
      file.path(sem_stage_dir(s, stage), "progress.rds"))
    # Used by interruption tests; production default is no hook.
    hook <- getOption("slider_summary_after_checkpoint", NULL)
    if (is.function(hook)) hook(stage, i, task)
    if (since_publish >= every || proc.time()[["elapsed"]] - last_publish >= seconds) {
      result <- publish(); since_publish <- 0L; last_publish <- proc.time()[["elapsed"]]
    }
  }
  result <- publish()
  sem_warn(result$errors, paste0(stage, "_summary"))
  invisible(result)
}
