# Rebuild the compact n=500 publication inputs from raw checkpoint files.
# Aggregation is preserved from the frozen pre-n250 plot_simulations.R through
# its summary-writing section. No figure generation, deletion or model fitting.
# Keep all five saved methods here; the publication reader selects three.
rebuild_publication_summaries <- function(project_dir, input_dir, summary_dir,
                                          checkpoint_files = NULL, counts_only = FALSE) {
source(file.path(project_dir, "script/simulatio_script_plot/simulation_design.R"), local = TRUE)
source(file.path(project_dir, "script/simulatio_script_plot/simulation_plot_helpers.R"), local = TRUE)
source(file.path(project_dir, "script/simulatio_script_plot/simulation_metric_helpers.R"), local = TRUE)
# Read the raw checkpoints directly from the requested directory.
chunk_dir <- normalizePath(input_dir, winslash = "/", mustWork = TRUE)
output_dir <- summary_dir
reuse_saved_summaries <- FALSE

pve_values <- c(0.05, 0.10, 0.20, 0.30, 0.40)
n_value <- 500
fit_L <- 10                   # SuSiE's fitted upper bound, NOT the true count.
target_coverage <- 0.95
exclude_nonconverged <- FALSE # TRUE excludes a replicate if ANY fit did not converge.
interval_level <- 0.95
proportion_ci_n <- "denominator" # n_cs for coverage/purity; n_causal for power.
                                # Set "replicates" to use the simulation count instead.

file_pattern <- "\\.RData$"
max_reps_per_file <- Inf      # For a quick preview, change this to e.g. 5.
roc_max_fpr <- 0.25           # Display range, as in Supplementary Figure 6.
fdr_max <- 0.25               # Display range for power versus empirical FDR.
write_roc_all_L <- TRUE       # Also pool all causal counts into one curve per method.
write_roc_pages <- FALSE      # Optional extra PDFs collecting the per-L figures.
write_png <- TRUE            # PDF is always written; PNG is useful for previews.

method_names <- sim_methods
stopifnot(length(method_names) > 0, !anyDuplicated(method_names), all(method_names %in% sim_methods))
method_colors <- setNames(c("#2489FF", "#D81B60", "#009E73", "#E69F00", "#7B61A8"),
                          sim_methods)[method_names]
method_symbols <- setNames(c(16, 17, 15, 18, 8), sim_methods)[method_names]
scenario_rows <- lapply(1:3, function(k) {
  vapply(combn(5L, k, simplify = FALSE), function(ids) {
    counts <- integer(5L)
    counts[ids] <- 1L
    sim_scenario_name(counts, display = TRUE)
  }, "")
})
pure_rows <- scenario_rows[[1L]]
mixed_rows <- c(scenario_rows[[2L]], scenario_rows[[3L]])
# Limit each figure to five scenario rows, including all ten pairs and triples.
scenario_groups <- list(pure = pure_rows,
  pairs_1 = scenario_rows[[2L]][1:5], pairs_2 = scenario_rows[[2L]][6:10],
  triples_1 = scenario_rows[[3L]][1:5], triples_2 = scenario_rows[[3L]][6:10])

# ROC counts are exact at these common PIP thresholds. Dense tails preserve
# resolution near zero/one without keeping every SNP from every run in memory.
pip_thresholds <- sort(unique(c(
  0, 10^seq(-12, -2, length.out = 301), seq(0.01, 0.99, by = 0.001),
  1 - 10^seq(-2, -12, length.out = 301), 1
)))

# ------------------------------------------------------------
# Small helpers: scenarios, PIP counts, and saved CS summaries
# ------------------------------------------------------------

scenario_name <- function(a, r, d, pr = 0, pd = 0) {
  sim_scenario_name(c(a, r, d, pr, pd), display = TRUE)
}

pip_counts <- function(pip, truth, thresholds = pip_thresholds) {
  if (!length(pip) || anyNA(pip) || any(!is.finite(pip)) ||
      any(pip < -1e-10 | pip > 1 + 1e-10)) stop("Invalid saved SNP PIPs.")
  if (!length(truth) || anyNA(truth) ||
      any(truth < 1 | truth > length(pip) | truth != as.integer(truth))) {
    stop("Causal SNP indices do not match the saved PIPs.")
  }
  truth <- unique(truth)
  bin <- findInterval(pmin(1, pmax(0, pip)), thresholds)
  all_bins <- tabulate(bin, nbins = length(thresholds))
  causal_bins <- tabulate(bin[truth], nbins = length(thresholds))
  # All equal PIPs enter together: a discovery means PIP >= threshold.
  tp <- rev(cumsum(rev(causal_bins)))
  fp <- rev(cumsum(rev(all_bins - causal_bins)))
  cbind(tp = c(tp, 0), fp = c(fp, 0)) # Final row is threshold = Inf.
}

# This is pooled empirical FDP (often labelled empirical FDR in power-FDR plots),
# not FPR and not the unweighted mean of each replicate's FDP.
add_fdr <- function(counts) {
  discoveries <- counts$tp + counts$fp
  counts$fdr <- ifelse(discoveries > 0, counts$fp / discoveries, 0)
  counts
}

# Stack all L values by summing TP/FP at each common threshold, then recalculate
# rates. Averaging the per-L rates would give different weights to the SNPs.
pool_curve_counts <- function(counts) {
  by <- c("scenario", "pve", "method", "threshold")
  pooled <- aggregate(counts[c("tp", "fp")], counts[by], sum)
  pooled$tpr <- pooled$fpr <- NA_real_
  groups <- split(seq_len(nrow(pooled)),
                  interaction(pooled[c("scenario", "pve", "method")], drop = TRUE))
  for (ids in groups) {
    baseline <- ids[pooled$threshold[ids] == 0]
    if (length(baseline) != 1 || pooled$tp[baseline] <= 0 || pooled$fp[baseline] <= 0) {
      stop("Pooled curves require threshold zero with all causal and noncausal SNPs.")
    }
    pooled$tpr[ids] <- pooled$tp[ids] / pooled$tp[baseline]
    pooled$fpr[ids] <- pooled$fp[ids] / pooled$fp[baseline]
  }
  add_fdr(pooled)
}

# ------------------------------------------------------------
# Read one checkpoint at a time
# ------------------------------------------------------------

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (reuse_saved_summaries) {
  replicates <- readRDS(file.path(output_dir, "replicate_metrics.rds"))
  if (!"cs_size_sum_sq" %in% names(replicates)) {
    cat("Older summaries lack CS-size sums of squares; rebuilding them once from checkpoints for Gaussian intervals.\n")
    reuse_saved_summaries <- FALSE
  }
}
if (!reuse_saved_summaries) {
files <- list.files(chunk_dir, pattern = file_pattern, full.names = TRUE)
if (!is.null(checkpoint_files)) {
  stopifnot(length(checkpoint_files) > 0L, !anyDuplicated(checkpoint_files),
            all(checkpoint_files %in% basename(files)))
  files <- files[basename(files) %in% checkpoint_files]
}
if (!length(files)) stop("No matching .RData files found in: ", chunk_dir)

# These fields also identify the condition for error-only saved replicates.
file_info <- sim_parse_checkpoints(files)
file_info <- file_info[file_info$n == n_value & file_info$fit_L == fit_L &
                       file_info$pve %in% pve_values, , drop = FALSE]
if (!nrow(file_info)) stop("No chunks match n_value, fit_L and pve_values.")

# Prefer the larger checkpoint when old/new files repeat the same condition
# and seed. The seed key below removes overlaps, including partial overlaps.
file_info <- file_info[order(-file_info$requested_reps,
                            -as.numeric(file.info(file_info$file)$mtime)), ]
seen <- new.env(hash = TRUE, parent = emptyenv())
curve_counts <- list()
replicate_rows <- list()
audit_rows <- list()
calibration_state <- new.env(hash = TRUE, parent = emptyenv())

for (f in seq_len(nrow(file_info))) {
  info <- file_info[f, ]
  cat("Reading", f, "of", nrow(file_info), ":", basename(info$file), "\n")
  saved <- new.env(parent = emptyenv())
  load(info$file, envir = saved)
  if (!exists("results", envir = saved, inherits = FALSE) || !is.list(saved$results)) {
    stop("No results list in ", info$file)
  }
  scenario <- scenario_name(info$L_add, info$L_rec, info$L_dom, info$L_prec, info$L_pdom)
  K <- sum(as.numeric(info[sim_count_columns]))
  if (!K %in% 1:5) stop("Expected 1 to 5 true causal SNPs in ", info$file)
  configuration <- sim_configuration(as.numeric(info[sim_count_columns]))
  audit <- data.frame(file = basename(info$file), scenario = scenario,
                      configuration = configuration, pve = info$pve, K = K,
                      saved = length(saved$results), examined = 0L, included = 0L,
                      errors = 0L, duplicates = 0L, nonconverged = 0L,
                      excluded_nonconverged = 0L, error_messages = "")
  file_rows <- list()
  row_number <- 0L
  file_seeds <- rep(NA_real_, length(saved$results))
  file_calibration <- lapply(method_names, function(m) matrix(0, length(saved$results), 31))

  for (o in seq_len(min(length(saved$results), max_reps_per_file))) {
    x <- saved$results[[o]]
    audit$examined <- audit$examined + 1L
    if (is.null(x$seed) || length(x$seed) != 1 || !is.finite(x$seed)) {
      stop("Missing seed in ", basename(info$file), ", replicate ", o)
    }
    # Including the causal allocation prevents combining distinct simulations
    # that intentionally share a seed across PVE and architecture conditions.
    key <- paste(configuration, info$pve, info$n, info$fit_L, x$seed, sep = "|")
    if (exists(key, envir = seen, inherits = FALSE)) {
      audit$duplicates <- audit$duplicates + 1L
      next
    }
    if (!is.null(x$error)) {
      audit$errors <- audit$errors + 1L
      audit$error_messages <- paste(unique(c(audit$error_messages, x$error)), collapse = " | ")
      # A successful copy in another checkpoint may still be included.
      next
    }
    s <- x$settings
    if (is.null(s$L_prec)) s$L_prec <- 0L
    if (is.null(s$L_pdom)) s$L_pdom <- 0L
    if (is.null(s) || !isTRUE(all.equal(as.numeric(c(s$L_add, s$L_rec, s$L_dom,
                                                   s$L_prec, s$L_pdom, s$n, s$L, s$pve)),
                                      as.numeric(info[c(sim_count_columns,
                                                        "n", "fit_L", "pve")])))) {
      stop("Saved settings disagree with filename in ", basename(info$file))
    }
    if (isTRUE(s$all_additive)) stop("Paired all-additive controls need a separate plot.")
    if (!isTRUE(all.equal(c(s$min_maf, s$hwe_thresh, s$min_n_rec), c(.05, 1e-8, 5)))) {
      stop("Unexpected genotype-QC settings; do not silently pool these runs.")
    }
    if (length(x$susie_pip) != length(x$susie_mix_pip_snp) ||
        !length(x$susie_mix_pip_snp)) {
      stop("Missing mixed SNP-level PIPs. Do not substitute coding-level PIPs.")
    }
    if (length(unique(x$true_pos)) != K) stop("Causal count disagrees with settings.")
    if (!identical(as.integer(table(factor(x$causal_coding, levels = names(sim_effect_delta)))),
                   as.integer(unlist(s[sim_count_columns]))))
      stop("Causal coding labels disagree with settings.")
    if ("SuSiE-slide" %in% method_names) {
      if (!s$schema_version %in% c(2L, sim_schema_version) ||
          !isTRUE(all.equal(c(s$delta_prec, s$delta_pdom, s$slide_min_obs), c(-.5, .5, 5))))
        stop("Missing or unexpected slider design.")
      if (length(x$susie_slide_pip) != length(x$susie_pip))
        stop("Missing or incompatible slider SNP PIPs.")
      if (!identical(x$causal_delta, unname(sim_effect_delta[x$causal_coding])))
        stop("Saved causal delta values disagree with the design.")
    }
    if (any(c("SuSiE-slide-prior", "SuSiE-init-slide") %in% method_names)) {
      if (!identical(s$schema_version, sim_schema_version) ||
          !identical(s$slide_prior_grid, sim_delta_grid) ||
          !identical(s$slide_prior_weights, sim_delta_prior) ||
          !s$init_argument %in% c("model_init", "s_init"))
        stop("Missing or unexpected finite-prior/initialization design; use five-method checkpoints.")
    }
    if (any(vapply(sim_pip_fields[method_names], function(field)
      length(x[[field]]) != length(x$susie_pip) || !length(x[[field]]), logical(1))))
      stop("Missing or incompatible SNP PIPs for a requested method.")
    mt <- match(method_names, x$metrics$method)
    if (anyNA(mt)) stop("Missing method in the saved metrics.")
    converged <- x$metrics$converged[mt]
    if (length(converged) != length(method_names) || anyNA(converged)) stop("Missing convergence status.")
    assign(key, TRUE, envir = seen)
    if (!all(converged)) {
      audit$nonconverged <- audit$nonconverged + 1L
      if (exclude_nonconverged) {
        audit$excluded_nonconverged <- audit$excluded_nonconverged + 1L
        next
      }
    }

    sets <- lapply(sim_set_fields[method_names], function(field) x[[field]])
    cs <- lapply(sets, function(sets) sets$cs)
    if ("SuSiE-mix" %in% method_names) cs["SuSiE-mix"] <- list(x$cs_mix_as_additive_indices)
    pips <- lapply(sim_pip_fields[method_names], function(field) x[[field]])
    file_seeds[o] <- x$seed
    for (m in seq_along(method_names)) {
      file_calibration[[m]][o, ] <- calibration_bin_totals(pips[[m]], x$true_pos)
      summary <- cs_summary(sets[[m]], cs[[m]], x$true_pos)
      if (summary["n_cs"] > 0 &&
          !isTRUE(all.equal(sets[[m]]$requested_coverage, target_coverage))) {
        stop("The requested CS coverage differs from target_coverage.")
      }
      row_number <- row_number + 1L
      file_rows[[row_number]] <- data.frame(
        scenario = scenario, pve = info$pve, K = K, configuration = configuration,
        seed = x$seed, method = method_names[m], converged = converged[m],
        elbo = if (is.null(x$metrics$elbo)) NA_real_ else x$metrics$elbo[mt[m]],
        niter = if (is.null(x$metrics$niter)) NA_integer_ else x$metrics$niter[mt[m]],
        sigma2 = if (is.null(x$metrics$sigma2)) NA_real_ else x$metrics$sigma2[mt[m]],
        as.list(summary), check.names = FALSE
      )
      group_key <- paste(scenario, info$pve, K, method_names[m], sep = "|")
      counts <- pip_counts(pips[[m]], x$true_pos)
      if (is.null(curve_counts[[group_key]])) {
        curve_counts[[group_key]] <- counts
      } else {
        curve_counts[[group_key]] <- curve_counts[[group_key]] + counts
      }
    }
    audit$included <- audit$included + 1L
  }
  audit_rows[[f]] <- audit
  included_ids <- which(!is.na(file_seeds))
  for (m in seq_along(method_names)) {
    calibration_merge(calibration_state,
      data.frame(scenario = scenario, pve = info$pve, K = K, method = method_names[m]),
      file_seeds[included_ids], file_calibration[[m]][included_ids, , drop = FALSE])
  }
  # Combine each file's small summaries now; do not retain thousands of
  # individual data.frame objects or any of its large saved PIP vectors.
  replicate_rows[[f]] <- if (length(file_rows)) do.call(rbind, file_rows) else NULL
  rm(saved, file_rows)
}

audit <- do.call(rbind, audit_rows)
write.csv(audit, file.path(output_dir, "file_audit.csv"), row.names = FALSE)
if (!sum(audit$included)) stop("No usable simulations; see file_audit.csv.")
replicates <- do.call(rbind, replicate_rows)
rm(replicate_rows, seen)

if (counts_only) {
  part <- list(input_dir = chunk_dir, file_info = file_info, audit = audit,
    replicates = replicates, curve_counts = curve_counts,
    calibration_groups = as.list(calibration_state),
    signature = calibration_source_signature(file_info$file))
  path <- file.path(output_dir, "checkpoint_counts.rds")
  saveRDS(part, path)
  return(invisible(path))
}

# ------------------------------------------------------------
# Save compact counts for analytic intervals and later redraws
# ------------------------------------------------------------

group_vars <- c("scenario", "pve", "K", "method")

# Every causal allocation at a given total K is pooled. If jobs are incomplete,
# allocations with more completed replicates contribute more observations.
# Save the detailed counts so that imbalance is visible.
configuration_counts <- aggregate(list(n_replicates = replicates$seed),
                                  replicates[c(group_vars, "configuration")], length)
write.csv(configuration_counts, file.path(output_dir, "configuration_counts.csv"), row.names = FALSE)
saveRDS(replicates, file.path(output_dir, "replicate_metrics.rds"))

curve_rows <- lapply(names(curve_counts), function(key) {
  fields <- strsplit(key, "|", fixed = TRUE)[[1]]
  counts <- curve_counts[[key]]
  total_causal <- counts[1, "tp"]
  total_null <- counts[1, "fp"]
  if (total_null == 0) stop("ROC is undefined without noncausal SNPs.")
  data.frame(scenario = fields[1], pve = as.numeric(fields[2]),
             K = as.integer(fields[3]), method = fields[4],
             threshold = c(pip_thresholds, Inf),
             tp = counts[, "tp"], fp = counts[, "fp"],
             tpr = counts[, "tp"] / total_causal,
             fpr = counts[, "fp"] / total_null)
})
roc_table <- add_fdr(do.call(rbind, curve_rows))
saveRDS(roc_table, file.path(output_dir, "roc_counts.rds"))
pooled_roc_table <- pool_curve_counts(roc_table)
saveRDS(pooled_roc_table, file.path(output_dir, "roc_counts_all_L.rds"))
rm(curve_counts, curve_rows)
calibration_groups <- as.list(calibration_state)
saveRDS(list(selection = calibration_selection(replicates, method_names),
             signature = calibration_source_signature(file_info$file), groups = calibration_groups),
        file.path(output_dir, "pip_calibration_seed_counts.rds"))
rm(calibration_state)
} else {
  cat("Refreshing figures from saved summaries; no models are fitted.\n")
  audit <- read.csv(file.path(output_dir, "file_audit.csv"), stringsAsFactors = FALSE)
  roc_table <- readRDS(file.path(output_dir, "roc_counts.rds"))
  pooled_roc_table <- readRDS(file.path(output_dir, "roc_counts_all_L.rds"))
  calibration_groups <- collect_calibration(file.path(chunk_dir, audit$file), replicates,
    method_names, file.path(output_dir, "pip_calibration_seed_counts.rds"))
}
cat("Calculating", round(100 * interval_level), "% analytic normal intervals (no bootstrap)...\n")
metric_analysis <- summarize_metrics(replicates, level = interval_level,
  methods = method_names, proportion_n = proportion_ci_n)
summary_table <- metric_analysis$summary
write.csv(summary_table, file.path(output_dir, "metric_summary.csv"), row.names = FALSE)
write.csv(metric_analysis$differences, file.path(output_dir, "method_comparison.csv"), row.names = FALSE)
calibration_table <- calibration_summary(calibration_groups)
pooled_calibration_table <- calibration_summary(calibration_groups, pool_K = TRUE)
write.csv(calibration_table, file.path(output_dir, "pip_calibration.csv"), row.names = FALSE)
write.csv(pooled_calibration_table, file.path(output_dir, "pip_calibration_all_L.csv"), row.names = FALSE)
  invisible(normalizePath(output_dir, winslash = "/", mustWork = TRUE))
}

# Combine disjoint checkpoint batches using the original sufficient statistics.
# This is also used by the optional parallel rebuild command.
combine_publication_summary_parts <- function(project_dir, input_dir, summary_dir, parts) {
  source(file.path(project_dir, "script/simulatio_script_plot/simulation_design.R"), local = TRUE)
  source(file.path(project_dir, "script/simulatio_script_plot/simulation_plot_helpers.R"), local = TRUE)
  source(file.path(project_dir, "script/simulatio_script_plot/simulation_metric_helpers.R"), local = TRUE)
  input_dir <- normalizePath(input_dir, winslash = "/", mustWork = TRUE)
  all_files <- sort(list.files(input_dir, pattern = "\\.RData$", full.names = TRUE))
  all_names <- basename(all_files)
  seen_files <- character()
  replicate_parts <- audit_parts <- info_parts <- list()
  curve_counts <- list()
  calibration_state <- new.env(hash = TRUE, parent = emptyenv())
  for (i in seq_along(parts)) {
    part <- readRDS(parts[i])
    stopifnot(identical(part$input_dir, input_dir))
    names <- basename(part$file_info$file)
    if (anyDuplicated(names) || any(names %in% seen_files) || !all(names %in% all_names))
      stop("Checkpoint batches overlap or include unexpected files.")
    current_files <- file.path(input_dir, names)
    if (!identical(part$signature, calibration_source_signature(current_files)))
      stop("A checkpoint changed after its batch was aggregated.")
    seen_files <- c(seen_files, names)
    replicate_parts[[i]] <- part$replicates
    audit_parts[[i]] <- part$audit
    info_parts[[i]] <- part$file_info
    for (key in names(part$curve_counts)) {
      if (is.null(curve_counts[[key]])) curve_counts[[key]] <- part$curve_counts[[key]] else
        curve_counts[[key]] <- curve_counts[[key]] + part$curve_counts[[key]]
    }
    for (g in part$calibration_groups)
      calibration_merge(calibration_state, g$meta, rownames(g$totals), g$totals)
  }
  if (!setequal(seen_files, all_names)) stop("Checkpoint batches do not cover the full input directory.")
  replicates <- do.call(rbind, replicate_parts)
  # Cross-batch duplicated simulation seeds must not silently be counted twice.
  key <- with(replicates, paste(configuration, pve, seed, method, sep = "|"))
  if (anyDuplicated(key)) stop("Overlapping replicate identities across batches; rebuild serially.")
  file_info <- do.call(rbind, info_parts)
  audit <- do.call(rbind, audit_parts)
  output_dir <- summary_dir
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(audit, file.path(output_dir, "file_audit.csv"), row.names = FALSE)
  method_names <- sim_methods
  interval_level <- .95
  proportion_ci_n <- "denominator"
  pip_thresholds <- sort(unique(c(0, 10^seq(-12, -2, length.out = 301),
    seq(0.01, 0.99, by = 0.001), 1 - 10^seq(-2, -12, length.out = 301), 1)))
add_fdr <- function(counts) {
  discoveries <- counts$tp + counts$fp
  counts$fdr <- ifelse(discoveries > 0, counts$fp / discoveries, 0)
  counts
}

# Stack all L values by summing TP/FP at each common threshold, then recalculate
# rates. Averaging the per-L rates would give different weights to the SNPs.
pool_curve_counts <- function(counts) {
  by <- c("scenario", "pve", "method", "threshold")
  pooled <- aggregate(counts[c("tp", "fp")], counts[by], sum)
  pooled$tpr <- pooled$fpr <- NA_real_
  groups <- split(seq_len(nrow(pooled)),
                  interaction(pooled[c("scenario", "pve", "method")], drop = TRUE))
  for (ids in groups) {
    baseline <- ids[pooled$threshold[ids] == 0]
    if (length(baseline) != 1 || pooled$tp[baseline] <= 0 || pooled$fp[baseline] <= 0) {
      stop("Pooled curves require threshold zero with all causal and noncausal SNPs.")
    }
    pooled$tpr[ids] <- pooled$tp[ids] / pooled$tp[baseline]
    pooled$fpr[ids] <- pooled$fp[ids] / pooled$fp[baseline]
  }
  add_fdr(pooled)
}

group_vars <- c("scenario", "pve", "K", "method")

# Every causal allocation at a given total K is pooled. If jobs are incomplete,
# allocations with more completed replicates contribute more observations.
# Save the detailed counts so that imbalance is visible.
configuration_counts <- aggregate(list(n_replicates = replicates$seed),
                                  replicates[c(group_vars, "configuration")], length)
write.csv(configuration_counts, file.path(output_dir, "configuration_counts.csv"), row.names = FALSE)
saveRDS(replicates, file.path(output_dir, "replicate_metrics.rds"))

curve_rows <- lapply(names(curve_counts), function(key) {
  fields <- strsplit(key, "|", fixed = TRUE)[[1]]
  counts <- curve_counts[[key]]
  total_causal <- counts[1, "tp"]
  total_null <- counts[1, "fp"]
  if (total_null == 0) stop("ROC is undefined without noncausal SNPs.")
  data.frame(scenario = fields[1], pve = as.numeric(fields[2]),
             K = as.integer(fields[3]), method = fields[4],
             threshold = c(pip_thresholds, Inf),
             tp = counts[, "tp"], fp = counts[, "fp"],
             tpr = counts[, "tp"] / total_causal,
             fpr = counts[, "fp"] / total_null)
})
roc_table <- add_fdr(do.call(rbind, curve_rows))
saveRDS(roc_table, file.path(output_dir, "roc_counts.rds"))
pooled_roc_table <- pool_curve_counts(roc_table)
saveRDS(pooled_roc_table, file.path(output_dir, "roc_counts_all_L.rds"))
rm(curve_counts, curve_rows)
calibration_groups <- as.list(calibration_state)
saveRDS(list(selection = calibration_selection(replicates, method_names),
             signature = calibration_source_signature(file_info$file), groups = calibration_groups),
        file.path(output_dir, "pip_calibration_seed_counts.rds"))
rm(calibration_state)
cat("Calculating", round(100 * interval_level), "% analytic normal intervals (no bootstrap)...\n")
metric_analysis <- summarize_metrics(replicates, level = interval_level,
  methods = method_names, proportion_n = proportion_ci_n)
summary_table <- metric_analysis$summary
write.csv(summary_table, file.path(output_dir, "metric_summary.csv"), row.names = FALSE)
write.csv(metric_analysis$differences, file.path(output_dir, "method_comparison.csv"), row.names = FALSE)
calibration_table <- calibration_summary(calibration_groups)
pooled_calibration_table <- calibration_summary(calibration_groups, pool_K = TRUE)
write.csv(calibration_table, file.path(output_dir, "pip_calibration.csv"), row.names = FALSE)
write.csv(pooled_calibration_table, file.path(output_dir, "pip_calibration_all_L.csv"), row.names = FALSE)

  invisible(normalizePath(output_dir, winslash = "/", mustWork = TRUE))
}
