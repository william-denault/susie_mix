# Read-only monitor for the RCC informed-prior run (base R + ggplot2).
# In RStudio:
#   source("~/plot_informed_progress.R")
#   progress <- plot_informed_progress()
# Rerun the second line to refresh. To save PNGs as well:
#   progress <- plot_informed_progress(save_dir = "~/slider_informed_progress")
# Individual plots are in progress$plots; e.g. print(progress$plots$prior_shape).
# No model, fit, prior, history, or scheduler file is changed by this script.

plot_informed_progress <- function(
    project = "/project2/mstephens/wdenault/susie_mix",
    save_dir = NULL, show = TRUE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required.")
  root <- file.path(project, "results_slide_prior_informed_em")
  branch <- file.path(project, "workflows/slider_prior_informed_em")
  if (!dir.exists(root)) stop("Results directory not found: ", root)
  # Character input preserves gene/tissue identifiers such as T and NA.
  read_csv <- function(path) {
    if (!file.exists(path)) return(NULL)
    tryCatch(read.csv(path, colClasses = "character", check.names = FALSE,
                     na.strings = character()), error = function(e) {
      warning("Cannot read ", path, ": ", conditionMessage(e)); NULL
    })
  }
  dirs <- sort(list.files(root, "^iteration_[0-9]{3}$", full.names = TRUE))
  dirs <- dirs[dir.exists(dirs)]
  summary <- read_csv(file.path(root, "iteration_summary.csv"))
  plan <- read_csv(file.path(branch, "stages.csv"))
  iterations <- sort(unique(c(as.integer(sub("iteration_", "", basename(dirs))),
    if (!is.null(summary)) as.integer(summary$iteration),
    if (!is.null(plan)) as.integer(plan$iteration))))
  iterations <- iterations[!is.na(iterations)]
  if (!length(iterations)) stop("No iteration folders or schedule yet; rerun after initialization starts.")

  # Count filenames, without loading the large per-gene RDS fits.
  # Receipts are the final worker markers; this monitor does not revalidate hashes.
  progress <- do.call(rbind, lapply(iterations, function(i) {
    d <- file.path(root, sprintf("iteration_%03d", i))
    manifest <- read_csv(file.path(d, "manifest.csv"))
    s <- if (!is.null(summary)) summary[as.integer(summary$iteration) == i, , drop = FALSE] else data.frame()
    p <- if (!is.null(plan)) plan[as.integer(plan$iteration) == i, , drop = FALSE] else data.frame()
    expected <- if (!is.null(manifest)) nrow(manifest) else if (nrow(s) > 0L) as.integer(s$genes[1]) else NA_integer_
    saved <- sub("\\.rds$", "", list.files(file.path(d, "results"), "\\.rds$"))
    batches <- list.files(file.path(d, "batches"), "^batch_[0-9]+$", full.names = TRUE)
    receipts <- unique(unlist(lapply(batches, function(b)
      sub("\\.json$", "", list.files(file.path(b, "receipts"), "\\.json$")))))
    if (!is.null(manifest)) {
      saved <- intersect(saved, manifest$gene)
      receipts <- intersect(receipts, manifest$gene)
    }
    done <- if (nrow(s) > 0L) as.integer(s$updates_completed[1]) else NA_integer_
    planned <- if (nrow(p) > 0L) nrow(p) else if (nrow(s) > 0L) as.integer(s$updates_planned[1]) else NA_integer_
    data.frame(iteration = i, phase = if (i == 0L) "Fixed-prior initialization" else "Minibatch EM",
      genes_expected = expected, saved_results = length(saved), worker_receipts = length(receipts),
      receipt_percent = if (is.finite(expected) && expected > 0) round(100 * length(receipts) / expected, 1) else NA_real_,
      stages_committed = done, stages_planned = planned,
      status = if (nrow(s) > 0L) s$status[1] else if (dir.exists(file.path(d, "results"))) "prepared" else "planned")
  }))
  cat("\nInformed-prior EM snapshot:", format(Sys.time()), "\n", root, "\n\n")
  print(progress, row.names = FALSE)
  cat("\n000: full cold-start scan, fixed 52% at zero and 3% at each other point.\n",
      "001 onward: prior updates after each completed minibatch; rho = 0.8.\n",
      "Saved results and worker receipts may differ briefly while a worker finishes.\n",
      "Counts are genes, not tissue fits; published stage totals may lag the workers.\n", sep = "")
  if (file.exists(file.path(branch, "ERROR.json"))) {
    cat("\nWorkflow ERROR.json exists:\n")
    cat(readLines(file.path(branch, "ERROR.json"), warn = FALSE), sep = "\n")
  }

  label <- sprintf("%03d", progress$iteration)
  count_data <- rbind(
    data.frame(iteration = label, count = progress$saved_results, type = "Saved gene results"),
    data.frame(iteration = label, count = progress$worker_receipts, type = "Worker receipts"))
  count_data$iteration <- factor(count_data$iteration, levels = label)
  expected_data <- data.frame(iteration = factor(label, levels = label), count = progress$genes_expected)
  plots <- list()
  plots$gene_progress <- ggplot2::ggplot(count_data, ggplot2::aes(iteration, count, fill = type)) +
    ggplot2::geom_col(position = "dodge") +
    ggplot2::geom_point(data = expected_data, ggplot2::aes(iteration, count),
      inherit.aes = FALSE, shape = 95, size = 7, na.rm = TRUE) +
    ggplot2::scale_fill_manual(values = c("Saved gene results" = "#7CB7CE", "Worker receipts" = "#167D8D")) +
    ggplot2::labs(title = "Gene progress by iteration", subtitle = "Black marks: planned genes per scan",
      x = "Iteration (000 = fixed-prior initialization)", y = "Number of genes", fill = NULL) +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom")

  # The root history is cumulative. Do not concatenate per-iteration histories:
  # those also contain earlier iterations, and would duplicate the updates.
  history_files <- c(file.path(root, "prior_history.csv"),
    file.path(rev(dirs), "prior_history.csv"), file.path(branch, "initial_priors.csv"))
  history_files <- history_files[file.exists(history_files)]
  history <- if (length(history_files)) read_csv(history_files[1]) else NULL
  weights <- sprintf("w_%02d", 1:17)
  change <- data.frame()
  change_summary <- data.frame()
  kept <- data.frame()
  if (is.null(history) || !nrow(history)) {
    message("Prior history is not published yet. Gene progress is still available.")
  } else {
    needed <- c("tissue", "iteration", "batch", "stage", "phase", "prior_role", weights)
    if (!all(needed %in% names(history))) stop("Unexpected history columns: ", history_files[1])
    for (nm in c("iteration", "batch", "stage", weights)) history[[nm]] <- as.numeric(history[[nm]])
    # Keep exactly one requested starting prior and completed ONLINE updates.
    # The bootstrap after_update row is only a count-scale initialization, and
    # repeated input rows at the beginning of later scans are not EM updates.
    selected <- (history$stage == 0 & history$prior_role == "input") |
      (history$phase == "minibatch" & history$prior_role == "after_update")
    kept <- history[which(selected), , drop = FALSE]
    kept <- kept[order(kept$stage, kept$tissue), , drop = FALSE]
    if (!nrow(kept) || !any(kept$stage == 0)) stop("Initial prior is missing from the cumulative history.")
    if (anyDuplicated(paste(kept$stage, kept$tissue, sep = "|"))) stop("Duplicate tissue/update in history.")
    w <- as.matrix(kept[, weights, drop = FALSE])
    if (any(!is.finite(w)) || any(w < 0) || any(abs(rowSums(w) - 1) > 1e-6)) stop("Invalid prior probabilities.")
    slider <- seq(-1, 1, length.out = 17)
    grid_columns <- sprintf("slider_%02d", 1:17)
    if (all(grid_columns %in% names(history))) {
      observed_grid <- as.numeric(unlist(history[1, grid_columns], use.names = FALSE))
      if (any(!is.finite(observed_grid)) || any(abs(observed_grid - slider) > 1e-10)) stop("Unexpected slider grid.")
    }
    stages <- sort(unique(kept$stage))
    kept$update_index <- match(kept$stage, stages) - 1L
    tissues <- unique(kept$tissue)
    n_updates <- max(kept$update_index)
    last <- kept[kept$stage == max(kept$stage), , drop = FALSE]
    caption <- if (n_updates == 0L) "No minibatch update yet; the starting prior remains fixed." else
      sprintf("Latest published update: iteration %03d, batch %03d (%d updates)",
        last$iteration[1], last$batch[1], n_updates)
    cat("\n", caption, "\n", sep = "")

    shape <- do.call(rbind, lapply(tissues, function(t) {
      h <- kept[kept$tissue == t, , drop = FALSE]
      chosen <- unique(c(1L, nrow(h)))
      do.call(rbind, lapply(chosen, function(k) data.frame(tissue = t, delta = slider,
        probability = as.numeric(unlist(h[k, weights], use.names = FALSE)),
        snapshot = if (k == 1L) "Start: 52% / 3%" else "Latest published prior")))
    }))
    plots$prior_shape <- ggplot2::ggplot(shape, ggplot2::aes(delta, probability, colour = snapshot)) +
      ggplot2::geom_line(linewidth = 0.7) + ggplot2::geom_point(size = 0.7) +
      ggplot2::facet_wrap(~tissue, ncol = 5) +
      ggplot2::scale_colour_manual(values = c("Start: 52% / 3%" = "grey45", "Latest published prior" = "#167D8D")) +
      ggplot2::labs(title = "Starting and current prior by tissue", subtitle = caption,
        x = "Delta (-1 recessive, 0 additive, +1 dominant)", y = "Prior probability", colour = NULL) +
      ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom", strip.text = ggplot2::element_text(size = 7))

    # These are masses at the exact three grid points, not the total mass on
    # the negative or positive half of the slider grid.
    mass <- do.call(rbind, lapply(c(1L, 9L, 17L), function(k) data.frame(
      tissue = kept$tissue, update = kept$update_index, probability = kept[[weights[k]]],
      component = c("Recessive (delta = -1)", "Additive (delta = 0)", "Dominant (delta = +1)")[match(k, c(1L, 9L, 17L))])))
    mass$component <- factor(mass$component, levels = c("Additive (delta = 0)", "Dominant (delta = +1)", "Recessive (delta = -1)"))
    reference <- data.frame(component = levels(mass$component), probability = c(.52, .03, .03))
    plots$mass_trajectories <- ggplot2::ggplot(mass, ggplot2::aes(update, probability, colour = tissue)) +
      ggplot2::geom_hline(data = reference, ggplot2::aes(yintercept = probability), colour = "grey55", linetype = 2) +
      ggplot2::geom_point(size = 0.7) + ggplot2::facet_wrap(~component, scales = "free_y", ncol = 3) +
      ggplot2::labs(title = "Prior masses over completed minibatches", subtitle = caption,
        x = "Completed minibatch updates (0 = start)", y = "Prior mass", colour = "Tissue") +
      ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 7)) +
      ggplot2::guides(colour = ggplot2::guide_legend(ncol = 4))
    if (n_updates > 0L) {
      plots$mass_trajectories <- plots$mass_trajectories + ggplot2::geom_line(linewidth = 0.4)
      change <- do.call(rbind, lapply(tissues, function(t) {
        h <- kept[kept$tissue == t, , drop = FALSE]
        if (nrow(h) < 2L) return(NULL)
        w <- as.matrix(h[, weights, drop = FALSE])
        data.frame(tissue = t, update = h$update_index[-1], iteration = h$iteration[-1], batch = h$batch[-1],
          L1_change = rowSums(abs(w[-1, , drop = FALSE] - w[-nrow(w), , drop = FALSE])))
      }))
      change_summary <- do.call(rbind, lapply(split(change, change$update), function(z)
        data.frame(update = z$update[1], iteration = z$iteration[1], batch = z$batch[1],
          n_tissues = nrow(z), mean_change = mean(z$L1_change), sd_change = sd(z$L1_change))))
      change_summary <- change_summary[order(change_summary$update), ]
      change_plot <- rbind(
        data.frame(update = change_summary$update, value = change_summary$mean_change, statistic = "Mean L1 change across tissues"),
        data.frame(update = change_summary$update, value = change_summary$sd_change, statistic = "SD of L1 change across tissues"))
      starts <- change_summary[!duplicated(change_summary$iteration), , drop = FALSE]
      plots$prior_change <- ggplot2::ggplot(change_plot, ggplot2::aes(update, value)) +
        ggplot2::geom_vline(data = starts, ggplot2::aes(xintercept = update), colour = "grey80", linetype = 2) +
        ggplot2::geom_point(colour = "#167D8D", size = 1) +
        ggplot2::facet_wrap(~statistic, ncol = 1, scales = "free_y") +
        ggplot2::labs(title = "Change in prior after each minibatch",
          subtitle = "L1 = sum of absolute changes over all 17 probabilities; dashed lines start scans",
          x = "Completed minibatch update", y = "Change") + ggplot2::theme_bw()
      if (n_updates > 1L) plots$prior_change <- plots$prior_change + ggplot2::geom_line(colour = "#167D8D", na.rm = TRUE)
    }
  }
  if (!is.null(save_dir)) {
    save_dir <- path.expand(save_dir)
    # Use a separate plot directory, never a live results/runtime directory.
    dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
    for (nm in names(plots)) ggplot2::ggsave(file.path(save_dir, paste0(nm, ".png")), plots[[nm]],
      width = 14, height = if (nm == "prior_shape") max(5, 2 * ceiling(length(unique(kept$tissue)) / 5)) else 8,
      units = "in", dpi = 150, limitsize = FALSE)
    cat("\nPNG plots saved in:", normalizePath(save_dir, winslash = "/"), "\n")
  }
  if (show) for (p in plots) print(p)
  invisible(list(progress = progress, history = kept, change = change,
                 change_summary = change_summary, plots = plots))
}

# Rscript plot_informed_progress.R [project_directory] [plot_directory]
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  plot_informed_progress(
    project = if (length(args)) args[1] else "/project2/mstephens/wdenault/susie_mix",
    save_dir = if (length(args) > 1L) args[2] else "~/slider_informed_progress",
    show = FALSE)
}
