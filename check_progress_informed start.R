# Read-only progress report for the current smooth-prior minibatch EM.
# Run the whole file in RStudio; rerun the final call to refresh.

check_minibatch_progress <- function(root, make_plots = TRUE) {
  if (!dir.exists(root)) stop("Results folder not found: ", root)
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("This script requires jsonlite.")
  if (make_plots && !requireNamespace("ggplot2", quietly = TRUE)) stop("This script requires ggplot2 for plots.")
  read_json <- function(name) {
    path <- file.path(root, name)
    if (!file.exists(path)) return(NULL)
    jsonlite::fromJSON(path, simplifyVector = FALSE)
  }
  cfg <- read_json("config.json")
  if (is.null(cfg)) stop("The run's config.json is not available yet.")
  iterations <- sprintf("iteration_%03d", seq_len(cfg$passes)-1L)

  # Completion receipts count finished genes; RDS files can be partial checkpoints.
  count_files <- function(iteration, directory, extension) length(list.files(
    file.path(root, iteration, directory), pattern = paste0("^gene_[0-9]+[.]", extension, "$")))
  completed <- vapply(iterations, count_files, integer(1), directory = "completed", extension = "json")
  saved <- vapply(iterations, count_files, integer(1), directory = "results", extension = "rds")
  counts <- data.frame(iteration = iterations, completed_genes = completed,
                       checkpoint_files = saved, unfinished_checkpoints = pmax(0L, saved-completed),
                       total_genes = cfg$expected_genes, percent_complete = round(100*completed/cfg$expected_genes, 2), row.names = NULL)
  cat("Results:", root, "\n\n")
  print(counts, row.names = FALSE)
  cat("\nAn unfinished checkpoint is not necessarily a currently running job.\n")

  # Controller snapshot: worker counts only, excluding controllers.
  hb <- read_json("heartbeat.json")
  done <- read_json("DONE.json"); paused <- read_json("PAUSED.json"); error <- read_json("ERROR.json")
  preflight <- read_json("PREFLIGHT_PASS.json")
  cat("Three-gene preflight:", if (is.null(preflight)) "not yet marked as passed" else "PASSED", "\n")
  if (!is.null(hb)) {
    stamp <- as.POSIXct(hb$time, origin = "1970-01-01", tz = "UTC")
    age <- as.numeric(difftime(Sys.time(), stamp, units = "mins"))
    cat("Heartbeat:", format(stamp, "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"),
        sprintf("(%.1f minutes ago)\n", age))
    cat(sprintf("Iteration %03d / batch %03d\n", hb$iteration, hb$batch))
    if (!is.null(hb$batch_completed)) cat("Completed in current batch:", hb$batch_completed, "/", hb$batch_total, "\n")
    cat("Workers at heartbeat: running", hb$running, "| pending", hb$pending, "| exhausted failures", hb$failed, "\n")
    cat("Committed updates:", hb$committed_updates, "/", hb$total_updates, "\n")
    if (age > 5 && is.null(done) && is.null(paused) && is.null(error))
      cat("Heartbeat is older than 5 minutes. These are saved counts; check the bundle's status.sh for current status.\n")
  } else cat("No heartbeat yet; preparation/controller may still be pending.\n")
  if (!is.null(done)) cat("Run COMPLETE:", done$passes, "passes;", done$updates, "updates.\n")
  if (!is.null(paused)) cat("Run PAUSED after update", paused$stage, "\n")
  if (!is.null(error)) {cat("ERROR.json:\n");print(error)}

  # Use the ROOT history: it contains the initial prior and all committed updates.
  # Current schema uses prior_role='initial'/'updated'; no phase/update_method fields.
  history_file <- file.path(root, "prior_history.csv")
  answer <- list(counts = counts, heartbeat = hb, preflight = preflight,
                 history = NULL, changes = data.frame(), update_summary = data.frame(), plots = list())
  if (!file.exists(history_file)) {
    cat("Prior history is not available yet. Rerun after preparation finishes.\n")
    return(invisible(answer))
  }
  history <- read.csv(history_file, stringsAsFactors = FALSE, check.names = FALSE)
  cols <- sprintf("w_%02d", 1:17); grid <- seq(-1, 1, length.out = 17)
  stopifnot(all(c("iteration", "batch", "stage", "prior_role", "tissue", cols) %in% names(history)))
  history <- history[history$prior_role %in% c("initial", "updated"), , drop = FALSE]
  history <- history[order(history$stage, history$tissue), , drop = FALSE]
  stopifnot(nrow(history) > 0, !anyDuplicated(history[c("tissue", "stage")]))
  stages <- sort(unique(history$stage)); tissues <- unique(history$tissue)
  stopifnot(identical(as.integer(stages), seq.int(0L, max(stages))),
            all(table(history$stage) == length(tissues)))
  W <- as.matrix(history[, cols, drop = FALSE])
  stopifnot(all(is.finite(W)), all(W >= 0), max(abs(rowSums(W)-1)) < 1e-8)
  answer$history <- history
  cat("Latest published prior update:", max(stages), "\n")
  if (!is.null(hb) && !is.null(hb$committed_updates) && hb$committed_updates != max(stages))
    cat("Heartbeat and prior history show different update numbers; they are published separately. Refresh to compare.\n")
  updates <- unique(history[history$stage > 0, c("iteration", "batch", "stage"), drop = FALSE])
  update_counts <- data.frame(iteration = iterations,
                              prior_updates = tabulate(updates$iteration+1L, nbins = cfg$passes),
                              planned_updates = ceiling(cfg$expected_genes/cfg$batch_size))
  print(update_counts, row.names = FALSE)

  # L1 distance between consecutive priors, preserving the cross-pass transition.
  pieces <- lapply(tissues, function(tissue) {
    h <- history[history$tissue == tissue, ];h <- h[order(h$stage), ]
    if (nrow(h) < 2L) return(NULL)
    w <- as.matrix(h[, cols, drop = FALSE]); newer <- seq.int(2L, nrow(h))
    data.frame(tissue = tissue, update = h$stage[newer], iteration = h$iteration[newer],
               batch = h$batch[newer], diff = rowSums(abs(w[newer, , drop = FALSE]-w[newer-1L, , drop = FALSE])))
  })
  pieces <- Filter(Negate(is.null), pieces)
  changes <- if (length(pieces)) do.call(rbind, pieces) else data.frame()
  if (nrow(changes)) {
    changes <- changes[order(changes$update, changes$tissue), ];row.names(changes) <- NULL
    summary <- do.call(rbind, lapply(split(changes, changes$update), function(z) data.frame(
      update = z$update[1], iteration = z$iteration[1], batch = z$batch[1],
      n_tissues = nrow(z), mean_diff = mean(z$diff), sd_diff = if (nrow(z)>1) sd(z$diff) else NA_real_,
      max_diff = max(z$diff))))
    summary <- summary[order(summary$update), ];row.names(summary) <- NULL
    answer$changes <- changes;answer$update_summary <- summary
    cat("\nMost recent prior changes:\n");print(tail(summary, 10), row.names = FALSE)
  } else cat("\nThis history contains only the starting prior. Gene fits can be running before updated priors are published.\n")
  if (!make_plots) return(invisible(answer))

  # Convergence-style plots: the L1 change and its mean/SD across tissues.
  # With fixed rho and different batches these changes need not decrease monotonically.
  if (nrow(changes)) {
    changes$pass <- factor(changes$iteration+1L)
    p <- ggplot2::ggplot(changes, ggplot2::aes(update, diff))
    if (max(changes$update) > 1) p <- p + ggplot2::geom_line(ggplot2::aes(group = tissue), colour = "grey65", linewidth = .4)
    p <- p + ggplot2::geom_point(ggplot2::aes(colour = pass), size = 1) +
      ggplot2::facet_wrap(~tissue, ncol = 4) + ggplot2::theme_bw() +
      ggplot2::labs(x = "Global minibatch update", y = "Sum of absolute prior changes", colour = "Pass",
                    title = "Prior change after each minibatch")
    answer$plots$change_by_tissue <- p
    summary$pass <- factor(summary$iteration+1L)
    for (metric in c("mean_diff", "sd_diff")) {
      z <- summary;z$value <- z[[metric]];z <- z[is.finite(z$value), , drop = FALSE]
      if (!nrow(z)) next
      p <- ggplot2::ggplot(z, ggplot2::aes(update, value))
      if (nrow(z)>1) p <- p + ggplot2::geom_line(colour = "grey60")
      p <- p + ggplot2::geom_point(ggplot2::aes(colour = pass), size = 1.8) +
        ggplot2::theme_bw() + ggplot2::labs(x = "Global minibatch update", colour = "Pass",
                                            y = if (metric == "mean_diff") "Mean prior change across tissues" else "SD of prior change across tissues")
      first <- z[z$batch == 1L, , drop = FALSE]
      p <- p + ggplot2::geom_point(data = first, shape = 8, colour = "red", size = 3) +
        ggplot2::labs(caption = "Red stars mark the first update of each pass.")
      answer$plots[[metric]] <- p
    }
  }

  # Prior trajectories: initial prior + every update; black = latest snapshot.
  long <- history[rep(seq_len(nrow(history)), each = 17), c("tissue", "iteration", "batch", "stage")]
  long$delta <- rep(grid, nrow(history));long$probability <- as.vector(t(W))
  p <- ggplot2::ggplot(long, ggplot2::aes(delta, probability, group = interaction(tissue, stage), colour = stage)) +
    ggplot2::geom_vline(xintercept = grid, linetype = "dashed", colour = "grey85", linewidth = .25) +
    ggplot2::geom_line(linewidth = .45, alpha = .65) +
    ggplot2::scale_colour_viridis_c(name = "Global update", option = "C", limits = c(0, max(1, max(stages)))) +
    ggplot2::facet_wrap(~tissue, ncol = 4) +
    ggplot2::scale_y_continuous(limits = c(0, NA), labels = function(x) paste0(format(100*x, trim = TRUE, digits = 3), "%")) +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank()) +
    ggplot2::labs(x = "Slider value", y = "Slider prior probability", title = "Smooth-start minibatch EM: prior history")
  initial <- long[long$stage == 0, ];latest <- long[long$stage == max(stages), ]
  p <- p + ggplot2::geom_line(data = initial, colour = "black", linetype = "dashed", linewidth = .6)
  if (max(stages)>0) {
    p <- p + ggplot2::geom_line(data = latest, colour = "black", linewidth = .8) +
      ggplot2::geom_point(data = latest, colour = "black", size = .8) +
      ggplot2::labs(subtitle = paste("Latest committed update:", max(stages)),
                    caption = "Dashed black: starting prior. Solid black: latest committed prior. Colours: all minibatch updates.")
  } else p <- p + ggplot2::labs(subtitle = "Starting prior only: no minibatch update committed yet")
  answer$plots$prior_history <- p
  for (p in answer$plots) print(p)
  invisible(answer)
}

# RUN / REFRESH ----
{
  root <- "/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19"
  progress <- check_minibatch_progress(root)
  # RStudio's Plots arrows let you move between the generated plots.
  # Re-display one: print(progress$plots$prior_history)
  # Refresh counts only: progress <- check_minibatch_progress(root, make_plots = FALSE)
}
