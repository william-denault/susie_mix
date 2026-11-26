# Run in RStudio. No fits or EM files are changed.
# Thick black: original Smooth mixsqp estimate, BEFORE its uniform blend.
# Thick magenta dashed: actual starting prior (80% Smooth + 20% uniform).
# Thin coloured: EVERY committed update in passes 000 and 001.
# Navy: latest of those updates. Titles use normalized linear-interpolation AUC.

root <- "/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19"
plot_iterations <- 0:1
tail_threshold <- 0.3
show_individuals <- TRUE
tissues_to_plot <- NULL       # NULL = all; or, e.g., "Thyroid"
save_pdf <- FALSE             # optional: save outside the EM result directories
plot_directory <- file.path(path.expand("~"), "slider_prior_plots")

grid <- seq(-1, 1, length.out = 17)
cols <- sprintf("w_%02d", seq_along(grid))

tail_probability_auc <- function(grid, weights, threshold) {
  stopifnot(length(grid) == length(weights), length(grid) >= 2L,
            all(is.finite(grid)), all(diff(grid) > 0),
            all(is.finite(weights)), all(weights >= 0),
            length(threshold) == 1L, is.finite(threshold), threshold >= 0)
  area <- function(lo, hi) {
    lo <- max(lo, min(grid)); hi <- min(hi, max(grid))
    if (lo >= hi) return(0)
    x <- sort(unique(c(lo, grid[grid > lo & grid < hi], hi)))
    y <- approx(grid, weights, xout = x)$y
    sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
  }
  total <- area(min(grid), max(grid))
  if (!is.finite(total) || total <= 0) stop("Prior has zero total area")
  min(1, max(0, (area(min(grid), -threshold) +
                  area(threshold, max(grid))) / total))
}

validate_weights <- function(w, label) {
  w <- as.matrix(w)
  if (!is.numeric(w) || ncol(w) != 17L || any(!is.finite(w)) ||
      any(w < 0) || any(abs(rowSums(w) - 1) > 1e-8))
    stop("Invalid 17-point probability weights: ", label)
  invisible(w)
}

# Exact snapshot used when this EM was prepared. Avoid selecting a newer fit.
source_file <- file.path(root, "inputs/source_comparison.rds")
initial_file <- file.path(root, "initial_priors.csv")
history_file <- file.path(root, "prior_history.csv")
if (!file.exists(source_file) || !file.exists(initial_file))
  stop("Missing source_comparison.rds or initial_priors.csv under root")

comparison <- readRDS(source_file)
initial <- read.csv(initial_file, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c("tissue", cols) %in% names(initial)),
          !anyNA(initial$tissue), !anyDuplicated(initial$tissue), nrow(initial) > 0)
tissues <- initial$tissue
starting <- as.matrix(initial[, cols, drop = FALSE])
rownames(starting) <- tissues
validate_weights(starting, "actual initial prior")

d <- as.data.frame(comparison$weights)
stopifnot(all(c("tissue", "model", "delta", "fitted_mass") %in% names(d)),
          isTRUE(all.equal(comparison$settings$p_cutoff, 0.01)))
d <- d[d$model == "Smooth", , drop = FALSE]
stopifnot(setequal(d$tissue, tissues))
smooth <- t(vapply(tissues, function(t) {
  z <- d[d$tissue == t, , drop = FALSE]
  z <- z[order(z$delta), , drop = FALSE]
  stopifnot(nrow(z) == 17L, all(is.finite(z$delta)),
            max(abs(z$delta - grid)) < 1e-12,
            all(is.finite(z$fitted_mass)), all(z$fitted_mass >= 0),
            abs(sum(z$fitted_mass) - 1) < 1e-8)
  z$fitted_mass / sum(z$fitted_mass)
}, numeric(17)))
dimnames(smooth) <- list(tissues, cols)
validate_weights(smooth, "unblended Smooth estimate")
if (max(abs(starting - (0.8 * smooth + 0.2 / 17))) > 1e-8)
  stop("Saved starting priors do not match 80% Smooth + 20% uniform")
cat("Loaded original Smooth fit:", source_file, "\n")
cat("Confirmed starting prior = 80% fitted mass + 20% uniform.\n")

# Cumulative root history has each committed update once.
if (file.exists(history_file)) {
  history <- read.csv(history_file, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(all(c("iteration", "stage", "prior_role", "tissue", cols) %in% names(history)))
  history <- history[history$iteration %in% plot_iterations &
                       history$prior_role == "updated", , drop = FALSE]
} else {
  history <- initial[FALSE, ]
  history$iteration <- integer(); history$stage <- integer()
  history$prior_role <- character()
}
history <- history[order(history$stage, match(history$tissue, tissues)), , drop = FALSE]
if (anyNA(history[, c("iteration", "stage", "tissue")]) ||
    anyDuplicated(history[, c("stage", "tissue")]))
  stop("History has missing identifiers or duplicate stage/tissue rows")
stages <- sort(unique(history$stage))
for (s in stages) {
  z <- history[history$stage == s, , drop = FALSE]
  if (!setequal(z$tissue, tissues) || length(unique(z$iteration)) != 1L)
    stop("Incomplete update in history: ", s, "; reread after publication finishes")
}
validate_weights(history[, cols, drop = FALSE], "EM history")
stage_colours <- setNames(grDevices::hcl.colors(max(1L, length(stages)), "Viridis"),
                         if (length(stages)) as.character(stages) else "none")
cat("Committed updates plotted:", length(stages), "\n")
if (length(stages)) print(table(unique(history[c("iteration", "stage")])$iteration))

# Receipt counts are live filesystem counts; they may exceed the last heartbeat.
progress <- do.call(rbind, lapply(0:3, function(it) {
  folder <- file.path(root, sprintf("iteration_%03d", it))
  n <- length(list.files(file.path(folder, "completed"), "^gene_[0-9]+\\.json$"))
  data.frame(iteration = sprintf("%03d", it), completed_genes = n,
             checkpoint_files = length(list.files(file.path(folder, "results"), "^gene_[0-9]+\\.rds$")),
             total_genes = 18263L, percent_complete = round(100 * n / 18263, 2))
}))
print(progress, row.names = FALSE)

latest <- starting
latest_stage <- 0L
if (length(stages)) {
  latest_stage <- max(stages)
  z <- history[history$stage == latest_stage, , drop = FALSE]
  latest <- as.matrix(z[match(tissues, z$tissue), cols, drop = FALSE])
  rownames(latest) <- tissues
}
tail_summary <- data.frame(
  tissue = tissues, latest_update = latest_stage,
  smooth_auc_percent = 100 * apply(smooth, 1, tail_probability_auc, grid = grid, threshold = tail_threshold),
  starting_auc_percent = 100 * apply(starting, 1, tail_probability_auc, grid = grid, threshold = tail_threshold),
  latest_auc_percent = 100 * apply(latest, 1, tail_probability_auc, grid = grid, threshold = tail_threshold),
  row.names = NULL
)
cat("\nNormalized linear-interpolation tail areas for |delta| >", tail_threshold, "\n")
print(tail_summary, row.names = FALSE)

legend_labels <- c("Original Smooth mixsqp", "Start: 80% Smooth + 20% uniform",
                   "EM updates: early", "EM updates: late", "Latest EM update")
legend_colours <- c("black", "#C51B7D", stage_colours[1], tail(stage_colours, 1), "#174A7E")
legend_types <- c(1, 2, 1, 1, 1)
legend_widths <- c(3.2, 2.8, 1, 1, 2)
common_ylim <- c(0, 1.08 * max(smooth, starting, as.matrix(history[, cols, drop = FALSE])))

plot_tissue_prior <- function(tissue_name, title_size = 0.85, with_legend = FALSE) {
  stopifnot(tissue_name %in% tissues)
  h <- history[history$tissue == tissue_name, , drop = FALSE]
  w <- as.matrix(h[, cols, drop = FALSE])
  prob <- tail_summary$latest_auc_percent[match(tissue_name, tail_summary$tissue)]
  plot(grid, starting[tissue_name, ], type = "n", ylim = common_ylim,
       main = sprintf("%s\nLatest #%d: AUC(|delta| > %g) = %.2f%%",
                      tissue_name, latest_stage, tail_threshold, prob),
       cex.main = title_size, xlab = "Slider value", ylab = "Prior probability on 17-point grid")
  abline(v = grid, col = "grey92", lty = 3)
  abline(v = 0, col = "grey75")
  if (tail_threshold > 0 && tail_threshold < max(abs(grid)))
    abline(v = c(-tail_threshold, tail_threshold), col = "grey60", lty = 3)
  if (nrow(h)) for (k in seq_len(nrow(h)))
    lines(grid, w[k, ], col = stage_colours[as.character(h$stage[k])], lwd = 0.8)
  lines(grid, smooth[tissue_name, ], col = "black", lwd = 3.2)
  lines(grid, starting[tissue_name, ], col = "#C51B7D", lwd = 2.8, lty = 2)
  if (length(stages)) {
    lines(grid, latest[tissue_name, ], col = "#174A7E", lwd = 2)
    points(grid, latest[tissue_name, ], col = "#174A7E", pch = 16, cex = 0.45)
  }
  if (with_legend) legend("topright", legend = legend_labels, col = legend_colours,
                          lty = legend_types, lwd = legend_widths, bty = "n", cex = 0.8)
  invisible(prob)
}

plot_panel <- function() {
  op <- par(no.readonly = TRUE); on.exit(par(op))
  ncol <- 4L; nrow <- ceiling(length(tissues) / ncol)
  par(mfrow = c(nrow, ncol), mar = c(3, 3.7, 3, 0.8), oma = c(4, 0, 2, 0), mgp = c(2.2, 0.6, 0))
  for (t in tissues) plot_tissue_prior(t, title_size = 0.85)
  # Shared legend in the bottom outer margin, outside the tissue panels.
  par(fig = c(0, 1, 0, 1), new = TRUE, mar = rep(0, 4), oma = rep(0, 4))
  plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  legend(x = 0.5, y = 0.015, xjust = 0.5, yjust = 0.5, ncol = 3, bty = "n",
         legend = legend_labels, col = legend_colours, lty = legend_types,
         lwd = legend_widths, cex = 0.9)
  text(0.5, 0.99, sprintf("Smooth starting priors and all EM updates in passes %s",
                         paste(sprintf("%03d", plot_iterations), collapse = ", ")), cex = 1.1)
}

plot_individuals <- function(selected = tissues) {
  stopifnot(all(selected %in% tissues))
  op <- par(no.readonly = TRUE); on.exit(par(op))
  par(mfrow = c(1, 1), mar = c(4, 4.5, 4, 1), mgp = c(2.7, 0.7, 0))
  for (t in selected) plot_tissue_prior(t, title_size = 1, with_legend = TRUE)
}

# Panel plot. RStudio history arrows retain this when individual plots follow.
plot_panel()
if (is.null(tissues_to_plot)) tissues_to_plot <- tissues
if (show_individuals) plot_individuals(tissues_to_plot)

if (save_pdf) {
  dir.create(plot_directory, recursive = TRUE, showWarnings = FALSE)
  stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  pdf(file.path(plot_directory, paste0("prior_comparison_panel_", stamp, ".pdf")), width = 18, height = 17)
  tryCatch(plot_panel(), finally = dev.off())
  pdf(file.path(plot_directory, paste0("prior_comparison_individuals_", stamp, ".pdf")), width = 10, height = 7)
  tryCatch(plot_individuals(tissues_to_plot), finally = dev.off())
  write.csv(tail_summary, file.path(plot_directory, paste0("tail_auc_", stamp, ".csv")), row.names = FALSE)
  cat("Plots saved under:", plot_directory, "\n")
}

# Optional after running the script:
# plot_tissue_prior("Thyroid", title_size = 1, with_legend = TRUE)
# comparison$weights   # original smooth/unimodal fitted masses and starting priors
# tail_summary         # original, blended-start and latest tail-area approximations
# The y-axis shows discrete masses. Tail AUC is a continuous approximation,
# normalized by the WHOLE interpolated area; it is not the discrete tail sum.
