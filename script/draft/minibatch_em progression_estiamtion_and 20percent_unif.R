# Run in RStudio. Reads saved results only; no fitting, submission or EM changes.
# First displays EM monitoring. Then run the plotting calls at the bottom.
# Original Smooth and Unimodal estimates come from the SAME source snapshot.

# Settings ---------------------------------------------------------------
root <- "/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19"
plot_iterations <- 0:1
tail_threshold <- 0.3
show_prior_plots <- FALSE    # FALSE: inspect monitoring before generating priors
show_individuals <- FALSE    # TRUE: also generate all individual prior plots
tissues_to_plot <- NULL      # NULL = all; alternatively c("Thyroid", "Kidney")
plot_directory <- file.path(path.expand("~"), "slider_prior_plots")

grid <- seq(-1, 1, length.out = 17)
cols <- sprintf("w_%02d", seq_along(grid))
stopifnot(length(plot_iterations) > 0, !anyNA(plot_iterations),
          all(plot_iterations >= 0), all(plot_iterations == as.integer(plot_iterations)),
          length(tail_threshold) == 1, is.finite(tail_threshold), tail_threshold >= 0)
plot_iterations <- sort(unique(plot_iterations))

# Exact trapezoidal integration of the linear curve, including off-grid cutoffs.
# Dividing by its full area makes this a probability, irrespective of ordinate scale.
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
  if (ncol(w) != 17L) stop("Expected 17 probability columns: ", label)
  if (!nrow(w)) return(invisible(w))
  if (!is.numeric(w) || any(!is.finite(w)) ||
      any(w < 0) || any(abs(rowSums(w) - 1) > 1e-8))
    stop("Invalid 17-point probabilities: ", label)
  invisible(w)
}

# Load the exact saved source used for this EM ------------------------------
source_file <- file.path(root, "inputs/source_comparison.rds")
initial_file <- file.path(root, "initial_priors.csv")
history_file <- file.path(root, "prior_history.csv")
if (!file.exists(source_file) || !file.exists(initial_file))
  stop("Missing source_comparison.rds or initial_priors.csv under root")
comparison <- readRDS(source_file)
initial <- read.csv(initial_file, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c("tissue", cols) %in% names(initial)),
          !anyNA(initial$tissue), !anyDuplicated(initial$tissue), nrow(initial) > 0,
          isTRUE(all.equal(comparison$settings$p_cutoff, 0.01)))
tissues <- initial$tissue
if (is.null(tissues_to_plot)) tissues_to_plot <- tissues
stopifnot(length(tissues_to_plot) > 0, all(tissues_to_plot %in% tissues))
starting <- as.matrix(initial[, cols, drop = FALSE])
rownames(starting) <- tissues
validate_weights(starting, "actual starting prior")

saved_weights <- as.data.frame(comparison$weights)
diagnostics <- as.data.frame(comparison$diagnostics)
stopifnot(all(c("tissue", "model", "delta", "fitted_mass") %in% names(saved_weights)),
          all(c("tissue", "model", "accepted") %in% names(diagnostics)))
accepted_fit <- function(t, model) {
  z <- diagnostics[diagnostics$tissue == t & diagnostics$model == model, , drop = FALSE]
  nrow(z) == 1L && isTRUE(z$accepted[1])
}
extract_mass <- function(model) {
  ans <- t(vapply(tissues, function(t) {
    if (!accepted_fit(t, model)) return(rep(NA_real_, 17))
    z <- saved_weights[saved_weights$tissue == t & saved_weights$model == model, , drop = FALSE]
    z <- z[order(z$delta), , drop = FALSE]
    stopifnot(nrow(z) == 17L, all(is.finite(z$delta)),
              max(abs(z$delta - grid)) < 1e-12)
    validate_weights(matrix(z$fitted_mass, nrow = 1), paste(t, model))
    z$fitted_mass / sum(z$fitted_mass)
  }, numeric(17)))
  dimnames(ans) <- list(tissues, cols)
  ans
}
smooth <- extract_mass("Smooth")
unimodal <- extract_mass("Unimodal")
validate_weights(smooth, "unblended Smooth estimate")
if (max(abs(starting - (0.8 * smooth + 0.2 / 17))) > 1e-8)
  stop("Saved starting priors do not match 80% Smooth + 20% uniform")
unavailable <- tissues[!apply(is.finite(unimodal), 1, all)]
if (length(unavailable))
  warning("No accepted Unimodal fit for: ", paste(unavailable, collapse = ", "),
          ". Its curve is omitted and its tail probability is NA; no uniform fallback is plotted.")
if ("profile_complete" %in% names(diagnostics)) {
  incomplete <- diagnostics$tissue[diagnostics$model == "Unimodal" &
                                     diagnostics$accepted & !diagnostics$profile_complete]
  if (length(incomplete)) warning("Incomplete mode search for: ", paste(incomplete, collapse = ", "))
}
cat("Original fitted priors:", source_file, "\n")
cat("Verified starting prior = 80% Smooth + 20% uniform.\n")
cat("Saved Unimodal candidate modes:", comparison$settings$unimodal_modes, "\n")

# Saved continuous densities; these are distinct from interpolated grid masses.
densities <- as.data.frame(comparison$densities)
stopifnot(all(c("tissue", "model", "delta", "density") %in% names(densities)))
get_density <- function(t, model) {
  if (!accepted_fit(t, model)) return(NULL)
  z <- densities[densities$tissue == t & densities$model == model, , drop = FALSE]
  z <- z[order(z$delta), , drop = FALSE]
  stopifnot(nrow(z) >= 2L, all(is.finite(z$delta)), all(diff(z$delta) > 0),
            abs(z$delta[1] + 1) < 1e-12, abs(tail(z$delta, 1) - 1) < 1e-12,
            all(is.finite(z$density)), all(z$density >= 0), sum(z$density) > 0)
  z
}

# Load cumulative EM history ONCE ------------------------------------------
if (file.exists(history_file)) {
  all_history <- read.csv(history_file, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(all(c("iteration", "stage", "prior_role", "tissue", cols) %in% names(all_history)),
            !anyNA(all_history[, c("iteration", "stage", "prior_role", "tissue")]))
  all_history <- all_history[all_history$prior_role == "updated" &
                               all_history$iteration <= max(plot_iterations), , drop = FALSE]
} else {
  all_history <- initial[FALSE, ]
  all_history$iteration <- integer(); all_history$stage <- integer()
  all_history$prior_role <- character()
}
all_history <- all_history[order(all_history$stage, match(all_history$tissue, tissues)), , drop = FALSE]
if (anyDuplicated(all_history[, c("stage", "tissue")])) stop("Duplicate update/tissue rows")
all_stages <- sort(unique(all_history$stage))
if (length(all_stages) && !identical(as.integer(all_stages), seq_len(max(all_stages))))
  stop("History has missing updates. Reread the cumulative root history after publication.")
for (s in all_stages) {
  z <- all_history[all_history$stage == s, , drop = FALSE]
  if (!setequal(z$tissue, tissues) || length(unique(z$iteration)) != 1L)
    stop("Incomplete update in history: ", s, "; rerun after publication finishes")
}
validate_weights(all_history[, cols, drop = FALSE], "EM history")
history <- all_history[all_history$iteration %in% plot_iterations, , drop = FALSE]
stages <- sort(unique(history$stage))
stage_colours <- setNames(grDevices::hcl.colors(max(1L, length(stages)), "Viridis"),
                          if (length(stages)) as.character(stages) else "none")
cat("Committed updates selected:", length(stages), "\n")
if (length(stages)) print(table(unique(history[c("iteration", "stage")])$iteration))

progress <- do.call(rbind, lapply(plot_iterations, function(it) {
  folder <- file.path(root, sprintf("iteration_%03d", it))
  n <- length(list.files(file.path(folder, "completed"), "^gene_[0-9]+\\.json$"))
  data.frame(iteration = sprintf("%03d", it), completed_genes = n,
             checkpoint_files = length(list.files(file.path(folder, "results"), "^gene_[0-9]+\\.rds$")),
             total_genes = 18263L, percent_complete = round(100 * n / 18263, 2))
}))
print(progress, row.names = FALSE)
cat("Checkpoints need not be completed fits. Counts can be newer than the history snapshot.\n")

# Monitoring: sum of absolute changes, using the ACTUAL preceding update.
# Includes initial -> first update and the change crossing 000 -> 001.
monitoring <- data.frame(tissue = character(), update = integer(), iteration = integer(), diff = numeric())
previous <- starting
for (s in all_stages) {
  z <- all_history[all_history$stage == s, , drop = FALSE]
  current <- as.matrix(z[match(tissues, z$tissue), cols, drop = FALSE])
  if (z$iteration[1] %in% plot_iterations)
    monitoring <- rbind(monitoring, data.frame(tissue = tissues, update = s,
                                               iteration = z$iteration[1], diff = rowSums(abs(current - previous))))
  previous <- current
}
monitoring_summary <- data.frame(update = integer(), iteration = integer(),
                                 n_tissues = integer(), mean_diff = numeric(), sd_diff = numeric())
if (nrow(monitoring)) monitoring_summary <- do.call(rbind, lapply(stages, function(s) {
  z <- monitoring[monitoring$update == s, , drop = FALSE]
  data.frame(update = s, iteration = z$iteration[1], n_tissues = nrow(z),
             mean_diff = mean(z$diff), sd_diff = if (nrow(z) > 1) sd(z$diff) else NA_real_)
}))

plot_monitoring <- function() {
  op <- par(no.readonly = TRUE); on.exit({layout(1); par(op)})
  if (!nrow(monitoring)) {plot.new(); text(.5, .5, "No committed updates yet"); return(invisible(NULL))}
  layout(matrix(1:3, ncol = 1), heights = c(1.6, 1, 1))
  par(mar = c(4, 4.5, 2.5, 1), oma = c(1.8, 0, 2, 0), mgp = c(2.3, .7, 0))
  first <- monitoring_summary[!duplicated(monitoring_summary$iteration), , drop = FALSE]
  xr <- range(c(0, stages))
  tc <- setNames(grDevices::hcl.colors(length(tissues), "Dark 3"), tissues)
  plot(xr, c(0, max(1e-8, monitoring$diff) * 1.1), type = "n", xlab = "",
       ylab = "Sum of absolute changes", main = "Change per tissue (one curve per tissue)")
  abline(v = first$update, col = "grey70", lty = 3)
  for (t in tissues) {
    z <- monitoring[monitoring$tissue == t, ]
    lines(z$update, z$diff, col = tc[t], type = "o", pch = 16, cex = .25)
  }
  legend("topright", legend = paste0("First update labelled iteration ", sprintf("%03d", first$iteration),
                                     ": #", first$update), bty = "n", cex = .8)
  for (field in c("mean_diff", "sd_diff")) {
    y <- monitoring_summary[[field]]
    plot(monitoring_summary$update, y, type = "o", pch = 16, cex = .6, col = "#0072B2",
         xlim = xr, ylim = c(0, max(c(1e-8, y), na.rm = TRUE) * 1.15),
         xlab = if (field == "sd_diff") "Prior update" else "",
         ylab = if (field == "mean_diff") "Mean change" else "SD of change",
         main = if (field == "mean_diff") "Mean change across tissues" else "SD of change across tissues")
    abline(v = first$update, col = "grey70", lty = 3)
    points(first$update, first[[field]], pch = 8, cex = 1.2, col = "#D55E00")
  }
  mtext(paste0("EM monitoring: iterations ", paste(sprintf("%03d", plot_iterations), collapse = ", ")),
        outer = TRUE, side = 3, line = .5, font = 2)
  mtext("Stars mark first updates with each iteration label, not completed-pass barriers. Smaller steps alone do not prove convergence.",
        outer = TRUE, side = 1, line = .2, cex = .7)
  invisible(monitoring_summary)
}

# Tail probabilities ------------------------------------------------------
latest <- starting; latest_stage <- 0L
if (length(stages)) {
  latest_stage <- max(stages)
  z <- history[history$stage == latest_stage, , drop = FALSE]
  latest <- as.matrix(z[match(tissues, z$tissue), cols, drop = FALSE])
  rownames(latest) <- tissues
}
mass_tail <- function(w) if (any(!is.finite(w))) NA_real_ else
  100 * tail_probability_auc(grid, w, tail_threshold)
density_tail <- function(t, model) {
  z <- get_density(t, model)
  if (is.null(z)) NA_real_ else 100 * tail_probability_auc(z$delta, z$density, tail_threshold)
}
tail_summary <- data.frame(
  tissue = tissues, threshold = tail_threshold, latest_update = latest_stage,
  smooth_grid_auc_percent = apply(smooth, 1, mass_tail),
  unimodal_grid_auc_percent = apply(unimodal, 1, mass_tail),
  starting_grid_auc_percent = apply(starting, 1, mass_tail),
  latest_grid_auc_percent = apply(latest, 1, mass_tail),
  smooth_density_percent = vapply(tissues, density_tail, numeric(1), model = "Smooth"),
  unimodal_density_percent = vapply(tissues, density_tail, numeric(1), model = "Unimodal"),
  row.names = NULL)
cat("\nTail probabilities (%) for |delta| >", tail_threshold, "\n")
print(tail_summary, row.names = FALSE, digits = 5)
cat("grid_auc: normalized line through 17 masses. density: saved continuous kernel density (fine-grid quadrature).\n")
cat("These are two different continuous approximations; neither changes the discrete EM prior.\n")

# Prior plots -------------------------------------------------------------
legend_labels <- c("Original Smooth", "Original Unimodal", "Start: 80% Smooth + 20% uniform",
                   "EM updates: early", "EM updates: late", "Latest EM update")
legend_colours <- c("black", "#D55E00", "#C51B7D", stage_colours[1], tail(stage_colours, 1), "#174A7E")
legend_types <- c(1, 4, 2, 1, 1, 1)
legend_widths <- c(3.2, 3.2, 2.8, 1, 1, 2)
common_ylim <- c(0, 1.12 * max(smooth, unimodal, starting,
                               as.matrix(history[, cols, drop = FALSE]), na.rm = TRUE))
percent_label <- function(x) ifelse(is.finite(x), sprintf("%.2f%%", x), "unavailable")

plot_tissue_prior <- function(tissue_name, title_size = .85, with_legend = FALSE) {
  stopifnot(tissue_name %in% tissues)
  h <- history[history$tissue == tissue_name, , drop = FALSE]
  w <- as.matrix(h[, cols, drop = FALSE])
  p <- tail_summary[tail_summary$tissue == tissue_name, ]
  title <- sprintf("%s\n17-point AUC(|delta| > %g): latest #%d = %s\nSmooth %s; Unimodal %s",
                   tissue_name, tail_threshold, latest_stage, percent_label(p$latest_grid_auc_percent),
                   percent_label(p$smooth_grid_auc_percent), percent_label(p$unimodal_grid_auc_percent))
  plot(grid, starting[tissue_name, ], type = "n", ylim = common_ylim,
       main = title, cex.main = title_size, xlab = "Slider value", ylab = "Prior mass on 17-point grid")
  abline(v = grid, col = "grey92", lty = 3)
  abline(v = 0, col = "grey75")
  if (tail_threshold > 0 && tail_threshold < 1)
    abline(v = c(-tail_threshold, tail_threshold), col = "grey60", lty = 3)
  if (nrow(h)) for (k in seq_len(nrow(h)))
    lines(grid, w[k, ], col = stage_colours[as.character(h$stage[k])], lwd = .8)
  lines(grid, smooth[tissue_name, ], col = "black", lwd = 3.2)
  if (all(is.finite(unimodal[tissue_name, ])))
    lines(grid, unimodal[tissue_name, ], col = "#D55E00", lwd = 3.2, lty = 4)
  lines(grid, starting[tissue_name, ], col = "#C51B7D", lwd = 2.8, lty = 2)
  if (length(stages)) {
    lines(grid, latest[tissue_name, ], col = "#174A7E", lwd = 2)
    points(grid, latest[tissue_name, ], col = "#174A7E", pch = 16, cex = .45)
  }
  if (with_legend) legend("topright", legend = legend_labels, col = legend_colours,
                          lty = legend_types, lwd = legend_widths, bty = "n", cex = .75)
  invisible(p)
}

# Actual fitted densities, before the starting-prior blend.
plot_tissue_density <- function(tissue_name, title_size = .85, with_legend = FALSE) {
  stopifnot(tissue_name %in% tissues)
  sf <- get_density(tissue_name, "Smooth"); uf <- get_density(tissue_name, "Unimodal")
  p <- tail_summary[tail_summary$tissue == tissue_name, ]
  title <- sprintf("%s\nDensity P(|delta| > %g)\nSmooth %s; Unimodal %s", tissue_name, tail_threshold,
                   percent_label(p$smooth_density_percent), percent_label(p$unimodal_density_percent))
  plot(sf$delta, sf$density, type = "n", ylim = c(0, 1.12 * max(sf$density, uf$density)),
       main = title, cex.main = title_size, xlab = "Slider value", ylab = "Fitted density")
  abline(v = grid, col = "grey92", lty = 3); abline(v = 0, col = "grey75")
  if (tail_threshold > 0 && tail_threshold < 1)
    abline(v = c(-tail_threshold, tail_threshold), col = "grey60", lty = 3)
  lines(sf$delta, sf$density, col = "black", lwd = 2.5)
  if (!is.null(uf)) lines(uf$delta, uf$density, col = "#D55E00", lwd = 2.5, lty = 4)
  if (with_legend) legend("topright", c("Original Smooth", "Original Unimodal"),
                          col = c("black", "#D55E00"), lty = c(1, 4), lwd = 2.5, bty = "n")
  invisible(p)
}

panel_layout <- function(kind, selected) {
  stopifnot(length(selected) > 0, all(selected %in% tissues))
  op <- par(no.readonly = TRUE); on.exit(par(op))
  nc <- min(4L, length(selected)); nr <- ceiling(length(selected) / nc)
  par(mfrow = c(nr, nc), mar = c(3, 3.7, 4.3, .8), oma = c(4, 0, 2, 0), mgp = c(2.2, .6, 0))
  for (t in selected) {
    if (kind == "density") plot_tissue_density(t) else plot_tissue_prior(t)
  }
  par(fig = c(0, 1, 0, 1), new = TRUE, mar = rep(0, 4), oma = rep(0, 4))
  plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  keep <- if (kind == "density") 1:2 else seq_along(legend_labels)
  legend(x = .5, y = .017, xjust = .5, yjust = .5, ncol = 3, bty = "n",
         legend = legend_labels[keep], col = legend_colours[keep], lty = legend_types[keep],
         lwd = legend_widths[keep], cex = .85)
  title <- if (kind == "density") "Original fitted densities (before blending); separate y-scales" else
    paste0("Original priors, blended start and every committed update in iterations ",
           paste(sprintf("%03d", plot_iterations), collapse = ", "))
  text(.5, .989, title, cex = 1.05)
}
plot_panel <- function(selected = tissues_to_plot) panel_layout("prior", selected)
plot_density_panel <- function(selected = tissues_to_plot) panel_layout("density", selected)

plot_individuals <- function(selected = tissues_to_plot, density = FALSE) {
  stopifnot(length(selected) > 0, all(selected %in% tissues))
  op <- par(no.readonly = TRUE); on.exit(par(op))
  par(mfrow = c(1, 1), mar = c(4, 4.5, 5, 1), mgp = c(2.7, .7, 0))
  for (t in selected) {
    if (density) plot_tissue_density(t, 1, TRUE) else plot_tissue_prior(t, 1, TRUE)
  }
}

# Save only when explicitly called; output goes outside the EM result folder.
save_all_plots <- function(directory = plot_directory, selected = tissues_to_plot) {
  stopifnot(length(selected) > 0, all(selected %in% tissues))
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(directory, paste0("monitoring_priors_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  if (dir.exists(dest)) stop("Output already exists: ", dest)
  dir.create(dest)
  draw_pdf <- function(name, width, height, draw) {
    pdf(file.path(dest, name), width = width, height = height)
    on.exit(dev.off()); draw()
  }
  height <- max(7, 2.4 * ceiling(length(selected) / 4) + 1.5)
  draw_pdf("01_em_monitoring.pdf", 13, 10, plot_monitoring)
  draw_pdf("02_original_densities.pdf", 18, height, function() plot_density_panel(selected))
  draw_pdf("03_prior_history_panel.pdf", 18, height, function() plot_panel(selected))
  draw_pdf("04_prior_history_individuals.pdf", 11, 8, function() plot_individuals(selected))
  draw_pdf("05_density_individuals.pdf", 11, 8, function() plot_individuals(selected, density = TRUE))
  write.csv(tail_summary, file.path(dest, "tail_probabilities_percent.csv"), row.names = FALSE)
  write.csv(monitoring, file.path(dest, "em_change_per_tissue.csv"), row.names = FALSE)
  write.csv(monitoring_summary, file.path(dest, "em_change_summary.csv"), row.names = FALSE)
  write.csv(progress, file.path(dest, "gene_progress.csv"), row.names = FALSE)
  cat("Saved plots and tables to:", dest, "\n")
  invisible(dest)
}

# FIRST: monitoring. Rerun/source the script to refresh the files and settings.
plot_monitoring()
if (show_prior_plots) {plot_density_panel(); plot_panel()}
if (show_individuals) plot_individuals()

# AFTER inspecting monitoring, run these separately in RStudio (Ctrl+Enter):
plot_density_panel()                         # original Smooth + Unimodal densities
plot_panel()                                 # all tissues; every 000/001 update
plot_individuals("Thyroid")                  # a large individual history plot
plot_individuals("Thyroid", density = TRUE)  # the original fitted densities
plot_individuals()                           # all individual history plots
tail_summary                                # both kinds of tail probabilities
# save_all_plots()                             # all PDFs + tables, including densities
# Change tail_threshold at the top and rerun to refresh every title and table.
