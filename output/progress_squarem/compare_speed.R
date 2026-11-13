# Run these sections in RStudio, or source this entire file. Base R only.
# This reads the two history files. It does not change or resume either EM run.

# 1. Settings ----
folder <- "C:/Document/Serieux/Travail/Data_analysis_and_papers/susie_mix/output/progress_squarem"
squarem_hours <- 10.701536715096898  # RCC: first minibatch start to quota-error stop
online_hours <- 24                  # Your estimate for 61 online updates
online_iteration <- 24L             # Last COMPLETE 61-batch online iteration
full_iterations <- 21:23            # Complete full-EM steps with recorded times
focus_tissues <- c("Kidney", "Muscle")  # Add "Blood" if wanted
squarem_time_note <- "RCC start-to-error wall time: 2026-11-12 17:55:01 to 2026-11-13 04:37:06 UTC"

# Use the same elapsed-time definition for both methods: wall time, including
# queueing and controller waits. Do not divide SQUAREM time by four experiments.
# Do not remove downtime from just one method when making a speed comparison.
# This SQUAREM run stopped on disk quota. Its duration includes interruptions
# and incomplete work; these rates are not a clean benchmark of the algorithms.
stopifnot(is.finite(squarem_hours), squarem_hours > 0,
          is.finite(online_hours), online_hours > 0)
out <- file.path(folder, "comparison")
dir.create(out, showWarnings = FALSE)
sq <- read.csv(file.path(folder, "prior_history_squarem.csv"), check.names = FALSE)
em <- read.csv(file.path(folder, "prior_history_slider_em.csv"), check.names = FALSE)
arms <- unique(sq$arm[sq$tissue %in% focus_tissues])
tissues <- focus_tissues
stopifnot(all(tissues %in% sq$tissue))
wcols <- sprintf("w_%02d", 1:17)
gcols <- sprintf("slider_%02d", 1:17)

# TV = 0.5 * sum(abs(new_prior - old_prior)). Multiplying by 100 gives
# percentage points of prior mass moved. This is NOT distance to convergence.
# Net TV compares the last prior to the starting prior.
# Cumulative TV sums successive changes and can increase because of oscillation.
# We never compare the batch 'bound' values: they concern different genes.

# 2. Collect one weight matrix per experiment / method / tissue ----
series <- list()
for (arm in arms) {
  z <- sq[sq$arm == arm, ]
  updates <- sort(unique(z$update))
  grid <- sort(unique(z$slider))
  stopifnot(!anyDuplicated(z[c("update", "slider")]),
            identical(as.integer(updates), 0L:max(updates)))
  weights <- matrix(NA_real_, nrow = length(updates), ncol = length(grid))
  weights[cbind(match(z$update, updates), match(z$slider, grid))] <- z$weight
  stopifnot(all(is.finite(weights)), all(weights >= 0),
            max(abs(rowSums(weights) - 1)) < 1e-7)
  meta <- unique(z[c("update", "iteration", "batch", "rho", "alpha", "evaluations", "method")])
  meta <- meta[order(meta$update), ]
  stopifnot(nrow(meta) == nrow(weights), all(meta$update == updates))
  series[[arm]] <- list(method = "SQUAREM", arm = arm, tissue = z$tissue[1],
    grid = grid, weights = weights, meta = meta, hours = squarem_hours,
    time_note = squarem_time_note, csv_hours = NA_real_)
}

for (tissue in tissues) {
  z <- em[em$tissue == tissue & em$iteration == online_iteration, ]
  z <- z[z$prior_role == "input" | z$prior_role == "after_update", ]
  z <- z[order(z$batch), ]
  # Exclude duplicated input checkpoints from the count of completed updates.
  stopifnot(nrow(z) == 62L, sum(z$prior_role == "input") == 1L,
            all(z$batch == 0:61), z$prior_role[1] == "input",
            all(z$prior_role[-1] == "after_update"),
            all(z$phase == "minibatch"), all(z$batches_in_iteration == 61))
  weights <- as.matrix(z[, wcols])
  grid <- as.numeric(unlist(z[1, gcols]))
  stopifnot(all(is.finite(weights)), all(weights >= 0),
            max(abs(rowSums(weights) - 1)) < 1e-7,
            all(as.matrix(z[, gcols]) == matrix(grid, nrow(z), length(grid), byrow = TRUE)))
  times <- as.POSIXct(z$created_at, format = "%Y-%m-%d %H:%M:%S", tz = "UTC")
  csv_hours <- as.numeric(difftime(tail(times, 1), times[1], units = "hours"))
  meta <- data.frame(update = 0:61, iteration = z$iteration, batch = z$batch,
                     rho = z$rho, alpha = NA_real_, evaluations = 0:61,
                     method = z$update_method)
  name <- paste0("Online_", tissue)
  series[[name]] <- list(method = "Online EM", arm = name, tissue = tissue,
    grid = grid, weights = weights, meta = meta, hours = online_hours,
    time_note = "User-specified hours per complete 61-update online scan",
    csv_hours = csv_hours)
}

# Include full EM without counting input checkpoints as extra updates.
# Elapsed time is first input to last committed update, including intervening waits.
full_steps <- data.frame()
for (tissue in tissues) {
  z <- em[em$tissue == tissue & em$iteration %in% full_iterations & em$phase == "full", ]
  inputs <- z[z$prior_role == "input", ]
  after <- z[z$prior_role == "after_update", ]
  inputs <- inputs[order(inputs$iteration), ]
  after <- after[order(after$iteration), ]
  stopifnot(nrow(inputs) == length(full_iterations), nrow(after) == length(full_iterations),
            all(inputs$iteration == full_iterations), all(after$iteration == full_iterations))
  before_w <- as.matrix(inputs[, wcols])
  after_w <- as.matrix(after[, wcols])
  if (nrow(after) > 1) stopifnot(max(abs(before_w[-1, ] - after_w[-nrow(after), ])) < 1e-10)
  start_times <- as.POSIXct(inputs$created_at, format = "%Y-%m-%d %H:%M:%S", tz = "UTC")
  end_times <- as.POSIXct(after$created_at, format = "%Y-%m-%d %H:%M:%S", tz = "UTC")
  step_hours <- as.numeric(difftime(end_times, start_times, units = "hours"))
  hours <- as.numeric(difftime(tail(end_times, 1), start_times[1], units = "hours"))
  stopifnot(all(is.finite(step_hours)), all(step_hours > 0), is.finite(hours), hours > 0)
  full_steps <- rbind(full_steps, data.frame(tissue = tissue, iteration = full_iterations,
    wall_hours = step_hours, tv_pp = 50 * rowSums(abs(after_w - before_w))))
  z <- rbind(inputs[1, ], after)
  weights <- as.matrix(z[, wcols])
  grid <- as.numeric(unlist(z[1, gcols]))
  stopifnot(all(is.finite(weights)), all(weights >= 0),
            max(abs(rowSums(weights) - 1)) < 1e-7,
            all(as.matrix(z[, gcols]) == matrix(grid, nrow(z), length(grid), byrow = TRUE)))
  meta <- data.frame(update = 0:nrow(after), iteration = z$iteration, batch = 0L,
                     rho = 1, alpha = NA_real_, evaluations = 0:nrow(after), method = "full_EM")
  name <- paste0("Full_", tissue)
  series[[name]] <- list(method = "Full EM", arm = name, tissue = tissue,
    grid = grid, weights = weights, meta = meta, hours = hours,
    time_note = paste("Recorded input-to-commit wall time for full iterations",
                      paste(full_iterations, collapse = ", ")), csv_hours = NA_real_)
}

# 3. Speed and prior movement ----
speed <- data.frame()
changes <- data.frame()
damping <- data.frame()
for (name in names(series)) {
  z <- series[[name]]
  w <- z$weights
  n <- nrow(w) - 1L
  step_tv <- c(0, 50 * rowSums(abs(w[-1, , drop = FALSE] - w[-nrow(w), , drop = FALSE])))
  net_tv <- 50 * rowSums(abs(sweep(w, 2, w[1, ], "-")))
  path_tv <- cumsum(step_tv)
  outside <- rowSums(w[, abs(z$grid) > 1, drop = FALSE]) * 100
  series[[name]]$step_tv <- step_tv
  series[[name]]$net_tv <- net_tv
  series[[name]]$path_tv <- path_tv
  speed <- rbind(speed, data.frame(method = z$method, experiment = name,
    tissue = z$tissue, grid_min = min(z$grid), grid_max = max(z$grid),
    accepted_updates = n, assumed_wall_hours = z$hours,
    online_hours_from_csv = z$csv_hours, time_basis = z$time_note,
    updates_per_hour = n / z$hours,
    committed_map_evaluations = tail(z$meta$evaluations, 1) - z$meta$evaluations[1],
    net_tv_pp = tail(net_tv, 1), cumulative_tv_pp = tail(path_tv, 1),
    net_tv_pp_per_hour = tail(net_tv, 1) / z$hours,
    cumulative_tv_pp_per_hour = tail(path_tv, 1) / z$hours,
    mean_step_tv_pp = mean(step_tv[-1]),
    max_bin_change_pp = 100 * max(abs(w[nrow(w), ] - w[1, ])),
    outside_grid_mass_start_pct = outside[1], outside_grid_mass_end_pct = tail(outside, 1),
    latest_rho = tail(z$meta$rho, 1)))
  changes <- rbind(changes, cbind(data.frame(method = z$method, experiment = name,
    tissue = z$tissue), z$meta[, c("iteration", "batch", "update", "rho", "alpha", "evaluations")],
    data.frame(step_tv_pp = step_tv, net_tv_pp = net_tv,
               cumulative_tv_pp = path_tv, outside_grid_mass_pct = outside)))
  if (z$method == "SQUAREM") {
    damped <- which(z$meta$update > 0 & z$meta$rho < 1)
    damping <- rbind(damping, data.frame(experiment = name,
      first_update_rho = z$meta$rho[2], first_update_tv_pp = step_tv[2],
      damped_updates = length(damped),
      mean_damped_step_tv_pp = if (length(damped)) mean(step_tv[damped]) else NA_real_,
      net_tv_since_first_update_pp = 50 * sum(abs(w[nrow(w), ] - w[2, ])),
      latest_rho = tail(z$meta$rho, 1),
      min_accepted_alpha = min(z$meta$alpha[-1]),
      max_accepted_alpha = max(z$meta$alpha[-1])))
  }
}

# First-step versus damped-step differences are descriptive only: different
# batches and priors were used. Dividing a SQUAREM step by rho does NOT recover
# the step an undamped SQUAREM run would have taken.
write.csv(speed, file.path(out, "speed_summary.csv"), row.names = FALSE)
write.csv(changes, file.path(out, "changes_by_update.csv"), row.names = FALSE)
write.csv(damping, file.path(out, "damping_summary.csv"), row.names = FALSE)
write.csv(full_steps, file.path(out, "full_em_steps.csv"), row.names = FALSE)
cat("\nTiming assumptions:", squarem_hours, "hours SQUAREM;", online_hours,
    "hours online iteration", online_iteration, "\n")
cat("Online timestamps give", round(series[[paste0("Online_", tissues[1])]]$csv_hours, 2),
    "hours for that iteration.\n")
print(speed[, c("experiment", "accepted_updates", "updates_per_hour",
                 "net_tv_pp", "net_tv_pp_per_hour", "cumulative_tv_pp_per_hour")],
      row.names = FALSE, digits = 3)
cat("\nDescriptive damping comparison (not a causal test):\n")
print(damping, row.names = FALSE, digits = 3)
cat("\nFull EM steps (recorded input-to-commit times):\n")
print(full_steps, row.names = FALSE, digits = 3)

# 4. Figures ----
# The screen copy appears in RStudio's Plots pane. PDF has three pages; PNG
# contains the speed summary. No invented timestamps for individual updates.
sq_rows <- match(arms, speed$experiment)
em_rows <- match(paste0("Online_", speed$tissue[sq_rows]), speed$experiment)
full_rows <- match(paste0("Full_", speed$tissue[sq_rows]), speed$experiment)
labels <- gsub("_thyroid_start", "\nThyroid start", arms)
labels <- gsub("_wide", "\nwide grid", labels)
col_sq <- "#0072B2"
col_em <- "#D55E00"
col_full <- "#666666"
full_label <- paste0("Full EM ", min(full_iterations), "-", max(full_iterations))
metrics <- c("updates_per_hour", "net_tv_pp_per_hour", "cumulative_tv_pp_per_hour")
titles <- c("Accepted updates per hour", "Net prior movement per hour",
            "Cumulative prior movement per hour")

for (destination in c(if (interactive()) "screen", "pdf", "png")) {
  if (destination == "pdf") pdf(file.path(out, "speed_comparison.pdf"), width = 12, height = 8)
  if (destination == "png") png(file.path(out, "speed_comparison.png"), width = 1800, height = 1200, res = 150)
  par(mfrow = c(2, 2), mar = c(5.5, 4.5, 3, 1), oma = c(2.8, 0, 2, 0))
  for (i in 1:3) {
    heights <- rbind(speed[sq_rows, metrics[i]], speed[em_rows, metrics[i]], speed[full_rows, metrics[i]])
    x <- barplot(heights, beside = TRUE, col = c(col_sq, col_em, col_full), border = NA,
      names.arg = labels, cex.names = 0.8, ylim = c(0, 1.5 * max(heights)),
      ylab = if (i == 1) "Updates / hour" else "Prior mass moved (pp / hour)",
      main = titles[i])
    text(x, heights, labels = formatC(heights, digits = 2, format = "f"), pos = 3, cex = 0.8)
    if (i == 1) legend("topright", c("SQUAREM", paste("Online", online_iteration), full_label),
                      fill = c(col_sq, col_em, col_full), bty = "n", cex = 0.8)
  }
  plot.new()
  text(0, 1, "How to read these comparisons", adj = c(0, 1), font = 2, cex = 1.1)
  text(0, 0.87, paste0(
    "Time basis: SQUAREM ", round(squarem_hours, 2), " h; online ", online_hours, " h.\n",
    "Full EM: ", round(series[[paste0("Full_", tissues[1])]]$hours, 2), " h for three scans.\n\n",
    "SQUAREM: four experiments sharing compute.\n",
    "Stopped on disk quota; elapsed time includes waits.\n",
    "Online/full EM: updates covered 27 tissues.\n\n",
    "Starting priors differ; wide arms also use\n",
    "a different grid. Not a matched benchmark.\n\n",
    "Net movement compares last versus first.\n",
    "Cumulative movement includes oscillations.\n",
    "Neither measures distance to the solution."), adj = c(0, 1), cex = 0.8)
  mtext("Kidney and Muscle: full EM, online EM and minibatch SQUAREM", outer = TRUE, side = 3, font = 2)
  mtext("Rates depend on the elapsed-time settings above; unfinished evaluations are not counted as accepted updates.",
        outer = TRUE, side = 1, line = 1, cex = 0.8)

  if (destination == "pdf") {
    # Accurate update numbers on the x-axis; no assumed per-update clock times.
    par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1), oma = c(2, 0, 2, 0))
    for (arm in arms) {
      a <- series[[arm]]
      b <- series[[paste0("Online_", a$tissue)]]
      f <- series[[paste0("Full_", a$tissue)]]
      plot(a$meta$update, a$net_tv, type = "o", pch = 16, col = col_sq,
        xlim = range(c(a$meta$update, b$meta$update, f$meta$update)),
        ylim = c(0, max(a$net_tv, b$net_tv, f$net_tv) * 1.1),
        main = arm, xlab = "Accepted batch updates", ylab = "Net prior mass moved (pp)")
      lines(b$meta$update, b$net_tv, type = "l", col = col_em, lwd = 2)
      lines(f$meta$update, f$net_tv, type = "o", col = col_full, pch = 17, lwd = 2)
      legend("bottomright", c("SQUAREM", paste("Online", online_iteration), full_label),
             col = c(col_sq, col_em, col_full), lty = 1, bty = "n", cex = 0.8)
    }
    if (length(arms) == 3) plot.new()
    mtext("Prior movement from each run's own starting point", outer = TRUE, side = 3, font = 2)
    mtext("Different starts and, for the wide arms, different models. This is movement, not convergence.",
          outer = TRUE, side = 1, cex = 0.8)

    par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1), oma = c(2, 0, 2, 0))
    for (arm in arms) {
      a <- series[[arm]]
      w <- a$weights
      cols <- grDevices::hcl.colors(nrow(w), "Viridis")
      matplot(a$grid, t(w), type = "l", lty = 1, col = cols, lwd = 1,
              ylim = c(0, max(w) * 1.05),
              xlab = "Slider", ylab = "Prior probability")
      mtext(arm, side = 3, line = 1, font = 2, cex = 1, xpd = NA)
      lines(a$grid, w[1, ], lty = 2, col = "grey40", lwd = 2)
      lines(a$grid, w[nrow(w), ], col = "black", lwd = 2)
      legend("topright", c("Start", "Latest accepted"), col = c("grey40", "black"), lty = c(2, 1), lwd = 2, bty = "n", cex = 0.8)
    }
    if (length(arms) == 3) plot.new()
    mtext("SQUAREM priors: start, intermediate updates and latest", outer = TRUE, side = 3, font = 2)
  }
  if (destination != "screen") dev.off()
}
cat("\nSaved comparison tables and figures in:\n", out, "\n")
