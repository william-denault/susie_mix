# Tail areas use normalized linear interpolation; the underlying EM priors are unchanged.
# Run these sections separately in RStudio (Ctrl+Enter).
library(readr)
library(ggplot2)
library(dplyr)

# Settings -------------------------------------------------------------
project <- "/project2/mstephens/wdenault/susie_mix"
root <- file.path(project, "results_slide_prior_smooth_em_2026-11-19")

# Include history up to this iteration.
# "iteration_003" includes all four planned passes and all available updates.
iteration <- "iteration_003"

tail_threshold <- 0.5  # Any nonnegative threshold, e.g. 0.35 or 0.6.
plot_iterations <- 1L   # Your current pass-001 view; use 0:3 for all passes.
slider <- seq(-1, 1, length.out = 17)
weight_columns <- sprintf("w_%02d", 1:17)

# Normalized area under the piecewise-linear curve connecting the grid weights.
# The fitted prior remains discrete; this is a continuous plotting approximation.
# Integrate only over [min(grid), max(grid)], with zero density outside.
tail_probability_auc <- function(grid, weights, threshold) {
  stopifnot(
    is.numeric(grid), is.numeric(weights),
    length(grid) >= 2L, length(weights) == length(grid),
    all(is.finite(grid)), all(diff(grid) > 0),
    all(is.finite(weights)), all(weights >= 0),
    is.numeric(threshold), length(threshold) == 1L,
    is.finite(threshold), threshold >= 0
  )

  # Adding interval boundaries makes the trapezoidal calculation exact
  # for the chosen linear interpolation, even between slider grid points.
  area <- function(lower, upper) {
    lower <- max(lower, grid[1L])
    upper <- min(upper, grid[length(grid)])
    if (lower >= upper) return(0)
    x <- sort(unique(c(lower, grid[grid > lower & grid < upper], upper)))
    y <- approx(grid, weights, xout = x, method = "linear")$y
    sum(diff(x) * (head(y, -1L) + tail(y, -1L)) / 2)
  }

  total_area <- area(grid[1L], grid[length(grid)])
  if (!is.finite(total_area) || total_area <= 0) {
    stop("The interpolated prior must have positive total area.")
  }
  tail_area <- area(grid[1L], -threshold) +
    area(threshold, grid[length(grid)])
  # Clamp only floating-point roundoff. > and >= agree for this continuous curve.
  min(1, max(0, tail_area / total_area))
}


# Count saved checkpoints and completed gene fits -----------------------
iterations <- sprintf("iteration_%03d", 0:3)

count_files <- function(iteration_name, folder, pattern) {
  length(list.files(
    file.path(root, iteration_name, folder),
    pattern = pattern
  ))
}

progress <- data.frame(
  iteration = iterations,
  checkpoint_files = vapply(
    iterations, count_files, integer(1),
    folder = "results", pattern = "^gene_[0-9]+\\.rds$"
  ),
  completed_genes = vapply(
    iterations, count_files, integer(1),
    folder = "completed", pattern = "^gene_[0-9]+\\.json$"
  ),
  total_genes = 18263L,
  row.names = NULL
)

progress$percent_complete <- round(
  100 * progress$completed_genes / progress$total_genes, 2
)

print(progress, row.names = FALSE)

cat(
  "\nThree-gene preflight:",
  if (file.exists(file.path(root, "PREFLIGHT_PASS.json"))) {
    "PASSED"
  } else {
    "Not yet marked as passed"
  },
  "\n"
)

# Load prior history ---------------------------------------------------
# Root history includes the starting prior and committed updates.

# Read the cumulative root history once, then select the desired passes.
history_file <- file.path(root, "prior_history.csv")

if (file.exists(history_file)) {
  prior_history <- read_csv(history_file, show_col_types = FALSE)
} else {
  initial_file <- file.path(root, "initial_priors.csv")

  if (!file.exists(initial_file)) {
    stop("Starting prior is not available yet; rerun after preparation.")
  }

  prior_history <- read_csv(initial_file, show_col_types = FALSE) %>%
    mutate(
      iteration = 0L,
      stage = 0L,
      batch = 0L,
      prior_role = "initial"
    )
}

last_iteration <- as.integer(sub("^iteration_", "", iteration))

stopifnot(
  length(last_iteration) == 1L,
  !is.na(last_iteration),
  all(weight_columns %in% names(prior_history))
)

prior_history <- prior_history %>%
  filter(.data$iteration <= .env$last_iteration,
         .data$iteration %in% .env$plot_iterations) %>%
  filter(
    (.data$stage == 0 & .data$prior_role == "initial") |
      .data$prior_role == "updated"
  ) %>%
  arrange(.data$stage, .data$tissue)

if (!nrow(prior_history)) {
  stop("No priors for the selected plot_iterations yet. Use plot_iterations <- 0:3 to include all available passes.")
}

all_weights <- as.matrix(prior_history[, weight_columns])

stopifnot(
  all(is.finite(all_weights)),
  all(all_weights >= 0),
  max(abs(rowSums(all_weights) - 1)) < 1e-6
)

tissues <- unique(prior_history$tissue)

# Number of distinct committed updates per iteration --------------------
updates <- prior_history %>%
  filter(.data$prior_role == "updated") %>%
  distinct(.data$iteration, .data$stage) %>%
  count(.data$iteration, name = "prior_updates")

print(updates)

# Latest normalized tail area, separately for each tissue --------------
latest_tail_mass <- do.call(rbind, lapply(tissues, function(tissue_name) {
  h <- prior_history[prior_history$tissue == tissue_name, ]
  h <- h[order(h$stage), ]

  w <- as.matrix(h[, weight_columns])
  latest <- nrow(h)

  data.frame(
    tissue = tissue_name,
    latest_update = h$stage[latest],
    iteration = h$iteration[latest],
    tail_mass = tail_probability_auc(slider, w[latest, ], tail_threshold),
    row.names = NULL
  )
}))

latest_tail_mass$tail_percent <- 100 * latest_tail_mass$tail_mass

cat(
  "\nLatest normalized AUC approximation for |delta| > ",
  tail_threshold, ":\n", sep = ""
)
print(latest_tail_mass, row.names = FALSE)

# Change between successive priors, separately for each tissue ----------
df <- data.frame(
  diff = numeric(),
  tissue = character(),
  update = integer(),
  iteration = integer(),
  batch = integer()
)

for (tissue_name in tissues) {
  h <- prior_history[prior_history$tissue == tissue_name, ]
  h <- h[order(h$stage), ]
  w <- as.matrix(h[, weight_columns])

  if (nrow(h) < 2L) next

  for (k in seq_len(nrow(h) - 1L)) {
    df <- rbind(df, data.frame(
      diff = sum(abs(w[k + 1L, ] - w[k, ])),
      tissue = tissue_name,
      update = h$stage[k + 1L],
      iteration = h$iteration[k + 1L],
      batch = h$batch[k + 1L]
    ))
  }
}

df <- df[order(df$update, match(df$tissue, tissues)), ]

if (nrow(df)) {
  plot(
    df$diff,
    ylab = "Sum of absolute changes",
    xlab = "Comparison index"
  )

  print(
    ggplot(df, aes(x = update, y = diff, colour = tissue)) +
      geom_line() +
      labs(
        x = "Prior update",
        y = "Sum of absolute changes"
      ) +
      theme_bw()
  )
} else {
  message("No committed update yet; prior plots show the starting prior.")
}

# Mean and variance of the change across tissues ------------------------
df_var <- df %>%
  group_by(update, iteration, batch) %>%
  summarise(
    n_tissues = n_distinct(tissue),
    mean_diff = mean(diff),
    variance_diff = var(diff),
    .groups = "drop"
  ) %>%
  arrange(update)

df_plot <- df_var %>%
  mutate(em_type = "Online EM")

p <- ggplot(df_plot, aes(x = update)) +
  geom_line(colour = "grey60") +
  geom_point(aes(colour = em_type), size = 2.5) +
  scale_colour_manual(values = c("Online EM" = "darkorange")) +
  labs(x = "Prior update", colour = "Update type") +
  theme_bw()

if (nrow(df_plot)) {
  print(
    p + aes(y = sqrt(variance_diff)) +
      labs(y = "SD of change across tissues")
  )

  print(
    p + aes(y = mean_diff) +
      labs(y = "Mean change across tissues")
  )
}

# Mark the first update carrying each iteration label -------------------
# With continuous scheduling, this is not a completed-pass barrier.
online_starts <- df_plot %>%
  group_by(iteration) %>%
  slice_min(update, n = 1, with_ties = FALSE) %>%
  ungroup()

p_stars <- p +
  geom_point(
    data = online_starts,
    shape = 8,
    colour = "red",
    size = 4
  )

if (nrow(df_plot)) {
  print(
    p_stars + aes(y = sqrt(variance_diff)) +
      labs(y = "SD of change across tissues")
  )

  print(
    p_stars + aes(y = mean_diff) +
      labs(y = "Mean change across tissues")
  )
}

# Shared plotting function ---------------------------------------------
# Both panel and individual plots use this function.
# All selected prior curves are shown; the title describes the LATEST curve.
# Heights remain grid weights. The title is tail area divided by total area.
common_ylim <- c(0, max(all_weights))

plot_tissue_prior <- function(tissue_name,
                              title_size = 0.85,
                              show_initial_floor = FALSE) {
  h <- prior_history[prior_history$tissue == tissue_name, ]
  h <- h[order(h$stage), ]

  if (!nrow(h)) return(invisible(NULL))

  w <- as.matrix(h[, weight_columns])
  colours <- hcl.colors(nrow(h), "Dark 3")

  latest_mass <- tail_probability_auc(
    slider, w[nrow(w), ], tail_threshold
  )

  panel_title <- sprintf(
    "%s\nAUC: P(|delta| > %g) = %.2f%%",
    tissue_name,
    tail_threshold,
    100 * latest_mass
  )

  plot(
    slider, w[1, ],
    type = "n",
    ylim = common_ylim,
    main = panel_title,
    cex.main = title_size,
    ylab = "Grid prior weight (linear interpolation)",
    xlab = "Slider value"
  )

  abline(v = 0, col = "grey80")
  if (tail_threshold > 0 && tail_threshold < max(abs(slider))) {
    abline(v = c(-tail_threshold, tail_threshold), col = "grey65", lty = 3)
  }
  abline(h= 0.005, col = "grey80")
  if (show_initial_floor) {
    # Reference only: the initial 20% uniform blend gives a floor of 1/85.
    # This floor is not enforced on subsequent EM updates.
    abline(h = 0.2 / 17, col = "grey80", lty = 3)
  }

  for (k in seq_len(nrow(h))) {
    online <- h$prior_role[k] == "updated"

    lines(
      slider, w[k, ],
      col = colours[k],
      lty = if (online) 2 else 1
    )

    points(
      slider, w[k, ],
      col = colours[k],
      pch = 19
    )
  }

  invisible(latest_mass)
}

# Panel plot: all tissues, common y-axis --------------------------------
# Increased top margin accommodates the two-line titles.
par(
  mfrow = c(5, 6),
  mar = c(3.5, 4, 3, 1),
  mgp = c(2.3, 0.65, 0)
)

for (tissue_name in tissues) {
  plot_tissue_prior(tissue_name, title_size = 0.85)
}

par(mfrow = c(1, 1))

# Individual plots -----------------------------------------------------
# Run separately after viewing the panel plot.
# Use RStudio's plot-history arrows to browse the individual tissues.
tissues_to_plot <- tissues

# To show only one tissue instead:
# tissues_to_plot <- "Thyroid"

par(
  mfrow = c(1, 1),
  mar = c(4, 4, 4, 1),
  mgp = c(2.3, 0.65, 0)
)

for (tissue_name in tissues_to_plot) {
  plot_tissue_prior(
    tissue_name,
    title_size = 1,
    show_initial_floor = TRUE
  )
}
