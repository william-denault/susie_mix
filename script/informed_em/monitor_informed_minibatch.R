# Run these sections separately in RStudio (Ctrl+Enter).
# Smooth starting prior from the L=1 analysis; subsequent EM fits use L=10.
# Supports both the original minibatches and the continuous 2026-11-20 scheduler.
library(readr)
library(ggplot2)
library(dplyr)

# Paths ----
project <- "/project2/mstephens/wdenault/susie_mix"
root <- file.path(project, "results_slide_prior_smooth_em_2026-11-19")
iteration <- "iteration_000"

# Count saved gene checkpoints ----
# A saved RDS can still be a partial fit; completed receipts are counted below.
sapply(iteration, function(i) {
  length(list.files(file.path(root, i, "results"), pattern = "^gene_[0-9]+\\.rds$"))
})

path <- file.path(root, iteration, "results")
lf <- list.files(path, pattern = "^gene_[0-9]+\\.rds$", full.names = TRUE)
length(lf)

# Count completed gene fits ----
sapply(iteration, function(i) {
  length(list.files(file.path(root, i, "completed"), pattern = "^gene_[0-9]+\\.json$"))
})

# Prior history ----
# The ROOT history contains the starting prior and every committed update.
# Per-iteration histories contain only that pass and are not cumulative here.
history_file <- file.path(root, "prior_history.csv")
if (file.exists(history_file)) {
  prior_history <- read_csv(history_file, show_col_types = FALSE)
} else {
  initial_file <- file.path(root, "initial_priors.csv")
  if (!file.exists(initial_file)) stop("Starting prior is not available yet; rerun after preparation.")
  prior_history <- read_csv(initial_file, show_col_types = FALSE) %>%
    mutate(iteration = 0L, stage = 0L, batch = 0L, prior_role = "initial")
}
prior_history <- prior_history %>%
  filter(iteration <= as.integer(sub("iteration_", "", .env$iteration)))

# This run uses initial/updated, with no phase or update_method columns.
keep <- (prior_history$stage %in% 0 & prior_history$prior_role %in% "initial") |
  prior_history$prior_role %in% "updated"
prior_history <- prior_history[keep, ]
if (!nrow(prior_history)) stop("No starting prior or completed minibatch update in this history.")

tissues <- unique(prior_history$tissue)
weight_columns <- sprintf("w_%02d", 1:17)
slider <- seq(-1, 1, length.out = 17)

# Number of completed updates (not number of tissue rows).
updates <- prior_history[prior_history$prior_role == "updated", ]
table(updates$iteration) / length(tissues)

# Change between successive priors, separately for each tissue ----
df <- data.frame(diff = numeric(), tissue = character(), update = integer(),
                 iteration = integer(), batch = integer())

for (tissue in tissues) {
  h <- prior_history[prior_history$tissue == tissue, ]
  h <- h[order(h$stage), ]
  w <- as.matrix(h[, weight_columns])

  if (nrow(h) < 2L) next
  for (k in seq_len(nrow(h) - 1L)) {
    df <- rbind(df, data.frame(
      diff = sum(abs(w[k + 1, ] - w[k, ])), tissue = tissue,
      update = h$stage[k + 1], iteration = h$iteration[k + 1], batch = h$batch[k + 1]
    ))
  }
}

df <- df[order(df$update, match(df$tissue, tissues)), ]
if (nrow(df)) {
  plot(df$diff, ylab = "Sum of absolute changes", xlab = "Comparison index")

  print(ggplot(df, aes(x = update, y = diff, colour = tissue)) +
    geom_line() +
    labs(x = "Prior update", y = "Sum of absolute changes"))
} else {
  message("No completed minibatch update yet; the tissue panels below show the starting prior.")
}

# Mean and variance of the change across tissues ----
df_var <- df %>%
  group_by(update, iteration, batch) %>%
  summarise(
    n_tissues = n_distinct(tissue),
    mean_diff = mean(diff, na.rm = TRUE),
    variance_diff = var(diff, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(update)

# Global stage stays chronological across the switch to continuous updates,
# even if batch numbers restart at handoff.
df_plot <- df_var %>% mutate(em_type = "Online EM")

p <- ggplot(df_plot, aes(x = update)) +
  geom_line(colour = "grey60") +
  geom_point(aes(colour = em_type), size = 2.5) +
  scale_colour_manual(values = c(
    "Online EM" = "darkorange",
    "Other updates" = "steelblue"
  )) +
  labs(x = "Prior update", colour = "Update type") +
  theme_bw()

# sqrt(variance) is the standard deviation.
if (nrow(df_plot)) {
  print(p + aes(y = sqrt(variance_diff)) + labs(y = "SD of change across tissues"))
  print(p + aes(y = mean_diff) + labs(y = "Mean change across tissues"))
}

# The same plots with a red star at the first update of each online iteration ----
# Continuous updates spanning passes are labelled by their highest contributing
# iteration; a star marks that label's first update, not a completed-pass barrier.
online_starts <- df_plot %>%
  filter(em_type == "Online EM") %>%
  group_by(iteration) %>%
  slice_min(update, n = 1, with_ties = FALSE) %>%
  ungroup()

p <- p + geom_point(data = online_starts, shape = 8, colour = "red", size = 4)

if (nrow(df_plot)) {
  print(p + aes(y = sqrt(variance_diff)) + labs(y = "SD of change across tissues"))
  print(p + aes(y = mean_diff) + labs(y = "Mean change across tissues"))
}

# Prior curves by tissue, same 5 x 6 layout and common y-axis ----
par(mfrow = c(5, 6), mar = c(3.5, 4, 2, 1), mgp = c(2.3, 0.65, 0))

for (tissue in tissues) {
  h <- prior_history[prior_history$tissue == tissue, ]
  h <- h[order(h$stage), ]
  w <- as.matrix(h[, weight_columns])
  colours <- hcl.colors(nrow(h), "Dark 3")

  plot(slider, w[1, ], type = "n",
       ylim = range(c(0, max(as.matrix(prior_history[, weight_columns])))),
       main = tissue, ylab = "Slider prior probability", xlab = "Slider value")

  abline(v = 0, col = "grey80")

  for (k in seq_len(nrow(h))) {
    # Dashed for online updates; solid for the L=1-derived starting prior.
    online <- h$prior_role[k] == "updated"
    lines(slider, w[k, ], col = colours[k], lty = if (online) 2 else 1)
    points(slider, w[k, ], col = colours[k], pch = 19)
  }
}

par(mfrow = c(1, 1))

# One full-size prior plot per tissue ----
# Run after loading/filtering prior_history above.
# Use the back/forward arrows in RStudio's Plots pane to see each tissue.
tissues_to_plot <- tissues
# For a single tissue instead: tissues_to_plot <- "Adipose Tissue"

par(mfrow = c(1, 1), mar = c(4, 4, 3, 1), mgp = c(2.3, 0.65, 0))

for (tissue in tissues_to_plot) {
  h <- prior_history[prior_history$tissue == tissue, ]
  h <- h[order(h$stage), ]
  if (!nrow(h)) next
  w <- as.matrix(h[, weight_columns])
  colours <- hcl.colors(nrow(h), "Dark 3")

  plot(slider, w[1, ], type = "n",
       ylim = range(c(0, max(as.matrix(prior_history[, weight_columns])))),
       main = tissue, ylab = "Slider prior probability", xlab = "Slider value")
  abline(v = 0, col = "grey80")

  for (k in seq_len(nrow(h))) {
    online <- h$prior_role[k] == "updated"
    lines(slider, w[k, ], col = colours[k], lty = if (online) 2 else 1)
    points(slider, w[k, ], col = colours[k], pch = 19)
  }
}
