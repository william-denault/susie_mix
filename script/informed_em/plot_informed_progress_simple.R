

root <- "/project2/mstephens/wdenault/susie_mix/results_slide_prior_informed_em"

sapply(c("iteration_000", "iteration_001"), function(i) {
  length(list.files(file.path(root, i, "results"), pattern = "\\.rds$"))
})
# Run these sections separately in RStudio (Ctrl+Enter).
library(readr)
library(ggplot2)

# Paths ----
project <- "/project2/mstephens/wdenault/susie_mix"
root <- file.path(project, "results_slide_prior_informed_em")
iteration <- "iteration_000"
summary_iteration <- "iteration_000"

# Count saved gene results ----
path <- file.path(project, "results_slide_prior_informed_em/iteration_000/results")
lf <- list.files(path, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
length(lf)

path <- file.path(root, iteration, "results")
lf <- list.files(path, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
length(lf)

# Prior history ----
prior_history <- read_csv(file.path(root, iteration, "prior_history.csv"),
                          show_col_types = FALSE)
table(prior_history$iteration, prior_history$update_method)/27


# Exclude repeated starting snapshots, but keep the initial online prior.
keep <- is.na(prior_history$stage) | prior_history$stage == 0 |
  prior_history$prior_role == "after_update"
prior_history <- prior_history[keep, ]





tissues <- unique(prior_history$tissue)
weight_columns <- sprintf("w_%02d", 1:17)
slider <- seq(-1, 1, length.out = 17)

# Change between successive priors, separately for each tissue ----
df <- data.frame()

for (tissue in tissues) {
  h <- prior_history[prior_history$tissue == tissue, ]
  h <- h[order(h$iteration, h$batch), ]
  w <- as.matrix(h[, weight_columns])

  for (k in seq_len(nrow(h) - 1L)) {
    df <- rbind(df, data.frame(
      diff = sum(abs(w[k + 1, ] - w[k, ])), tissue = tissue,
      update = k, iteration = h$iteration[k + 1], batch = h$batch[k + 1]
    ))
  }
}

df <- df[order(df$update, match(df$tissue, tissues)), ]
plot(df$diff, ylab = "Sum of absolute changes", xlab = "Comparison index")

ggplot(df, aes(x = update, y = diff, colour = tissue)) +
  geom_line() +
  labs(x = "Prior update", y = "Sum of absolute changes")

library(dplyr)
library(dplyr)

df_var <- df %>%
  group_by(iteration, batch) %>%
  summarise(
    n_tissues = n_distinct(tissue),
    mean_diff = mean(diff, na.rm = TRUE),
    variance_diff = var(diff, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(iteration, batch)

df_var$update <- seq_len(nrow(df_var))
phase_info <- prior_history %>%
  group_by(iteration, batch) %>%
  summarise(
    em_type = if (any(phase == "minibatch", na.rm = TRUE))
      "Online EM" else "Other updates",
    .groups = "drop"
  )

df_plot <- left_join(df_var, phase_info, by = c("iteration", "batch"))

ggplot(df_plot, aes(x = update, y = sqrt(variance_diff))) +
  geom_line(colour = "grey60") +
  geom_point(aes(colour = em_type), size = 2.5) +
  scale_colour_manual(values = c(
    "Online EM" = "darkorange",
    "Other updates" = "steelblue"
  )) +
  labs(x = "Prior update",
       y = "Variance of change across tissues",
       colour = "Update type") +
  theme_bw()





ggplot(df_plot, aes(x = update, y =  df_plot$mean_diff)) +
  geom_line(colour = "grey60") +
  geom_point(aes(colour = em_type), size = 2.5) +
  scale_colour_manual(values = c(
    "Online EM" = "darkorange",
    "Other updates" = "steelblue"
  )) +
  labs(x = "Prior update",
       y = "Mean difference of change across tissues",
       colour = "Update type") +
  theme_bw()
online_starts <- df_plot %>%
  filter(em_type == "Online EM") %>%
  group_by(iteration) %>%
  slice_min(update, n = 1, with_ties = FALSE) %>%
  ungroup()

p <- ggplot(df_plot, aes(x = update)) +
  geom_line(colour = "grey60") +
  geom_point(aes(colour = em_type), size = 2.5) +
  geom_point(data = online_starts,
             shape = 8, colour = "red", size = 4) +
  scale_colour_manual(values = c(
    "Online EM" = "darkorange",
    "Other updates" = "steelblue"
  )) +
  labs(x = "Prior update", colour = "Update type") +
  theme_bw()

# sqrt(variance) is the standard deviation.
p + aes(y = sqrt(variance_diff)) +
  labs(y = "SD of change across tissues")

p + aes(y = mean_diff) +
  labs(y = "Mean change across tissues")

  par(mfrow = c(5, 6), mar = c(3.5, 4, 2, 1), mgp = c(2.3, 0.65, 0))

  par(mfrow = c(1, 1))

for (tissue in tissues) {
  h <- prior_history[prior_history$tissue == tissue, ]
  h <- h[order(h$iteration, h$batch), ]
  w <- as.matrix(h[, weight_columns])
  colours <- hcl.colors(nrow(h), "Dark 3")

  # plot(slider, w[1, ], type = "n", ylim = range(c(0,max(prior_history[, weight_columns]))), main = tissue,
               plot(slider, w[1, ], type = "n", ylim = range( w ), main = tissue,
       ylab = "Slider prior probability", xlab = "Slider value")

  abline(v = 0, col = "grey80")

  for (k in seq_len(nrow(h))) {
    # Dashed for online updates; solid for full EM and the initial prior.
    online <- h$phase[k] == "minibatch" & h$prior_role[k] == "after_update"
    lines(slider, w[k, ], col = colours[k], lty = if (online) 2 else 1)

    points(slider, w[k, ], col = colours[k] ,pch=19 )
  }

  # Thick black = the end of EACH completed online iteration (batch 9).
  last_batch <- which(h$phase == "minibatch" & h$batch == 9 &
                        h$prior_role == "after_update")
  for (k in last_batch) {
     lines(slider, w[k, ], col = "black", lwd = 3)
  }
}


  par(mfrow = c(1, 1))

