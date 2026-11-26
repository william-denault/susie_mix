rm(list=ls())
library(readr)
library(reshape2)
library(dplyr)
library(tidyr)
prior_history <- read_csv("/project2/mstephens/wdenault/susie_mix/results_em/prior_history.csv")
prior_history
#View(prior_history)

rec= prior_history[which(prior_history$iteration== max(prior_history$iteration)) ,]
rec[order(rec$pi_rec, decreasing = TRUE),]

rec[order(rec$pi_add ),]

rec$ncs=rec$pip_add+rec$pip_rec+rec$pip_dom

plot(rec$pi_rec, rec$ncs)

plot(rec$pi_dom, rec$ncs)
library(ggplot2)

tt= prior_history[ which(prior_history$iteration==1),]

tt$iteration=0
tt$pi_add=1/3
tt$pi_rec=1/3
tt$pi_dom=1/3
prior_hist=rbind(tt,prior_history  )




ggplot(prior_hist, aes(x = iteration, color = tissue)) +
  geom_line(aes(y = pi_add)) +
  geom_point(aes(y = pi_add)) +
   geom_line(aes(y = pi_rec)) +
  geom_point(aes(y = pi_rec)) +
    geom_line(aes(y = pi_dom)) +
    geom_point(aes(y = pi_dom)) +
  ylab("Estimated prior inclusion probability") +
  ylim(0, 1)+
  geom_hline(yintercept = .8)+
  geom_hline(yintercept = .85)+

  geom_hline(yintercept = .9)




library(dplyr)
library(tidyr)
library(ggplot2)

effect_colours <- c(
  Additive  = "#0072B2",
  Dominant  = "#D55E00",
  Recessive = "#009E73"
)

# 1. Reshape the recorded estimates
prior_long <- prior_history |>
  pivot_longer(
    cols = c(pi_add, pi_dom, pi_rec),
    names_to = "effect",
    values_to = "probability"
  ) |>
  mutate(
    effect = factor(
      effect,
      levels = c("pi_add", "pi_dom", "pi_rec"),
      labels = c("Additive", "Dominant", "Recessive")
    )
  )

last_iteration <- max(prior_long$iteration)

# 2. Across-tissue averages at the final iteration
prior_final_average <- prior_long |>
  filter(iteration == last_iteration) |>
  group_by(effect) |>
  summarise(
    average = median(probability, na.rm = TRUE),
    .groups = "drop"
  )

# 3. Tissue trajectories with horizontal final-average lines
p <- ggplot(
  prior_long,
  aes(iteration, probability, colour = effect)
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.1) +
  geom_hline(
    data = prior_final_average,
    aes(yintercept = average, colour = effect),
    linetype = "dashed",
    linewidth = 0.7,
    show.legend = FALSE
  ) +
  facet_wrap(vars(tissue), ncol = 5) +
  scale_colour_manual(values = effect_colours) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 5)) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(
    x = "EM iteration",
    y = "Estimated prior proportion",
    colour = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold"),
    panel.spacing = grid::unit(0.8, "lines")
  )

print(p)

# 4. Final differences from the same across-tissue averages
differences <- prior_long |>
  filter(iteration == last_iteration) |>
  left_join(prior_final_average, by = "effect") |>
  mutate(difference_pp = 100 * (probability  ))

p_difference <- ggplot(
  differences,
  aes(difference_pp, tissue, colour = effect)
) +
  #geom_vline(xintercept = 0, colour = "grey60", linetype = "dashed") +
  geom_point(size = 2) +
  facet_wrap(vars(effect), nrow = 1,   scales = "free_x") +
  scale_colour_manual(values = effect_colours) +
  labs(
    x = "Difference from across-tissue mean (percentage points)",
    y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank()
  )

print(p_difference)


panel_medians <- differences |>
  group_by(effect) |>
  summarise(
    median_pp = median(difference_pp, na.rm = TRUE),
    .groups = "drop"
  )



ggplot(
  differences,
  aes(difference_pp, tissue, colour = effect)
) +
  #geom_vline(xintercept = 0, colour = "grey60", linetype = "dashed") +
  geom_point(size = 2) +
  facet_wrap(vars(effect), nrow = 1,   scales = "free_x") +
  scale_colour_manual(values = effect_colours) +
  labs(
    x = "Difference from across-tissue mean (percentage points)",
    y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank()
  )+geom_vline(
    data = panel_medians,
    aes(xintercept = median_pp),
    colour = "grey40",
    linetype = "dashed"
  )



prior_hist$pi_add[which(prior_hist$iteration==18)]-  prior_hist$pi_add[which(prior_hist$iteration==17)]
prior_hist$pi_dom[which(prior_hist$iteration==18)]-  prior_hist$pi_dom[which(prior_hist$iteration==17)]
prior_hist$pi_rec[which(prior_hist$iteration==18)]-  prior_hist$pi_rec[which(prior_hist$iteration==17)]


