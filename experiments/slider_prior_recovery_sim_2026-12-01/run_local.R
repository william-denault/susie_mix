.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6", "C:/Users/willi/AppData/Local/R/win-library/4.5", .libPaths()))
options(prior_recovery.run=FALSE)
source("experiments/slider_prior_recovery_sim_2026-12-01/run_simulation.R")
CONFIG$output_dir <- "experiments/slider_prior_recovery_sim_2026-12-01/results_18000"
CONFIG$display_plots <- FALSE
result <- psim_run(CONFIG)
