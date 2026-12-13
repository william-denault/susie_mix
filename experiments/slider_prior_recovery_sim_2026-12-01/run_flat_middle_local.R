.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6","C:/Users/willi/AppData/Local/R/win-library/4.5",.libPaths()))
options(prior_recovery.flat_run=FALSE)
source("experiments/slider_prior_recovery_sim_2026-12-01/run_flat_middle.R")
CONFIG$workers <- 12L
prior_recovery_flat_middle <- psim_run(CONFIG)
