.libPaths(c("C:/Users/willi/AppData/Local/R/win-library/4.6","C:/Users/willi/AppData/Local/R/win-library/4.5",.libPaths()))
options(prior_recovery.null_run=FALSE)
source("experiments/slider_prior_recovery_sim_2026-12-01/run_null20.R")
# Worker count is an operational setting and does not change saved scientific settings.
CONFIG$workers <- 6L
prior_recovery_null20 <- psim_run(CONFIG)
