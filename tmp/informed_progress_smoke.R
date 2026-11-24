source("script/informed_em/plot_informed_progress.R")
project <- tempfile("informed_monitor_", tmpdir = "tmp")
root <- file.path(project, "results_slide_prior_informed_em")
branch <- file.path(project, "workflows/slider_prior_informed_em")
dir.create(root, recursive = TRUE)
dir.create(branch, recursive = TRUE)
csv <- function(x, f) write.csv(x, f, row.names = FALSE)
weights <- sprintf("w_%02d", 1:17)
genes <- c("T", "G1", "G2", "G3")
make_iteration <- function(i, results, receipts) {
  d <- file.path(root, sprintf("iteration_%03d", i))
  dir.create(file.path(d, "results"), recursive = TRUE)
  b <- file.path(d, "batches/batch_001/receipts")
  dir.create(b, recursive = TRUE)
  csv(data.frame(gene = genes), file.path(d, "manifest.csv"))
  for (g in results) saveRDS(list(), file.path(d, "results", paste0(g, ".rds")))
  for (g in receipts) writeLines("{}", file.path(b, paste0(g, ".json")))
}
make_iteration(0, c("T", "G1", "FOREIGN"), "T")
initial <- data.frame(tissue = c("T", "Brain"), iteration = 0, batch = 0,
  stage = 0, phase = "bootstrap", prior_role = "input")
for (nm in weights) initial[[nm]] <- .03
initial$w_09 <- .52
csv(initial, file.path(branch, "initial_priors.csv"))
# Before publication: no plan/summary/root history yet. In particular gene T
# must remain T rather than becoming TRUE.
a <- plot_informed_progress(project, show = FALSE)
stopifnot(a$progress$saved_results == 2, a$progress$worker_receipts == 1,
  a$progress$genes_expected == 4, nrow(a$change) == 0, nrow(a$history) == 2,
  "T" %in% a$history$tissue)
summary <- data.frame(iteration = 0:2, genes = 4, updates_completed = 0,
  updates_planned = c(1, 2, 2), status = c("running", "planned", "planned"))
csv(summary, file.path(root, "iteration_summary.csv"))
csv(data.frame(iteration = c(0, 1, 1, 2, 2)), file.path(branch, "stages.csv"))
csv(initial, file.path(root, "prior_history.csv"))
plots_dir <- "tmp/informed_progress_preview"
b <- plot_informed_progress(project, save_dir = file.path(plots_dir, "initialization"), show = FALSE)
stopifnot(nrow(b$progress) == 3, b$progress$receipt_percent[1] == 25,
  b$progress$stages_planned[2] == 2, length(b$plots) == 3)
bootstrap <- initial; bootstrap$stage <- 1; bootstrap$prior_role <- "after_update"
repeated_input <- initial; repeated_input$iteration <- 1
repeated_input$stage <- 1; repeated_input$phase <- "minibatch"
update1 <- repeated_input; update1$stage <- 2; update1$batch <- 1
update1$prior_role <- "after_update"; update1$w_09 <- .50; update1$w_17 <- .05
update2 <- update1; update2$stage <- 3; update2$batch <- 2
update2$w_09 <- .48; update2$w_01 <- .05
history <- rbind(initial, bootstrap, repeated_input, update1, update2)
csv(history, file.path(root, "prior_history.csv"))
make_iteration(1, genes, genes)
# Published per-iteration history is cumulative: fallback must not concatenate.
csv(history, file.path(root, "iteration_001/prior_history.csv"))
summary$updates_completed <- c(1, 2, 0)
summary$status <- c("completed", "completed", "planned")
csv(summary, file.path(root, "iteration_summary.csv"))
c <- plot_informed_progress(project, save_dir = file.path(plots_dir, "online"), show = FALSE)
stopifnot(nrow(c$history) == 6, nrow(c$change) == 4,
  all(abs(c$change$L1_change - .04) < 1e-12),
  all(c$change_summary$sd_change == 0),
  identical(sort(unique(c$history$update_index)), 0:2), length(c$plots) == 4)
file.rename(file.path(root, "prior_history.csv"), file.path(root, "saved_history.csv"))
d <- plot_informed_progress(project, show = FALSE)
stopifnot(identical(c$change, d$change))
cat("PASS: initial fallback, incomplete initialization, exact gene T, foreign-file filtering,\n",
  "planned scans, cumulative history fallback, bootstrap/input exclusion, L1 and SD, PNG rendering.\n")
