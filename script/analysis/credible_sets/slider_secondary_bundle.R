#!/usr/bin/env Rscript
# Portable entry point, packaged as slider_secondary/run.R.
# From the susie_mix root: source("slider_secondary/run.R") for saved scores.
# Then secondary_refit("pilot") or secondary_refit("full") for Slurm refits.
# Rscript --vanilla slider_secondary/run.R local|scores|pilot|full|test
secondary_dir <- "slider_secondary"
if (!file.exists(file.path(secondary_dir, "comparison_index.rds")))
  stop("Extract slider_secondary.zip in the susie_mix root. Keep that working directory.")
source(file.path(secondary_dir, "slider_secondary_signals.R"), local = TRUE)
source(file.path(secondary_dir, "slider_secondary_refit.R"), local = TRUE)
source(file.path(secondary_dir, "02_agreement.R"), local = TRUE)

secondary_refit <- function(mode = c("pilot","full","test"), shards = 32L, parallel_jobs = 8L) {
  slider_secondary_refit(match.arg(mode),
                         pairs = file.path(secondary_dir, "tables/pairs.csv"),
                         shards = shards, parallel_jobs = parallel_jobs, scripts = secondary_dir)
}

secondary_summary <- function(full_scores = TRUE, root = ss_root,
                              out = if (full_scores) ss_dir else file.path(ss_dir, "local")) {
  # Use the original one-to-one matching, including all the .05 decisions.
  # Only scores from the same scan may complete the replicated .10 row.
  index <- readRDS(file.path(secondary_dir, "comparison_index.rds"))
  stopifnot(all(agreement_panel_group(index) == index$panel_group))
  if (full_scores) index <- ss_fill_scores(index, root, out)
  results <- slider_secondary_signals(index, out)
  rates <- do.call(rbind, lapply(split(index, index$method), function(x)
    agreement_rates(x, unique(x$method), "all")$rates))
  panel <- agreement_panel_rates(rates)
  known <- read.csv(file.path(secondary_dir, "reference_rates.csv"))
  key <- function(d) paste(d$method,d$group,d$threshold)
  j <- match(key(panel), key(known))
  stopifnot(nrow(panel) == 12L, !anyDuplicated(key(panel)), !anyNA(j),
            all(panel$n == known$n[j]), all(is.na(known$positives[j]) |
                                              panel$positives == known$positives[j]))
  if (full_scores) stopifnot(all(panel$unknown == 0L), all(is.finite(panel$percent)))
  ss_write(panel, out, "agreement_panel_rates")
  ss_write(rates, out, "agreement_cs_rates")
  if (full_scores) {
    message("Fig. S37, all replicated CSs")
    print(subset(panel, group == "Replicated"), row.names=FALSE, digits=5)
    if (capabilities("cairo")) {
      save_agreement_panels(out, panel)
    } else {
      pdf(file.path(out, "agreement_enrichment.pdf"), width=7.2, height=3.65, pointsize=9)
      tryCatch(plot_agreement_enrichment(supplement=TRUE, rates=panel), finally=dev.off())
    }
  } else {
    message("Local mode uses exact 1-to-2 scores. The overall replicated .10 row needs RCC.")
  }
  message("Tables in ",normalizePath(out))
  invisible(c(results, list(panel=panel)))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  mode <- if (length(args)) match.arg(args[1], c("scores","local","pilot","full","test")) else "scores"
  if (mode %in% c("local","scores")) secondary_summary(mode == "scores") else secondary_refit(mode)
} else {
  # Sourcing is safe. No Slurm submission until the explicit refit call.
  has_scores <- all(file.exists(file.path(ss_root, c("npmle","unimodal"), "delta_summary.rds")))
  secondary_results <- secondary_summary(has_scores)
}
