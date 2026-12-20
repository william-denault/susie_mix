# From the susie_mix root, run after 15_small_delta.R. No model fits.
# Match the earlier n=500 partial dominant / partial recessive experiment
# to the present |delta|=0.50 design. The two runs used different draws, so
# this is a descriptive standardization, not a paired comparison of runs.
# Slider also changed from uniform weights to the NPMLE prior.
small_delta_history <- function(
    input = "output/slider_small_delta/previous_full/summary/replicates.rds",
    history = "plot/sim_plot/summary_cache/replicate_metrics.rds",
    output = "output/figure_manuscript/small_delta") {
  if (dir.exists(input)) input <- file.path(input, "replicates.rds")
  sim <- readRDS(input)
  current <- subset(sim$performance, scenario == "0.50")
  # Use the actual sign composition for each data set, including any omissions.
  e <- subset(sim$effects, scenario == "0.50" & method == "slider")
  key <- function(x) paste(x$rep_id, x$cell)
  positives <- rowsum(as.integer(e$delta > 0), key(e), reorder = FALSE)
  current$positive <- positives[match(key(current), rownames(positives)), 1]
  cell <- function(k,pve,positive) paste(k,round(100*pve),positive,sep="/")
  current$stratum <- cell(current$k, current$pve, current$positive)
  target <- table(current$stratum[current$method == "mix"])

  codes <- c("SuSiE" = "additive", "SuSiE-mix" = "mix", "SuSiE-slide-prior" = "slider")
  old <- subset(readRDS(history), K %in% 1:4 & pve %in% (1:4/10) &
                method %in% names(codes) & grepl("^add0_rec0_dom0_prec[0-4]_pdom[0-4]$",configuration))
  old$positive <- as.integer(sub(".*_pdom", "", old$configuration))
  old$stratum <- cell(old$K, old$pve, old$positive)
  old$method <- unname(codes[old$method])
  stopifnot(!anyNA(current$positive), all(abs(e$delta) == .5), all(old$K == old$n_causal),
            all(names(target) %in% old$stratum), !anyDuplicated(old[c("stratum","method","seed")]))
  old <- old[old$stratum %in% names(target), ]
  # Within each K x PVE x positive-count cell distribute the target mass
  # evenly over the available historical replicates, then pool counts.
  n <- table(old$stratum, old$method)
  stopifnot(all(n > 0), all(n[,1] == n[,2]), all(n[,1] == n[,3]))
  old$w <- as.numeric(target[old$stratum]) / as.numeric(n[old$stratum,1])

  compare <- function(k,m) {
    a <- current[current$method == m & (k == "All" | current$k == k), ]
    b <- old[old$method == m & (k == "All" | old$K == k), ]
    stopifnot(abs(nrow(a) - sum(b$w)) < 1e-6)
    power <- 100*sum(a$recovered)/sum(a$n_truth)
    reference <- 100*sum(b$w*b$recovered)/sum(b$w*b$n_causal)
    coverage <- 100*sum(a$covered)/sum(a$n_cs)
    ref_coverage <- 100*sum(b$w*b$covered_cs)/sum(b$w*b$n_cs)
    data.frame(K = k, method = m, abs_delta = .5, current_datasets = nrow(a),
               earlier_datasets = nrow(b), current_power_pct = power,
               earlier_power_pct = reference, power_difference_pp = power-reference,
               current_coverage_pct = coverage, earlier_coverage_pct = ref_coverage,
               coverage_difference_pp = coverage-ref_coverage)
  }
  rows <- lapply(c("All",as.character(1:4)), function(k)
    do.call(rbind, lapply(unname(codes), function(m) compare(k,m))))
  ans <- do.call(rbind,rows)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  write.csv(ans, file.path(output,"earlier_partial_effects.csv"), row.names = FALSE)
  print(subset(ans, method == "mix"), digits = 4, row.names = FALSE)
  invisible(ans)
}

if (sys.nframe() == 0L) do.call(small_delta_history, as.list(commandArgs(TRUE)))
