# Run from the susie_mix project root:
# Rscript --vanilla script/figure_manuscript/16_small_delta_by_pve.R
# Or source this file and call small_delta_by_pve(). Base R, no refitting.
source("script/figure_manuscript/15_small_delta.R", local = TRUE)

pve_tables <- function(raw, code_dir) {
  source(file.path(code_dir, "metrics.R"), local = TRUE)
  source(file.path(code_dir, "summaries.R"), local = TRUE)
  p <- subset(raw$performance, scenario != "mixed")
  e <- subset(raw$effects, scenario != "mixed")
  magnitudes <- small_delta_magnitudes(p$scenario)
  levels <- sort(unique(p$pve))
  stopifnot(setequal(levels, (1:4)/10), setequal(p$method, names(small_delta_labels)),
            setequal(p$rep_id, 1:400), all(p$block == ceiling(p$rep_id/2)),
            all(e$block == ceiling(e$rep_id/2)), all(p$n_truth == p$k),
            all(abs(e$delta) == as.numeric(e$scenario)),
            !anyDuplicated(p[c("method","rep_id","cell")]),
            !anyDuplicated(e[c("method","rep_id","cell","causal")]),
            all(table(p$method, p$scenario, p$pve, factor(p$k, levels = 1:4)) > 0))
  p <- p[order(p$rep_id, p$cell, p$method), ]
  e <- e[order(e$rep_id, e$cell, e$causal, e$method), ]
  z <- sd_effect_table(e)

  # Pool all K within a PVE. A K=4 data set contributes four causal SNPs.
  # sd_performance and sd_detection retain the original 200 replicate pairs
  # as blocks. Each paired contrast uses the same phenotypes for both methods.
  rows <- lapply(levels, function(v) {
    perf <- sd_performance(p[p$pve == v, ], pooled = TRUE)
    perf <- subset(perf, purity_gt == .5 & metric == "power")
    det <- sd_detection(z[z$pve == v, ])
    stopifnot(nrow(perf) == 3*length(magnitudes), nrow(det) == 2*length(magnitudes))
    list(power = data.frame(pve = v, perf), detection = data.frame(pve = v, det))
  })
  power <- sd_bind(lapply(rows, "[[", "power"))
  det <- sd_bind(lapply(rows, "[[", "detection"))
  ref <- subset(power, method == "slider")
  j <- match(paste(det$pve,det$magnitude), paste(ref$pve,as.numeric(ref$scenario)))
  stopifnot(!anyNA(j), all(ref$denominator[j] == det$n_true),
            all(ref$numerator[j] == det$cs_recovered),
            max(abs(100*ref$diff_estimate[j] - det$net_gain_pp)) < 1e-8)
  list(performance = power, detection = det, pve = levels)
}

# Independently add up the per-K counts exported on RCC. Intervals are always
# calculated from the replicate records, since the same loci recur across K.
pve_check <- function(tab, folder) {
  check <- function(d, ref, keys, values) {
    totals <- aggregate(ref[values], ref[keys], sum)
    key <- function(x) do.call(paste, x[keys])
    i <- match(key(d), key(totals))
    stopifnot(!anyNA(i), !anyDuplicated(i), nrow(d) == nrow(totals),
              all(as.matrix(d[values]) == as.matrix(totals[i,values])))
    message("Matched ", nrow(d), " pooled rows to the RCC counts for K = 1 to 4.")
  }
  f <- file.path(folder,"by_causal_count_and_pve.csv")
  if (file.exists(f)) {
    ref <- subset(read.csv(f), scenario != "mixed" & purity_gt == .5 & metric == "power")
    check(tab$performance, ref, c("pve","scenario","method"), c("datasets","numerator","denominator"))
  }
  f <- file.path(folder,"delta_by_causal_count_and_pve.csv")
  if (file.exists(f)) {
    ref <- subset(read.csv(f), architecture == "common")
    check(tab$detection, ref, c("pve","magnitude","lfsr_lt"),
          c("n_true","cs_recovered","cs_called","gained","lost","gained_without_cs_call"))
  }
}

# One row per fraction of variance explained. Only the power axis varies by row.
plot_small_delta_by_pve <- function(tab) {
  panels <- small_delta_panels(tab, group = "pve")[c("power","gain","detection")]
  left <- c(.115, .417, .719)
  width <- .253
  top <- c(.851, .656, .461, .266)
  height <- .165
  gain_lim <- small_delta_limits(panels$gain, "gain")
  det_max <- min(100, 10*ceiling((max(panels$detection$y)+3)/10))
  det_lim <- c(-2,det_max+1)

  small_delta_start()
  text(.022, .968, "GTEx LD simulations", font = 2, adj = 0, cex = 1.2)
  small_delta_legend(.565, .968, cex = 1.09)
  small_delta_legend(.972, .968, detection = TRUE, cex = 1.02, gap = "    ")
  segments(.022,.94,.973,.94, col = "#CBD7DE")
  headers <- c("Fine-mapping power", "Paired power gain", "Detection of non-additivity")
  units <- c("Causal SNPs recovered (%)", "Difference vs SuSiE 1.0 (percentage points)",
             "Detected among all causal SNPs (%)")
  text(.044, .901, "PVE", font = 2, cex = 1.08)
  for (j in seq_along(left)) {
    text(left[j]-.026, .91, letters[j], adj = 0, font = 2, cex = 1.25)
    text(left[j], .91, headers[j], adj = 0, font = 2, cex = 1.18)
    text(left[j], .884, units[j], adj = 0, col = "#496273", cex = .95)
    text(left[j]+width/2, .052, expression("True "*abs(delta)), cex = 1.04)
  }
  for (i in seq_along(top))
    text(.044, top[i] - height/2, paste0(round(100*tab$pve[i]),"%"), cex = 1.27, font = 2)
  text(.022, .018, paste("PVE = proportion of variance explained. Each row pools 1-4 causal SNPs.",
       "CS purity > 0.50. Bars in a and b show pointwise 95% Monte Carlo intervals."),
       adj = 0, col = "#496273", cex = .87)

  for (i in seq_along(tab$pve)) {
    for (j in seq_along(panels)) {
      key <- names(panels)[j]
      d <- panels[[j]]
      d <- d[d$stratum == tab$pve[i], ]
      lim <- switch(key, power = small_delta_limits(d, key), gain = gain_lim, detection = det_lim)
      pos <- c(left[j], left[j]+width, top[i]-height, top[i])
      small_delta_panel(d, key, pos, lim, bottom = i == length(tab$pve))
    }
  }
}

small_delta_by_pve <- function(
    input = "output/slider_small_delta/previous_full/summary/replicates.rds",
    output = "output/figure_manuscript/small_delta",
    code_dir = "script/simulation_slider_small_delta") {
  if (dir.exists(input)) input <- file.path(input, "replicates.rds")
  tab <- pve_tables(readRDS(input), code_dir)
  pve_check(tab, dirname(input))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  write.csv(tab$performance, file.path(output,"power_by_pve.csv"), row.names = FALSE)
  write.csv(tab$detection, file.path(output,"detection_by_pve.csv"), row.names = FALSE)
  small_delta_pdf(file.path(output,"small_delta_by_pve.pdf"), 11.8, 9.5,
                  plot_small_delta_by_pve(tab))
  message("Saved figure and tables in ", normalizePath(output))
  invisible(tab)
}

if (sys.nframe() == 0L) do.call(small_delta_by_pve, as.list(commandArgs(TRUE)))
