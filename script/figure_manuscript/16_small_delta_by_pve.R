# Run from the susie_mix project root:
# Rscript --vanilla script/figure_manuscript/16_small_delta_by_pve.R
# Or source this file and call small_delta_by_pve(). Base R, no refitting.
# For a single true causal SNP use small_delta_by_pve(causal_count = 1).
# For positive and negative true delta use small_delta_by_pve(by_sign = TRUE).
if (!exists("small_delta_panels", mode = "function"))
  source("script/figure_manuscript/15_small_delta.R", local = TRUE)

# With several causal SNPs in a locus, positive and negative deltas can coexist.
# Classify by simulated delta at the causal SNP, including unrecovered SNPs.
# Compare all methods at that same SNP and keep the original paired blocks.
pve_signed_tables <- function(e, counts, code_dir) {
  source(file.path(code_dir, "metrics.R"), local = TRUE)
  source(file.path(code_dir, "summaries.R"), local = TRUE)
  z <- sd_effect_table(e)
  mix <- e[e$method == "mix", ]
  ids <- c("cell","rep_id","causal","delta","pve","k","block")
  stopifnot(isTRUE(all.equal(z[ids], mix[ids], check.attributes = FALSE)),
            all(z$delta != 0))
  z$mix <- mix$recovered
  z$slider <- z$recovered

  groups <- split(z, interaction(z$pve, z$magnitude, z$direction, drop = TRUE))
  power <- sd_bind(lapply(groups, function(d) {
    rate <- function(m) sd_ratio(as.numeric(d[[m]]), rep(1, nrow(d)), d$block)
    ref <- rate("additive")
    sd_bind(lapply(names(small_delta_labels), function(m) {
      r <- rate(m)
      gain <- sd_interval(r,ref)
      if (m == "additive") gain[] <- NA_real_
      names(gain) <- paste0("diff_", names(gain))
      data.frame(pve = d$pve[1], scenario = d$scenario[1], direction = d$direction[1],
                 method = m, metric = "power", purity_gt = .5, blocks = r$blocks,
                 numerator = r$a, denominator = r$b,
                 as.list(sd_interval(r)), as.list(gain), row.names = NULL)
    }))
  }))
  det <- sd_detection(z, c("pve","direction"))
  s <- subset(power, method == "slider")
  i <- match(paste(det$pve,det$magnitude,det$direction),
             paste(s$pve,as.numeric(s$scenario),s$direction))
  stopifnot(!anyNA(i), all(s$denominator[i] == det$n_true),
            all(s$numerator[i] == det$cs_recovered),
            max(abs(100*s$diff_estimate[i]-det$net_gain_pp)) < 1e-8)
  if (length(counts) == 1L) {
    power$k <- counts
    det$k <- counts
  }
  list(performance = power, detection = det, pve = sort(unique(z$pve)), counts = counts)
}

# Use line type for sign in every column. Colour and shape distinguish the
# two lfsr thresholds in panel c, where line type previously carried the cutoff.
pve_cutoff_colors <- c("#008477","#8351A3")
pve_signed_legend <- function() {
  small_delta_legend(.46, .968, cex = 1.04)
  for (i in 1:2)
    legend(c(.583,.682)[i], .968, expression(delta > 0, delta < 0)[i], col = small_delta_ink,
           lty = i, lwd = 1.6, pch = 21, pt.bg = c(small_delta_ink,"white")[i],
           horiz = TRUE, bty = "n", xjust = 1, yjust = .5, cex = 1.08,
           text.col = small_delta_ink, seg.len = 2.8)
  legend(.978,.968, c("CS lfsr < 0.05   ","CS lfsr < 0.10"),
         pch = c(16,15), col = pve_cutoff_colors, horiz = TRUE, bty = "n",
         xjust = 1, yjust = .5, text.col = small_delta_ink, cex = 1.02)
}

pve_signed_lines <- function(d, key) {
  detection <- key == "detection"
  if (detection) {
    j <- match(d$lfsr, c(.05,.10))
    d$color <- pve_cutoff_colors[j]
    d$symbol <- c(21,22)[j]
  } else {
    j <- match(d$method, intersect(names(small_delta_labels), d$method))
    d$color <- small_delta_colors[d$method]
    d$symbol <- c(additive = 21, slider = 24, mix = 23)[d$method]
  }
  # A small horizontal offset keeps bars and symbols at the same magnitude distinct.
  neg <- d$direction == "negative"
  offset <- 2*(j-1) + neg
  step <- switch(key, detection = .004, gain = .010, power = .007)
  x <- d$x + (offset - max(offset)/2) * step
  for (i in split(seq_along(x), offset)) {
    i <- i[order(x[i])]
    lines(x[i], d$y[i], col = d$color[i[1]], lty = if (neg[i[1]]) 2 else 1, lwd = 1.5)
  }
  if (!detection)
    small_delta_bars(x, d$lo, d$hi, adjustcolor(d$color, alpha.f = .83), step, .87)
  points(x, d$y, pch = d$symbol, col = d$color, bg = ifelse(neg,"white",d$color),
         lwd = 1, cex = switch(key, gain = .61, power = .73, detection = .86))
}

pve_tables <- function(raw, code_dir, causal_count = NULL, by_sign = FALSE) {
  source(file.path(code_dir, "metrics.R"), local = TRUE)
  source(file.path(code_dir, "summaries.R"), local = TRUE)
  if (!is.null(causal_count)) {
    stopifnot(length(causal_count) == 1L, causal_count %in% 1:4)
    causal_count <- as.integer(causal_count)
  }
  counts <- if (is.null(causal_count)) 1:4 else causal_count
  p <- subset(raw$performance, scenario != "mixed" & k %in% counts)
  e <- subset(raw$effects, scenario != "mixed" & k %in% counts)
  # True zero has no direction. Include it in pooled power only when simulated.
  if (by_sign) {
    p <- p[as.numeric(p$scenario) != 0, ]
    e <- e[e$delta != 0, ]
  }
  magnitudes <- small_delta_magnitudes(p$scenario)
  levels <- sort(unique(p$pve))
  stopifnot(setequal(levels, (1:4)/10), setequal(p$method, names(small_delta_labels)),
            setequal(p$rep_id, 1:400), all(p$block == ceiling(p$rep_id/2)),
            all(e$block == ceiling(e$rep_id/2)), all(p$n_truth == p$k),
            all(abs(e$delta) == as.numeric(e$scenario)),
            !anyDuplicated(p[c("method","rep_id","cell")]),
            !anyDuplicated(e[c("method","rep_id","cell","causal")]),
            all(table(p$method, p$scenario, p$pve, factor(p$k, levels = counts)) > 0))
  p <- p[order(p$rep_id, p$cell, p$method), ]
  e <- e[order(e$rep_id, e$cell, e$causal, e$method), ]
  if (by_sign) return(pve_signed_tables(e, counts, code_dir))
  z <- sd_effect_table(e)

  # Pool selected K within a PVE. A K=4 data set contributes four causal SNPs.
  # sd_performance and sd_detection retain the original 200 replicate pairs
  # as blocks. Each paired contrast uses the same phenotypes for both methods.
  rows <- lapply(levels, function(v) {
    perf <- sd_performance(p[p$pve == v, ], pooled = TRUE)
    perf <- subset(perf, purity_gt == .5 & metric == "power")
    det <- sd_detection(z[z$pve == v, ])
    # At zero a non-additive call is a false call. Sign accuracy is undefined.
    if (any(det$magnitude == 0))
      det[det$magnitude == 0,c("snp_correct","snp_wrong","snp_correct_pct","snp_sign_accuracy_pct")] <- NA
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
  if (length(counts) == 1L) {
    power$k <- counts
    det$k <- counts
  }
  list(performance = power, detection = det, pve = levels, counts = counts)
}

# Independently add up the per-K counts exported on RCC. Intervals are always
# calculated from the replicate records, since the same loci recur across K.
pve_check <- function(tab, folder) {
  check <- function(d, ref, keys, values) {
    ref <- ref[ref$k %in% tab$counts, ]
    if ("direction" %in% names(d)) {
      # The two signs partition causal SNPs. One data set can contain both signs.
      # Zero has no sign, so it is absent from both signed series.
      if ("scenario" %in% keys) ref <- ref[as.numeric(ref$scenario) != 0, ]
      if ("magnitude" %in% keys) ref <- ref[ref$magnitude != 0, ]
      values <- setdiff(values, "datasets")
      d <- aggregate(d[values], d[keys], sum)
    }
    totals <- aggregate(ref[values], ref[keys], sum)
    key <- function(x) do.call(paste, x[keys])
    i <- match(key(d), key(totals))
    stopifnot(!anyNA(i), !anyDuplicated(i), nrow(d) == nrow(totals),
              all(as.matrix(d[values]) == as.matrix(totals[i,values])))
    message("Matched ", nrow(d), " rows to the RCC counts for K = ", paste(tab$counts, collapse = ", "), ".")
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

# Round the pooled interval range outwards to full ticks. Leave room for caps.
pve_gain_ticks <- function(gain, step = 5) {
  stopifnot(length(step) == 1, is.finite(step), step > 0)
  r <- range(gain$lo, gain$hi, gain$y, finite = TRUE)
  pad <- max(.06 * step, .018 * diff(r))
  step * seq(floor((r[1] - pad) / step), ceiling((r[2] + pad) / step))
}

# One power scale per row. Use the same gain axis across all four PVEs.
plot_small_delta_by_pve <- function(tab, gain_step = 5) {
  panels <- small_delta_panels(tab, group = "pve")[c("power","gain","detection")]
  signed <- "direction" %in% names(tab$performance)
  left <- c(.115, .417, .719)
  width <- .253
  top <- c(.851, .656, .461, .266)
  height <- .165
  gain_ticks <- pve_gain_ticks(panels$gain, gain_step)
  gain_lim <- range(gain_ticks)
  det_max <- min(100, 10*ceiling((max(panels$detection$y)+3)/10))
  det_lim <- c(-2,det_max+1)

  small_delta_start()
  one_group <- length(tab$counts) == 1L
  heading <- if (one_group) paste("GTEx LD  / ", tab$counts, if (tab$counts == 1) "causal SNP" else "causal SNPs") else "GTEx LD simulations"
  if (is.null(tab$slider_prior)) {
    text(.022, .968, heading, font = 2, adj = 0, cex = 1.2)
  } else {
    text(.022, .980, heading, font = 2, adj = 0, cex = 1.14)
    text(.022, .955, tab$slider_prior, adj = 0, col = "#496273", cex = .98)
  }
  if (signed) pve_signed_legend() else {
    small_delta_legend(.565, .968, cex = 1.09)
    small_delta_legend(.972, .968, detection = TRUE, cex = 1.02, gap = "    ")
  }
  segments(.022,.94,.973,.94, col = "#CBD7DE")
  headers <- c("Fine-mapping power", "Paired power gain", "Detection of non-additivity")
  units <- c("Causal SNPs recovered (%)", "Difference vs SuSiE 1.0 (percentage points)",
             "Detected among all causal SNPs (%)")
  if (any(panels$power$x == 0)) {
    headers[3] <- "Non-additivity calls"
    units[3] <- "Called among all causal SNPs (%)"
  }
  text(.044, .901, "PVE", font = 2, cex = 1.08)
  for (j in seq_along(left)) {
    text(left[j]-.026, .91, letters[j], adj = 0, font = 2, cex = 1.25)
    text(left[j], .91, headers[j], adj = 0, font = 2, cex = 1.18)
    text(left[j], .884, units[j], adj = 0, col = "#496273", cex = .95)
    text(left[j]+width/2, .052, expression("True "*abs(delta)), cex = 1.04)
  }
  for (i in seq_along(top))
    text(.044, top[i] - height/2, paste0(round(100*tab$pve[i]),"%"), cex = 1.27, font = 2)
  design <- if (one_group) sprintf("True K = %d. Fitted L = 10.", tab$counts) else "Each row pools 1-4 causal SNPs."
  if (signed) design <- paste(design, "Line type indicates the true sign of delta at each causal SNP.")
  text(.022, .018, paste(design,
       "CS purity > 0.50. Bars show 95% Monte Carlo intervals. Panel b uses paired differences and a common scale.",
       if (any(panels$power$x == 0)) "Calls at zero are false positives." else ""),
       adj = 0, col = "#496273", cex = .87)

  for (i in seq_along(tab$pve)) {
    for (j in seq_along(panels)) {
      key <- names(panels)[j]
      d <- panels[[j]]
      d <- d[d$stratum == tab$pve[i], ]
      lim <- switch(key, power = small_delta_limits(d, key), gain = gain_lim, detection = det_lim)
      pos <- c(left[j], left[j]+width, top[i]-height, top[i])
      small_delta_panel(d, key, pos, lim, bottom = i == length(tab$pve),
                        y_ticks = if (key == "gain") gain_ticks else NULL,
                        draw_series = if (signed) pve_signed_lines else NULL)
    }
  }
}

small_delta_by_pve <- function(
    input = "output/slider_small_delta/previous_full/summary/replicates.rds",
    output = "output/figure_manuscript/small_delta",
    code_dir = "script/simulation_slider_small_delta", causal_count = NULL, by_sign = FALSE,
    gain_step = 5, slider_prior = NULL) {
  if (dir.exists(input)) input <- file.path(input, "replicates.rds")
  raw <- readRDS(input)
  tab <- pve_tables(raw, code_dir, causal_count, by_sign)
  # Identify the NPMLE analysis from the archived fit plan and its actual
  # tissue assignments. A standalone results file may have no plan.
  plan_path <- file.path(dirname(dirname(input)), "plan.rds")
  if (!is.null(slider_prior)) {
    tab$slider_prior <- slider_prior
  } else if (file.exists(plan_path) && file.exists(file.path(code_dir,"npmle.csv"))) {
    plan <- readRDS(plan_path)
    if (identical(plan$settings$profile, "previous")) {
      source(file.path(code_dir,"design.R"), local = TRUE)
      stopifnot(isTRUE(all.equal(plan$priors, sd_priors(file.path(code_dir,"npmle.csv")))),
                all(raw$performance$prior_tissue == plan$loci$prior_tissue[raw$performance$rep_id]))
      tab$slider_prior <- "Slider with NPMLE prior"
    }
  }
  pve_check(tab, dirname(input))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  suffix <- if (length(tab$counts) == 1L) paste0("_k", tab$counts) else ""
  if (by_sign) suffix <- paste0(suffix, "_by_sign")
  path <- function(name, ext) file.path(output, paste0(name, "_by_pve", suffix, ".", ext))
  write.csv(tab$performance, path("power","csv"), row.names = FALSE)
  write.csv(tab$detection, path("detection","csv"), row.names = FALSE)
  small_delta_pdf(path("small_delta","pdf"), if (by_sign) 13.2 else 11.8, if (by_sign) 10.4 else 9.5,
                  plot_small_delta_by_pve(tab, gain_step))
  message("Saved figure and tables in ", normalizePath(output))
  invisible(tab)
}

if (sys.nframe() == 0L) do.call(small_delta_by_pve, as.list(commandArgs(TRUE)))
