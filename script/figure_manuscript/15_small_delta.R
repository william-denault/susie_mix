# From susie_mix, run Rscript --vanilla script/figure_manuscript/15_small_delta.R
# Or source this file and call small_delta_figures(). No refitting or add-on packages.
# K is the number of causal SNPs. The number of fitted components was fixed at L=10.
# The panels show only common |delta|, with all four PVEs pooled.

small_delta_labels <- c(additive = "SuSiE 1.0", slider = "Slider", mix = "SuSiE-MIX")
small_delta_colors <- c(additive = "#335D96", slider = "#008477", mix = "#C34E19")
small_delta_shapes <- c(additive = 16, slider = 17, mix = 18)
small_delta_ticks <- c(.05, .10, .20, .35, .50)
small_delta_ink <- "#142D41"
small_delta_grid <- "#DDE5EA"

# Accept the extended scenarios only when they have actually been fitted.
small_delta_magnitudes <- function(scenarios) {
  x <- sort(unique(as.numeric(as.character(scenarios[scenarios != "mixed"]))))
  if (!all(small_delta_ticks %in% x) || !all(x %in% c(0, small_delta_ticks, .75, 1)))
    stop("Unexpected common magnitudes. Check the simulation design.")
  x
}

# Reuse the exact numerator, denominator and block calculations of the RCC run.
# Each replicate pair stays together across all PVE values and causal counts.
small_delta_tables <- function(raw, code_dir) {
  source(file.path(code_dir, "metrics.R"), local = TRUE)
  source(file.path(code_dir, "summaries.R"), local = TRUE)
  p <- subset(raw$performance, scenario != "mixed")
  e <- subset(raw$effects, scenario != "mixed")
  magnitudes <- small_delta_magnitudes(p$scenario)
  stopifnot(setequal(p$method, names(small_delta_labels)), setequal(p$k, 1:4),
            setequal(p$pve, c(.10, .20, .30, .40)), all(p$n_truth == p$k),
            all(p$block == ceiling(p$rep_id / 2)), all(e$block == ceiling(e$rep_id / 2)),
            all(abs(e$delta) == as.numeric(e$scenario)),
            !anyDuplicated(p[c("method","rep_id","cell")]),
            !anyDuplicated(e[c("method","rep_id","cell","causal")]))
  # Keep the matched data in the same order even if the archive has been sorted.
  p <- p[order(p$rep_id, p$cell, p$method), ]
  e <- e[order(e$rep_id, e$cell, e$causal, e$method), ]
  z <- sd_effect_table(e)
  stopifnot(nrow(z) == sum(p$n_truth[p$method == "slider"]),
            sum(z$recovered) == sum(p$recovered[p$method == "slider"]),
            sum(z$additive) == sum(p$recovered[p$method == "additive"]))

  # Pool over PVE as a ratio of totals. The "All" stratum also pools K by
  # the number of true SNPs (power) or reported credible sets (coverage).
  strata <- c("All", as.character(1:4))
  parts <- lapply(strata, function(count) {
    a <- if (count == "All") p else p[p$k == count, ]
    b <- if (count == "All") z else z[z$k == count, ]
    perf <- sd_performance(a, pooled = TRUE)
    det <- sd_detection(b)
    det$uncalled_pct_of_gains <- with(det, ifelse(gained > 0, 100*gained_without_cs_call/gained, NA))
    # A second summary pools all magnitudes, still clustering by replicate pair.
    a$scenario <- "All"
    overall <- sd_performance(a, pooled = TRUE)
    list(performance = data.frame(K = count, rbind(perf, overall)),
         detection = data.frame(K = count, det))
  })
  perf <- sd_bind(lapply(parts, "[[", "performance"))
  det <- sd_bind(lapply(parts, "[[", "detection"))
  # The net count of Slider-only gains minus losses must agree with paired power.
  power <- subset(perf, method == "slider" & purity_gt == .5 & metric == "power" & scenario != "All")
  at <- match(paste(det$K, det$magnitude), paste(power$K, as.numeric(power$scenario)))
  stopifnot(nrow(power) == length(strata)*length(magnitudes), nrow(det) == 2*nrow(power), !anyNA(at),
            all(power$denominator[at] == det$n_true),
            all(power$numerator[at] == det$cs_recovered),
            max(abs(100*power$diff_estimate[at] - det$net_gain_pp)) < 1e-8)
  list(performance = perf, detection = det, strata = strata)
}

# Cross-check all common magnitudes against RCC, when the summary CSVs are present.
small_delta_check <- function(tab, folder) {
  compare <- function(file, actual, keys, values) {
    path <- file.path(folder, file)
    if (!file.exists(path)) return(invisible(NULL))
    original <- read.csv(path, stringsAsFactors = FALSE)
    key <- function(x) do.call(paste, x[keys])
    stopifnot(!anyDuplicated(key(original)), !anyDuplicated(key(actual)))
    i <- match(key(actual), key(original))
    if (anyNA(i) || !isTRUE(all.equal(actual[values], original[i, values],
                                     check.attributes = FALSE, tolerance = 1e-9)))
      stop("Recomputed totals or intervals disagree with ", path)
    message("Verified ", nrow(actual), " pooled rows against ", file)
  }
  compare("pooled.csv", subset(tab$performance, K == "All" & scenario != "All"),
          c("scenario","method","purity_gt","metric"),
          c("numerator","denominator","estimate","lo","hi","diff_estimate","diff_lo","diff_hi"))
  compare("delta_detection.csv", subset(tab$detection, K == "All"),
          c("architecture","magnitude","lfsr_lt"),
          c("n_true","cs_recovered","cs_called","cs_detected_pct","gained","lost",
            "gained_without_cs_call","uncalled_gain_minus_all_loss_pp","lo_pp","hi_pp"))
}

# Prepare tidy coordinates for the four panels. Clip only plotted interval ends
# for bounded proportions. The CSVs retain the original Monte Carlo intervals.
small_delta_panels <- function(tab, group = "K") {
  perf <- subset(tab$performance, purity_gt == .5 & scenario != "All")
  rate <- function(metric_name, gain = FALSE) {
    d <- perf[perf$metric == metric_name, ]
    if (gain) d <- d[d$method != "additive", ]
    out <- data.frame(stratum = d[[group]], x = as.numeric(d$scenario), method = d$method,
                      y = 100 * if (gain) d$diff_estimate else d$estimate,
                      lo = 100 * if (gain) d$diff_lo else pmax(d$lo, 0),
                      hi = 100 * if (gain) d$diff_hi else pmin(d$hi, 1))
    out$direction <- d$direction
    out
  }
  a <- tab$detection
  detection <- data.frame(stratum = a[[group]], x = a$magnitude, method = "slider",
                          y = a$cs_detected_pct, lfsr = a$lfsr_lt)
  detection$direction <- a$direction
  list(power = rate("power"), coverage = rate("coverage"),
       gain = rate("power", TRUE), detection = detection)
}

small_delta_limits <- function(d, key) {
  if (key == "detection") return(c(-2, 102))
  limits <- range(c(d$y, d$lo, d$hi, if (key == "coverage") 95), finite = TRUE)
  if (key == "gain") {
    # Use the observed paired interval endpoints, with room for the end caps.
    pad <- if (diff(limits) > 0) .045 * diff(limits) else .5
    return(limits + c(-pad, pad))
  }
  span <- max(5, diff(limits))
  c(max(-1, mean(limits) - .59*span), min(101, mean(limits) + .59*span))
}

# Use identical whiskers for absolute and paired power. The latter use the
# paired SE from the replicate blocks and can be shorter than a plot symbol.
small_delta_bars <- function(x, lo, hi, color, step, size = 1) {
  cap <- min(xinch(.020 * size), .36 * step)
  segments(x, lo, x, hi, col = color, lwd = 1.06 * size)
  for (end in list(lo, hi))
    segments(x - cap, end, x + cap, end, col = color, lwd = 1.06 * size)
}

small_delta_start <- function() {
  par(mar = rep(0,4), fig = c(0,1,0,1), new = FALSE, family = "sans",
      fg = small_delta_ink, col.axis = small_delta_ink, col = small_delta_ink)
  plot.new()
  plot.window(c(0,1), c(0,1), xaxs = "i", yaxs = "i")
}

small_delta_legend <- function(x, y, detection = FALSE, cex = 1, gap = "") {
  if (detection) {
    legend(x, y, c(paste0("CS lfsr < 0.05",gap), "CS lfsr < 0.10"), col = small_delta_colors["slider"],
           pch = c(16,1), lty = c(1,2), lwd = 1.4, horiz = TRUE, xjust = 1, yjust = .5,
           cex = cex, bty = "n", text.col = small_delta_ink)
  } else {
    legend(x, y, small_delta_labels, col = small_delta_colors, pch = small_delta_shapes,
           lty = 1, lwd = 1.4, horiz = TRUE, xjust = 1, yjust = .5,
           cex = cex, bty = "n", text.col = small_delta_ink)
  }
}

# Use the true numerical spacing. Explicit labels keep 0.05 and 0.10 visible.
small_delta_panel <- function(d, key, region, lim, compact = FALSE, left = TRUE, bottom = TRUE,
                              draw_series = NULL, y_ticks = NULL) {
  par(fig = region, mar = rep(0,4), new = TRUE, mgp = c(2,.4,0), tcl = -.22)
  plot.new()
  ticks <- sort(unique(d$x))
  plot.window(range(ticks) + c(-.038,.038), lim, xaxs = "i", yaxs = "i")
  at <- if (is.null(y_ticks)) pretty(lim, n = if (compact) 4 else 5) else y_ticks
  at <- at[at >= lim[1] & at <= lim[2]]
  if (key != "gain") at <- at[at >= 0 & at <= 100]
  abline(h = at, col = small_delta_grid, lwd = .8)
  if (key %in% c("coverage","gain"))
    abline(h = if (key == "coverage") 95 else 0, col = "#496273", lty = 2, lwd = 1)
  tick_cex <- if (compact) .85 else if (length(at) > 11) .79 else .93
  if (left) axis(2, at, las = 1, cex.axis = tick_cex, gap.axis = 0)
  axis(1, ticks, labels = FALSE)
  if (bottom) {
    labs <- sprintf("%.2f", ticks)
    if (compact || max(ticks) == 1) labs <- sub("^0", "", labs)
    labs[ticks == 0] <- "0"
    size <- if (compact) .83 else .93
    row <- rep(.4, length(ticks))
    if (diff(ticks[1:2]) < 1.1*max(strwidth(labs[1:2], cex = size))) row[2] <- 1.2
    mtext(labs, 1, at = ticks, line = row, cex = size)
  }
  box(bty = "l", col = "#476175")
  if (!is.null(draw_series)) return(draw_series(d, key))
  if (key == "detection") {
    for (i in 1:2) {
      a <- d[d$lfsr == c(.05,.10)[i], ]
      a <- a[order(a$x), ]
      lines(a$x, a$y, col = small_delta_colors["slider"], lty = i, lwd = 1.5)
      points(a$x, a$y, pch = c(16,21)[i], col = small_delta_colors["slider"],
             bg = "white", lwd = 1.25, cex = if (compact) .75 else .95)
    }
    return(invisible(NULL))
  }
  methods <- intersect(names(small_delta_labels), d$method)
  step <- if (max(ticks) == 1) .014 else .009
  if (key == "gain") step <- step * 1.35
  shifts <- (seq_along(methods) - mean(seq_along(methods))) * step
  for (i in seq_along(methods)) {
    m <- methods[i]
    a <- d[d$method == m, ]
    a <- a[order(a$x), ]
    x <- a$x + shifts[i]
    color <- small_delta_colors[m]
    lines(x, a$y, col = color, lwd = 1.35)
    small_delta_bars(x, a$lo, a$hi, color, step, if (compact) .82 else 1)
    points(x, a$y, col = color, pch = small_delta_shapes[m],
           cex = (if (compact) .75 else .94) * (if (key == "gain") .72 else 1))
  }
}

small_delta_titles <- c(power = "Fine-mapping power", coverage = "Coverage of 95% credible sets",
                        gain = "Paired power gain over SuSiE 1.0", detection = "Detection of non-additivity")
small_delta_y <- c(power = "Causal SNPs recovered (%)", coverage = "Sets with a causal SNP (%)",
                   gain = "Difference (percentage points)", detection = "All causal SNPs (%)")

small_delta_page <- function(panels, count, n_data) {
  small_delta_start()
  title <- if (count == "All") "All causal counts" else
    if (count == "1") "1 causal SNP" else paste(count, "causal SNPs")
  text(.034, .953, title, adj = 0, font = 2, cex = 1.58)
  text(.034, .918, paste(format(n_data, big.mark = ","), "data sets across four PVE levels"),
       adj = 0, col = "#496273", cex = .98)
  small_delta_legend(.976, .944, cex = 1.07)
  segments(.034, .895, .976, .895, col = "#C7D4DB")
  x <- c(.091,.576,.091,.576)
  top <- c(.813,.813,.406,.406)
  for (i in 1:4) {
    text(x[i] - .054, top[i]+.042, letters[i], adj = 0, font = 2, cex = 1.19)
    text(x[i] - .026, top[i]+.042, small_delta_titles[i], adj = 0, font = 2, cex = 1.13)
    text(x[i] - .055, top[i]-.129, small_delta_y[i], srt = 90, cex = .96)
    text(x[i]+.196, top[i]-.32, expression("True "*abs(delta)), cex = 1.05)
  }
  text(.034, .028, "CS purity > 0.50. Bars show pointwise 95% Monte Carlo intervals in a-c. Dashed rules mark 95% coverage and zero gain.",
       adj = 0, cex = .88, col = "#496273")
  for (i in 1:4) {
    d <- panels[[i]]
    d <- d[d$stratum == count, ]
    key <- names(panels)[i]
    lim <- small_delta_limits(d, key)
    small_delta_panel(d, key, c(x[i],x[i]+.392,top[i]-.26,top[i]), lim)
    if (i == 4) {
      legend("topleft", c("CS lfsr < 0.05", "CS lfsr < 0.10"),
             col = small_delta_colors["slider"], pch = c(16,1), lty = c(1,2),
             bty = "n", lwd = 1.4, cex = .91, text.col = small_delta_ink)
    }
  }
}

small_delta_grid_page <- function(panels, strata) {
  small_delta_start()
  text(.035, .965, "Fine-mapping by number of causal SNPs", adj = 0, font = 2, cex = 1.58)
  small_delta_legend(.98, .966, cex = 1.09)
  left <- .065 + (0:4)*.186
  width <- .17
  top <- c(.853,.646,.439,.232)
  for (j in 1:5)
    text(left[j]+width/2, .915, c("All counts", "1 causal SNP", paste(2:4,"causal SNPs"))[j],
         font = 2, cex = 1.1)
  segments(.035,.896,.979,.896, col = "#C7D4DB")
  units <- c(" (%)"," (%)"," (percentage points)"," (% of all causal SNPs)")
  for (i in 1:4)
    text(.035, top[i]+.021, paste0(letters[i],"    ",small_delta_titles[i],units[i]),
         adj = 0, font = 2, cex = 1.04)
  small_delta_legend(.98, top[4]+.022, detection = TRUE, cex = .92)
  text(.52,.031,expression("True "*abs(delta)),cex=1.04)
  text(.035,.012,"CS purity > 0.50. All columns pool four PVE levels. Bars show pointwise 95% Monte Carlo intervals in a-c. Dashed rules mark 95% coverage and zero gain.",
       adj = 0, col = "#496273", cex = .87)
  for (i in 1:4) {
    key <- names(panels)[i]
    d <- panels[[i]]
    lim <- small_delta_limits(d, key)
    for (j in 1:5)
      small_delta_panel(d[d$stratum == strata[j], ], key, c(left[j],left[j]+width,top[i]-.154,top[i]),
                        lim, compact = TRUE, left = (j == 1), bottom = (i == 4))
  }
}

small_delta_pdf <- function(path, width, height, draw) {
  if (capabilities("cairo")) {
    cairo_pdf(path, width = width, height = height, pointsize = 10, onefile = TRUE)
  } else pdf(path, width = width, height = height, pointsize = 10, useDingbats = FALSE)
  on.exit(dev.off())
  force(draw)
}

small_delta_figures <- function(
    input = "output/slider_small_delta/previous_full/summary/replicates.rds",
    output = "output/figure_manuscript/small_delta",
    code_dir = if (file.exists("script/simulation_slider_small_delta/summaries.R"))
      "script/simulation_slider_small_delta" else "small_delta_rcc") {
  if (dir.exists(input)) input <- file.path(input, "replicates.rds")
  if (!file.exists(input)) stop("Supply the full simulation's summary/replicates.rds file.")
  raw <- readRDS(input)
  if (!setequal(raw$performance$rep_id, 1:400))
    stop("Expected the full 400-replicate simulation. Check the input file.")
  tab <- small_delta_tables(raw, code_dir)
  small_delta_check(tab, dirname(input))
  dir.create(output, showWarnings = FALSE, recursive = TRUE)
  panels <- small_delta_panels(tab)
  p <- tab$performance
  write.csv(p, file.path(output, "performance_by_k.csv"), row.names = FALSE)
  write.csv(tab$detection, file.path(output, "detection_by_k.csv"), row.names = FALSE)
  small_delta_pdf(file.path(output,"small_delta_overview.pdf"), 13, 9.5,
                  small_delta_grid_page(panels, tab$strata))
  small_delta_pdf(file.path(output,"small_delta_by_k.pdf"), 10.2, 7.7, {
    for (count in tab$strata) {
      n <- p$datasets[p$K == count & p$method == "slider" & p$purity_gt == .5 &
                        p$metric == "power" & p$scenario == "All"]
      small_delta_page(panels, count, n)
    }
  })
  message("Saved figures and tables in ", normalizePath(output))
  invisible(tab)
}

if (sys.nframe() == 0L) do.call(small_delta_figures, as.list(commandArgs(TRUE)))
