#!/usr/bin/env Rscript
# Compare the two separate CS matchings in an existing GTEx enrichment report.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript --vanilla slider_dnase.R REPORT NEW_DIRECTORY")
report <- normalizePath(args[1], mustWork = TRUE)
dest <- args[2]
driver <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
helpers <- "script/analysis_slider_npmle_unimod/enrichment_report/figures.R"
source(helpers)
inputs <- file.path(report, "tables", c("pooled_effects.csv", "settings.csv"))
run <- readLines(file.path(report, "provenance.txt"), n = 1L)
if (any(grepl("Synthetic example", readLines(file.path(report, "index.html"), warn = FALSE),
              fixed = TRUE))) stop("Use a report from a verified GTEx run")
draws <- read.csv(inputs[2])$bootstrap
pool <- read.csv(inputs[1], stringsAsFactors = FALSE)
scopes <- c("all_reported", "purity_gt_0.5")
rows <- c(slider_vs_additive_comparable = "Slider minus SuSiE 1.0",
          shared_background = "Shared Slider sets",
          additional_background = "Additional Slider sets",
          additional_vs_shared = "Additional minus shared",
          paired_shared = "All matched pairs",
          paired_same_lead = "Same lead SNP",
          paired_changed_lead = "Different lead SNP",
          changed_minus_same = "Different minus same lead")
dnase <- subset(pool, method == "npmle" & annotation == "dnase_cluster_pooled" &
                tissue == "All tissues" & question %in% names(rows) & scope %in% scopes)
stopifnot(nrow(dnase) == 2L * length(rows), !anyDuplicated(dnase[c("scope","question")]),
          all(dnase$unit == "percentage points"), all(dnase$n_left > 0),
          all(is.finite(as.matrix(dnase[c("display_estimate","display_low","display_high")]))))

# The first comparison includes different CS populations. The matched panel uses
# full posterior weights. Lead strata exclude ties, so they need not sum to all pairs.
series <- lapply(scopes, function(s) {
  z <- dnase[dnase$scope == s, ]
  z <- z[match(names(rows), z$question), ]
  stopifnot(z$n_left[2] == z$n_left[5], z$n_left[3] == z$n_left[4],
            z$n_right[4] == z$n_left[2], sum(z$n_left[6:7]) <= z$n_left[5],
            z$n_left[8] == z$n_left[7], z$n_right[8] == z$n_left[6],
            abs(z$estimate[4] - (z$estimate[3] - z$estimate[2])) < 1e-9,
            abs(z$estimate[8] - (z$estimate[7] - z$estimate[6])) < 1e-9)
  z
})

draw_dnase <- function() {
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "sans", bg = "white")
  plot.new()
  plot.window(c(0, 1260), c(920, 0))
  cols <- c(teal, "#994516")
  centers <- c(797, 1080)
  er_box(0, 0, 1260, 7, teal)
  er_txt(44, 39, "GTEx    /    ALL TISSUES", 15, teal, TRUE)
  er_txt(1216, 39, "Slider NPMLE   vs   SuSiE 1.0", 16, muted, TRUE, 1)
  er_txt(42, 84, "DNase enrichment in GTEx credible sets", 34, ink, TRUE)
  er_txt(44, 125, "The purity analysis rematches sets after filtering both models. Additional sets are unmatched Slider sets in regions with more Slider sets.", 17, muted, maxw=1172)
  er_box(44, 151, 1216, 194, "#EAF1F4")
  er_txt(58, 173, "Comparison", 16, ink, TRUE)
  er_txt(467, 173, "Estimate (percentage points)", 16, ink, TRUE, .5)
  for (j in 1:2) {
    points(centers[j]-103, 173, col = cols[j], pch = c(16,15)[j], cex = 1.04)
    er_txt(centers[j]+6, 173, c("All reported sets", "Purity > 0.5")[j], 17, cols[j], TRUE, .5)
  }
  for (k in 1:2) {
    top <- c(222, 530)[k]
    ids <- 1:4 + (k-1)*4
    heading <- c("A     Enrichment above the local SNP background",
                 "B     Change in posterior mass on DNase sites within matched pairs")[k]
    er_txt(46, top, heading, 20, ink, TRUE)
    er_txt(1214, top, c("Credible set counts", "Pair counts")[k], 14, muted, FALSE, 1)
    yy <- top + 48 + 55*(0:3)
    for (i in c(2,4)) er_box(44, yy[i]-27, 1216, yy[i]+27, "#F5F8FA")
    ticks <- er_ticks(unlist(lapply(series, function(z)
      c(z$display_low[ids], z$display_estimate[ids], z$display_high[ids]))), n = 5)
    xx <- function(u) er_map(u, ticks, 315, 619)
    er_line(xx(ticks), top+21, xx(ticks), top+250)
    er_line(xx(0), top+21, xx(0), top+250, "#768C9C", 1.4)
    er_txt(xx(ticks), top+266, er_axis(ticks), 14, muted, align = .5)
    for (i in 1:4) {
      er_txt(58, yy[i], rows[ids[i]], 17, ink, i == 4, maxw = 243)
      for (j in 1:2) {
        z <- series[[j]][ids[i], ]
        y <- yy[i] + c(-7,7)[j]
        er_line(xx(z$display_low), y, xx(z$display_high), y, cols[j], 2.3)
        points(xx(z$display_estimate), y, pch = c(16,15)[j], col = cols[j], cex = .9)
        lab <- paste0(er_num(z$display_estimate), "   [", er_num(z$display_low),
                      ", ", er_num(z$display_high), "]")
        counts <- er_n(z$n_left)
        if (ids[i] %in% c(1,4,8)) counts <- paste(counts, "/", er_n(z$n_right))
        er_txt(centers[j], yy[i]-9, lab, 16, cols[j], TRUE, .5, maxw = 261)
        er_txt(centers[j], yy[i]+12, counts, 14, muted, align = .5)
      }
    }
  }
  er_line(44, 812, 1216, 812)
  er_txt(44, 836, "A   Enrichment is posterior mass on DNase sites minus the fraction of local SNPs in those sites. Counts follow the order of subtraction.", 15, muted, maxw=1172)
  er_txt(44, 864, "B   Shifts use all SNPs in each pair, Slider minus SuSiE 1.0. Lead groups exclude ties. DNase clusters pool cell types.", 15, muted)
  er_txt(44, 892, paste0("Pointwise 95% intervals use ", er_n(draws),
         " genomic locus bootstrap samples. Purity is the minimum absolute within-set correlation."), 15, muted, maxw=1172)
}

if (file.exists(dest) || !dir.create(dest, recursive = TRUE)) stop("Provide an unused destination")
pdf(file.path(dest, "slider_dnase.pdf"), width = 12.6, height = 9.2, useDingbats = FALSE)
draw_dnase()
invisible(dev.off())
png(file.path(dest, "slider_dnase.png"), width = 12.6, height = 9.2, units = "in", res = 200, type = "cairo")
draw_dnase()
invisible(dev.off())
write.csv(do.call(rbind, series), file.path(dest, "estimates.csv"), row.names = FALSE)
stopifnot(file.copy(driver, dest))
files <- c(inputs, helpers, driver)
writeLines(c(run, paste("Created UTC", format(Sys.time(), tz="UTC")), R.version.string,
             "Input and script MD5", paste(basename(files), tools::md5sum(files))),
           file.path(dest, "provenance.txt"))
