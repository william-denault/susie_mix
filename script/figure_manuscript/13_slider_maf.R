# MAF figures for script/analysis/slider_lead_maf.R and script/sim/slider_maf_summary.R.
# Only base graphics. The two prior estimates for a given arm can overlap.
maf_ink <- "#183549"
maf_axis <- "#476071"
maf_teal <- "#007975"
maf_orange <- "#C14E18"
maf_blue <- "#385795"
maf_ticks <- c(.1,.2,.3,.4,.5)
maf_print <- function(v) sprintf("%d%%",round(100*v))

maf_save <- function(prefix, draw) {
  for (ext in c("png","pdf")) {
    file <- paste0(prefix, ".", ext)
    if (ext == "png") {
      png(file, width = 10.7, height = 7.65, units = "in", res = 165, bg = "white")
    } else if (capabilities("cairo")) {
      cairo_pdf(file, width = 10.7, height = 7.65, bg = "white")
    } else pdf(file, width = 10.7, height = 7.65, useDingbats = FALSE)
    tryCatch({
      par(mfrow = c(2,2), oma = c(3,1.2,5.4,1.2), mar = c(3.7,4.1,2.5,1.3),
          mgp = c(2.15,.55,0), col = maf_ink, fg = maf_ink, col.axis = maf_axis,
          col.lab = maf_ink, col.main = maf_ink, tcl = -.2, family = "sans",
          cex = .90, cex.axis = .90, cex.lab = .97)
      draw()
    }, finally = dev.off())
  }
}

maf_frame <- function(title, y, ylab, x = c(.01,.51), xt = maf_ticks,
                      xl = maf_print(xt), xlab = "Lead SNP MAF", percent = FALSE) {
  plot.new()
  plot.window(x, extendrange(y, f = .035), xaxs = "i", yaxs = "i")
  abline(h = y, col = "#E0E8EC", lwd = 1)
  axis(1, xt, labels = xl, col = "#AFC1CC")
  axis(2, y, labels = if (percent) paste0(round(y),"%") else format(y,trim=TRUE),
       las = 1, col = NA, col.ticks = NA)
  title(xlab = xlab, ylab = ylab)
  mtext(title, 3, .80, adj = 0, font = 2, cex = 1.03, col = maf_ink)
}
maf_heading <- function(title, subtitle, note) {
  mtext(title, 3, 3.4, adj = .02, outer = TRUE, font = 2, cex = 1.37, col = maf_ink)
  mtext(subtitle, 3, 1.73, adj = .02, outer = TRUE, cex = .94, col = maf_axis)
  mtext(note, 1, 1.06, adj = .02, outer = TRUE, cex = .84, col = maf_axis)
}

plot_lead_maf <- function(data, bins, cutoffs, out) {
  for (cut in cutoffs) {
    label <- sprintf("%.2f", cut)
    fields <- c("prior","maf","sex_specific","lead_delta_mean","beta","bin")
    z <- do.call(rbind, lapply(data, function(d) d[!d$lead_delta_forced & d$lead_lfsr < cut, fields]))
    if (!nrow(z)) next
    keys <- unique(bins$prior)
    prior_label <- c(npmle = "NPMLE", unimodal = "Unimodal")
    ink <- c(Other22 = maf_teal, Sex5 = maf_orange)
    bin_labels <- c("0-20%", "20-30%", "30-40%", "40-50%")
    b <- bins[bins$cutoff == cut & bins$group %in% names(ink), ]
    scatter <- function(d, title, xvar = "maf", yvar = "lead_delta_mean") {
      k <- d$sex_specific
      if (xvar == "maf") {
        maf_frame(title, seq(-1,1,.5), expression("Posterior mean " * delta), x = c(0,.51))
      } else {
        ymax <- max(abs(z$beta[is.finite(z$beta)]))
        maf_frame(title, pretty(c(-ymax, ymax), 5), expression("Conditional effect " * beta),
                  x = c(-1.04,1.04), xt = seq(-1,1,.5), xl = seq(-1,1,.5),
                  xlab = expression("Posterior mean " * delta))
        abline(v = 0, col = "#8EA5B2", lty = 2)
      }
      abline(h = 0, col = "#8EA5B2", lty = 2)
      points(d[[xvar]][!k], d[[yvar]][!k], pch = 16, cex = .65,
             col = adjustcolor(maf_teal,.32))
      points(d[[xvar]][k], d[[yvar]][k], pch = 17, cex = .77,
             col = adjustcolor(maf_orange,.80))
    }
    trends <- function(field, title, ylabel, yt, percent) {
      maf_frame(title, yt, ylabel, x = c(.7,4.3), xt = 1:4, xl = bin_labels, percent = percent)
      if (field == "pct_negative") abline(h = 50, lty = 3, col = "#92A3B0")
      for (p in keys) for (group in names(ink)) {
        v <- b[b$group == group & b$prior == p, ]
        if (!nrow(v)) next
        at <- match(v$bin,bin_labels)
        lines(at, v[[field]], lty = if (p == "npmle") 1 else 2, lwd = 1.85,
              col = ink[group], type = "o", pch = if (group == "Other22") 16 else 17, cex = .93)
      }
    }
    info <- paste0("SNP-level slider lfsr < ", label,
      "     |     Teal circles, 22 other tissues     |     Orange triangles, 5 sex-specific tissues")
    basis <- if (data[[1]]$maf_basis[1] == "cohort") "Lead SNP MAF uses all 866 donors." else
      "Lead SNP MAF uses the donors in each fit."
    note <- paste(basis,"Sex-specific tissues include ovary, prostate, testis, uterus and vagina.")
    legend <- if (length(keys) == 2L) "Solid lines show NPMLE and dashed lines show the unimodal prior." else
      paste(prior_label[keys], "prior. Each bin includes its upper endpoint.")
    maf_save(file.path(out, paste0("gtex_maf_", label)), function() {
      if (length(keys) == 2L) {
        for (p in keys) {
          d <- z[z$prior == p, ]
          scatter(d, sprintf("%s     %s prior, %s leads", if (p=="npmle") "a" else "b",
                             prior_label[p], format(nrow(d), big.mark = ",")))
        }
      } else {
        scatter(z[!z$sex_specific, ], "a     Other tissues")
        scatter(z[z$sex_specific, ], "b     Sex-specific tissues")
      }
      trends("pct_negative","c     Direction among detected leads",
             expression("Fraction with " * delta < 0), seq(0,100,20), TRUE)
      trends("median_abs_delta","d     Magnitude among detected leads",
             expression("Median " * abs(delta)), seq(0,1,.2), FALSE)
      maf_heading("GTEx   /   Slider estimates by minor allele frequency", info, paste(basis,legend))
    })
    for (p in keys) {
      u <- z[z$prior == p & is.finite(z$beta), ]
      if (nrow(u)) maf_save(file.path(out, paste0("beta_delta_",p,"_",label)), function() {
        for (i in 1:4) {
          h <- u[u$bin == bin_labels[i], ]
          scatter(h, sprintf("%s     MAF %s, %d leads", letters[i],bin_labels[i],nrow(h)),
                  "lead_delta_mean","beta")
        }
        maf_heading(paste0(prior_label[p],"   /   Allelic effects and slider estimates"), info, note)
      })
    }
    if (any(b$source == "full")) {
      maf_save(file.path(out, paste0("lead_rates_",label)), function() {
        trends("pct_estimable","a     Leads with estimable slider", "Fraction of all leads", seq(0,100,20), TRUE)
        trends("pct_called_estimable","b     Detection among estimable leads", "Fraction called",
               pretty(c(0,b$pct_called_estimable),5), TRUE)
        trends("rho_all_estimable","c     Signed association within each bin",
               expression("Spearman " * rho * " for MAF and " * delta),seq(-1,1,.5),FALSE)
        if (any(is.finite(b$pct_same)))
          trends("pct_same","d     Sign agreement among calls",
                 expression("Fraction with " * beta * delta > 0),seq(0,100,20),TRUE)
        else trends("pct_negative","d     Direction among calls",
                    expression("Fraction with " * delta < 0),seq(0,100,20),TRUE)
        maf_heading("GTEx   /   Eligibility and detection by minor allele frequency", info, paste(basis,legend))
      })
    }
  }
}

plot_maf_sim <- function(ans, cutoffs, out) {
  e <- ans$eligibility_by_maf
  for (cut in cutoffs) {
    r <- ans$rates[ans$rates$truth_group=="nonadditive" & ans$rates$cutoff==cut, ]
    label <- sprintf("%.2f",cut)
    draw <- function(field, title, ylabel, yt) {
      maf_frame(title, yt, ylabel, x = c(.04,.51), xt = c(.05,maf_ticks),
                xlab = "Simulated MAF", percent = TRUE)
      if (field %in% c("pct_same","pct_negative")) abline(h = 50, lty = 3, col = "#849DA9")
      for (arm in c("raw","gtex")) for (p in c("npmle","unimodal")) {
        u <- r[r$arm == arm & r$prior == p, ]
        lines(u$maf, u[[field]], type = "o", lty = if (p=="npmle") 1 else 2,
              lwd = if (p=="npmle") 2 else 1.4, pch = if (p=="npmle") 16 else 1,
              cex = if (p=="npmle") .75 else 1.12,
              col = if (arm=="gtex") maf_teal else maf_blue)
      }
    }
    maf_save(file.path(out,paste0("simulation_maf_",label)), function() {
      maf_frame("a     Eligibility for estimating the slider", seq(0,100,20), "Eligible draws",
                x = c(.04,.51), xt = c(.05,maf_ticks), xlab = "Simulated MAF", percent = TRUE)
      lines(e$maf, e$pct_eligible, type = "o", col = maf_ink, pch = 16, lwd = 2)
      draw("pct_eligible","b     Detection among eligible effects", "Fraction called",
           seq(0, max(50,ceiling(max(r$pct_eligible,na.rm=TRUE)/10)*10), 10))
      draw("pct_negative","c     Direction among detected effects",expression("Fraction with " * hat(delta) < 0),
           seq(0,70,10))
      draw("pct_same","d     Sign agreement among detected effects",expression("Fraction with " * hat(beta) * hat(delta) > 0),
           seq(0,100,20))
      maf_heading("Single-SNP simulations   /   Equal numbers of all four sign pairs",
          paste0("450 donors     |     Slider lfsr < ",label,
                 "     |     Blue, unranked     |     Teal, rank-normalized     |     Filled, NPMLE     |     Open, unimodal"),
          paste0(unique(e$draws)," genotype draws per MAF. Each eligible draw has 60 non-additive effects. Dotted lines mark the 50% share in the simulated grid."))
    })
  }
}
