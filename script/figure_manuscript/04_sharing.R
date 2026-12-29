#!/usr/bin/env Rscript
# Run from the susie_mix root:
#   Rscript script/figure_manuscript/04_sharing.R [output-directory]
# Or source this file and call plot_sharing_panel() after preparing the tables.
#
# The input was produced by script/analysis_slider_npmle_unimod/multitissue_examples.R.
# It includes gene-SNPs in high-purity sets in at least two tissues. For a SNP
# in multiple sets, the export selects the component with greatest alpha.
# Require the highest-alpha SNP of that component in BOTH tissues. The full SNP
# string retains its allele coding. Exclude forced-zero posteriors. A repeated
# lead is a gene-SNP pair, not necessarily a distinct locus or a causal SNP.

sharing_dir <- "output/figure_manuscript/sharing"
sharing_input <- "slider_fit_npmle_unimod/summaries"
sharing_methods <- c("npmle", "unimodal")
sharing_pairs <- list(c("Blood Vessel", "Nerve"), c("Brain", "Nerve"))

read_shared_leads <- function(method, root = sharing_input) {
  input <- file.path(root, method, "vs_susie1.0", "plot", "multi_tissue_slider")
  stopifnot(nrow(read.csv(file.path(input, "extraction_errors.csv"))) == 0L)
  cols <- c("method", "gene", "tissue", "snp", "purity", "lead",
            "pip", "alpha", "delta_mean", "lfsr", "direction", "status")
  path <- file.path(input, "high_purity_members.csv")
  if (requireNamespace("data.table", quietly = TRUE)) {
    x <- as.data.frame(data.table::fread(path, select = cols, nThread = 2L))
  } else {
    x <- read.csv(path, stringsAsFactors = FALSE)[cols]
  }
  stopifnot(all(x$method == method), !anyNA(x$lead), !anyNA(x$purity))
  x <- subset(x, lead & purity > 0.5)
  x$key <- paste(x$gene, x$snp, sep = "\r")  # internal only
  stopifnot(nrow(x) > 0, !anyDuplicated(x[c("key", "tissue")]), !anyNA(x$pip))
  x <- x[duplicated(x$key) | duplicated(x$key, fromLast = TRUE), ]
  stopifnot(all(x$status %in% c("ok", "forced_delta_zero", "zero_mass")),
            all(is.finite(x$delta_mean[x$status == "ok"])),
            all(is.finite(x$lfsr[x$status == "ok"])))
  x
}

# Conditional posterior means of delta use no lfsr filter for correlations.
# A shared lead contributes one observation to each eligible tissue pair.
match_shared_leads <- function(by_tissue, tissues) {
  a <- by_tissue[[tissues[1]]]
  b <- by_tissue[[tissues[2]]]
  idx <- match(a$key, b$key)
  i <- which(!is.na(idx))
  j <- idx[i]
  data.frame(gene = a$gene[i], snp = a$snp[i],
             tissue_x = a$tissue[i], tissue_y = b$tissue[j],
             x = a$delta_mean[i], y = b$delta_mean[j],
             lfsr_x = a$lfsr[i], lfsr_y = b$lfsr[j],
             pip_x = a$pip[i], pip_y = b$pip[j])
}

pair_correlations <- function(by_tissue, tissues) {
  d <- match_shared_leads(by_tissue, tissues)
  ok <- nrow(d) >= 3L && sd(d$x) > 0 && sd(d$y) > 0
  data.frame(tissue_x = tissues[1], tissue_y = tissues[2],
             n = nrow(d), genes = length(unique(d$gene)),
             r = if (ok) cor(d$x, d$y) else NA_real_,
             rho = if (ok) cor(d$x, d$y, method = "spearman") else NA_real_,
             significant_both = sum(d$lfsr_x < 0.05 & d$lfsr_y < 0.05))
}

# The recurrence analysis uses SNP-level lfsr, not the CS-level statistic.
# Direction follows the greater posterior mass on either side of zero.
recurrent_leads <- function(x, cutoff) {
  h <- x[x$lfsr < cutoff, ]
  groups <- split(h, h$key)
  groups <- groups[vapply(groups, nrow, integer(1)) >= 2L]
  do.call(rbind, unname(lapply(groups, function(d) {
    data.frame(gene = d$gene[1], snp = d$snp[1], n_sig = nrow(d),
               n_pip50 = sum(d$pip >= 0.5),
               min_pip = min(d$pip), max_lfsr = max(d$lfsr),
               positive = sum(d$direction == "positive"),
               negative = sum(d$direction == "negative"),
               tissues = paste(sort(d$tissue), collapse = ", "))
  })))
}

# The primary analysis includes all saved fits. The paired analysis uses
# the subset with a comparable additive fit.
sharing_tables <- function(root = sharing_input, out = sharing_dir) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  flow <- pairs <- summaries <- recurrence <- counts <- scatter <- by_k <- list()
  for (method in sharing_methods) {
    leads <- read_shared_leads(method, root)
    a <- subset(leads, status == "ok")
    tissues <- sort(unique(a$tissue))
    if (method == "npmle") write_sign_rows(a, tissues, out)
    tissue_pairs <- combn(tissues, 2, simplify = FALSE)
    controls <- list(all = rep(TRUE, nrow(a)))
    # Sensitivity to the narrower sample of fits available for comparison
    # with SuSiE 1.0. This file lists all leads, even those missing a TSS.
    ref <- file.path(root, method, "vs_susie1.0", "agreement_all_cs_tss_leads.csv")
    if (file.exists(ref)) {
      paired <- subset(read.csv(ref), model == "slider" & purity > 0.5)
      key <- paste(paired$gene, paired$lead_snp, sep = "\r")
      keep <- duplicated(key) | duplicated(key, fromLast = TRUE)
      paired_key <- paste(key[keep], paired$tissue[keep], sep = "\r")
      stopifnot(all(paired_key %in% paste(leads$key, leads$tissue, sep = "\r")))
      controls$paired <- paste(a$key, a$tissue, sep = "\r") %in% paired_key
    }
    flow[[method]] <- data.frame(
      method, repeated_gene_snp = length(unique(leads$key)), lead_tissue_rows = nrow(leads),
      forced_zero = sum(leads$status == "forced_delta_zero"),
      zero_mass = sum(leads$status == "zero_mass"),
      evaluable_gene_snp = sum(table(a$key) >= 2))
    for (rule in names(controls)) {
      label <- paste(method, rule)
      x <- a[controls[[rule]], ]
      by_tissue <- split(x, factor(x$tissue, levels = tissues))
      p <- do.call(rbind, lapply(tissue_pairs, pair_correlations, by_tissue = by_tissue))
      pairs[[label]] <- data.frame(method, rule, p)
      r <- p$r[is.finite(p$r)]
      summaries[[label]] <- data.frame(
        method, rule, total_pairs = nrow(p), estimable = length(r), positive = sum(r > 0),
        n_min = min(p$n), n_median = median(p$n), n_max = max(p$n),
        r_min = min(r), r_q25 = unname(quantile(r, .25)), r_median = median(r),
        r_q75 = unname(quantile(r, .75)), r_max = max(r),
        rho_median = median(p$rho, na.rm = TRUE),
        n_pairs_ge50 = sum(p$n >= 50), r_median_ge50 = median(p$r[p$n >= 50], na.rm = TRUE))
      s <- do.call(rbind, lapply(sharing_pairs, match_shared_leads, by_tissue = by_tissue))
      scatter[[label]] <- data.frame(method, rule, s)

      eligible <- x[duplicated(x$key) | duplicated(x$key, fromLast = TRUE), ]
      n_tissues <- table(eligible$key)
      total <- length(n_tissues)
      # For each k, keep the population of shared leads fixed. Export how many
      # could be evaluated in k tissues as a separate measure of coverage.
      k <- 2:length(tissues)
      coverage <- vapply(k, function(i) sum(n_tissues >= i), integer(1))
      for (cutoff in c(.01, .05, .10)) {
        hits <- recurrent_leads(x, cutoff)
        hits <- hits[order(-hits$n_sig, -hits$n_pip50, hits$gene, hits$snp), ]
        if (rule == "all" && cutoff == .05) {
          f <- file.path(root, method, "vs_susie1.0", "plot", "multi_tissue_slider",
                         "ranked_candidates.csv")
          check <- subset(read.csv(f), n_lead >= 2L)
          stopifnot(nrow(hits) == nrow(check),
                    sum(hits$n_pip50 >= 2) == sum(check$n_high_pip_lead >= 2))
        }
        name <- paste(label, cutoff)
        recurrence[[name]] <- data.frame(method, rule, cutoff, hits)
        n_called <- vapply(k, function(i) sum(hits$n_sig >= i), integer(1))
        stopifnot(coverage[1] == total, n_called[1] == nrow(hits),
                  all(n_called <= coverage), all(diff(n_called) <= 0))
        by_k[[name]] <- data.frame(method, rule, cutoff, k,
                                   eligible_ge2 = total, eligible_ge_k = coverage,
                                   called_ge_k = n_called, pct_of_eligible = 100*n_called/total)
        counts[[name]] <- data.frame(
          method, rule, cutoff, eligible = total, eligible_genes = length(unique(eligible$gene)),
          eligible_variants = length(unique(eligible$snp)), recurrent = nrow(hits),
          genes = length(unique(hits$gene)), variants = length(unique(hits$snp)),
          concordant = sum(hits$positive == hits$n_sig | hits$negative == hits$n_sig),
          pip50 = sum(hits$n_pip50 >= 2), five_plus = sum(hits$n_sig >= 5),
          ten_plus = sum(hits$n_sig >= 10), max_tissues = max(hits$n_sig))
      }
    }
  }
  tables <- list(eligibility = flow, correlations = pairs, correlation_summary = summaries,
                 scatter = scatter, recurrent_leads = recurrence, recurrence_summary = counts,
                 recurrence_by_tissue_count = by_k)
  for (f in names(tables)) {
    write.csv(do.call(rbind, tables[[f]]), file.path(out, paste0(f, ".csv")), row.names = FALSE)
  }
  # Compare recurrent *gene-SNPs*. Different priors may select different tissues.
  h <- do.call(rbind, recurrence)
  shared <- merge(subset(h, method == "npmle"), subset(h, method == "unimodal"),
                  by = c("rule", "cutoff", "gene", "snp"))
  shared$both_pip50 <- shared$n_pip50.x >= 2 & shared$n_pip50.y >= 2
  shared$same_sign <- (shared$positive.x == shared$n_sig.x & shared$positive.y == shared$n_sig.y) |
                      (shared$negative.x == shared$n_sig.x & shared$negative.y == shared$n_sig.y)
  shared$n_shared <- 1L
  agreement <- aggregate(cbind(n_shared, same_sign, both_pip50) ~ rule + cutoff, shared, sum)
  write.csv(agreement, file.path(out, "recurrence_overlap.csv"), row.names = FALSE)
  invisible(out)
}

# Figures --------------------------------------------------------------------
sharing_col <- c(npmle = "#046B75", unimodal = "#B44617", grey = "#4A6370",
                 ink = "#132C3D", rule = "#DBE5E9")

# The largest matched N under the primary prior determines the main pair.
# Change sharing_pairs above and rerun the script to export other comparisons.
plot_sharing_panel <- function(out = sharing_dir, method = "npmle",
                               tissues = sharing_pairs[[1]], rule = "all",
                               top_margin = 1.65, label_gene = "TMEM191B") {
  z <- read.csv(file.path(out, "scatter.csv"))
  d <- z[z$method == method & z$rule == rule & z$tissue_x == tissues[1] &
         z$tissue_y == tissues[2], ]
  stopifnot(nrow(d) >= 3)
  both <- d$lfsr_x < .05 & d$lfsr_y < .05
  colour <- sharing_col[method]
  grey <- sharing_col["grey"]
  ink <- sharing_col["ink"]
  op <- par(mar = c(3.1, 3.6, top_margin, 0.95), mgp = c(1.85, .44, 0),
            family = "sans", tcl = -.20, las = 1, col.axis = grey,
            cex = 1, cex.axis = .78, cex.lab = .87, col.lab = ink,
            xaxs = "i", yaxs = "i", xpd = FALSE)
  on.exit(par(op))
  # Keep a little room beyond the last estimate for point outlines.
  xt <- pretty(range(d$x, 0), n = 5)
  yt <- pretty(range(d$y, 0), n = 6)
  plot(NA, axes = FALSE, xlim = extendrange(xt, f = .03), ylim = extendrange(yt, f = .03),
       xlab = bquote(.(tissues[1]) ~ "posterior mean" ~ delta),
       ylab = bquote(.(tissues[2]) ~ "posterior mean" ~ delta))
  abline(h = 0, v = 0, col = "#B4C6CE", lwd = .8)
  abline(0, 1, col = grey, lwd = .8, lty = 2)
  axis(1, at = xt, col = grey, lwd = .7)
  axis(2, at = yt, col = grey, lwd = .7)
  points(d$x[!both], d$y[!both], pch = 16, col = adjustcolor("#566E82", .53), cex = .75)
  points(d$x[both], d$y[both], pch = 21, bg = colour, col = "white", lwd = .6, cex = 1.02)
  if (length(label_gene)) {
    k <- which(d$gene == label_gene & both)
    text(d$x[k], d$y[k], d$gene[k], pos = 2, offset = .43, font = 3, cex = .77, col = ink)
  }
  u <- par("usr")
  xx <- u[1] + .025 * diff(u[1:2])
  yy <- u[4] - .067 * diff(u[3:4])
  text(xx, yy, bquote(italic(r) == .(sprintf("%.2f", cor(d$x, d$y))) ~~~
                        italic(n) == .(nrow(d))), adj = c(0, .5), col = ink, cex = .87)
  yy <- yy - .09 * diff(u[3:4])
  points(xx + .014 * diff(u[1:2]), yy, pch = 16, cex = .95, col = colour)
  text(xx + .042 * diff(u[1:2]), yy, sprintf("Both lfsr < 0.05 (%d)", sum(both)),
       adj = c(0, .5), col = ink, cex = .74)
  invisible(d)
}

# Put the two priors on opposite sides of the diagonal with a common scale.
plot_sharing_matrix <- function(out = sharing_dir) {
  a <- subset(read.csv(file.path(out, "correlations.csv")), rule == "all")
  tissues <- sort(unique(c(a$tissue_x, a$tissue_y)))
  n <- length(tissues)
  i <- match(a$tissue_x, tissues)
  j <- match(a$tissue_y, tissues)
  x <- ifelse(a$method == "npmle", i, j)
  y <- ifelse(a$method == "npmle", j, i)
  op <- par(mar = c(6.65, 6.45, 3.30, 4.25), family = "sans", cex = 1,
            xaxs = "i", yaxs = "i", xpd = FALSE)
  on.exit(par(op))
  plot.new()
  plot.window(c(.5, n + .5), c(n + .5, .5))
  palette <- colorRampPalette(c("#FAF3DD", "#F4E6BE", "#B2DEDB", "#53B3AD",
                                "#13797D", "#164466", "#102645"), space = "Lab")(201)
  fill <- function(r) palette[1 + round(200 * r)]
  stopifnot(all(is.finite(a$r)), min(a$r) >= 0)
  rect(x - .48, y - .48, x + .48, y + .48, col = fill(a$r), border = NA)
  axis(1, seq_len(n), tissues, las = 2, tick = FALSE, line = -.55,
       cex.axis = .76, col.axis = sharing_col["ink"])
  axis(2, seq_len(n), tissues, las = 1, tick = FALSE, line = -.5,
       cex.axis = .76, col.axis = sharing_col["ink"])
  par(xpd = NA)
  key <- seq(0, 1, length.out = 201)
  x0 <- n + 1.45
  y0 <- 17.5 - 10 * key
  rect(x0, y0 + .027, x0 + .64, y0 - .027, col = palette, border = NA)
  text(x0 + .32, 6.4, expression(italic(r)), cex = .9, col = sharing_col["ink"])
  text(x0 + .95, 17.5 - 10 * (0:4 / 4), sprintf("%.2f", 0:4 / 4), adj = 0,
       cex = .76, col = sharing_col["grey"])
  mtext("NPMLE below the diagonal, unimodal above", 3, .42, adj = 0,
        col = sharing_col["grey"], cex = .86)
}

# Numerator: gene-SNP leads called in at least k tissues. The denominator
# includes all leads with an estimable slider in at least two tissues, even
# those with fewer than k evaluable tissues. Each pair counts once per prior.
plot_recurrence_panel <- function(out = sharing_dir, top_margin = 1.65) {
  a <- subset(read.csv(file.path(out, "recurrence_by_tissue_count.csv")),
              rule == "all" & cutoff == .05)
  k <- 2:max(a$k[a$called_ge_k > 0])
  a <- a[a$k %in% k, ]
  base <- a$eligible_ge2[match(sharing_methods, a$method)]
  ticks <- pretty(c(0, a$pct_of_eligible), n = 5)
  grey <- sharing_col["grey"]
  ink <- sharing_col["ink"]
  op <- par(mar = c(3.1, 3.6, top_margin, .95), mgp = c(1.85, .44, 0),
            family = "sans", tcl = -.20, las = 1, col.axis = grey,
            cex = 1, cex.axis = .78, cex.lab = .87, col.lab = ink, xpd = FALSE)
  on.exit(par(op))
  plot(NA, xlim = range(k), ylim = range(ticks), axes = FALSE,
       xlab = bquote("Tissues with SNP lfsr < 0.05 (at least " * italic(k) * ")"),
       ylab = "Eligible gene-SNP pairs (%)")
  abline(h = ticks, col = sharing_col["rule"], lwd = .7)
  axis(1, at = c(2, seq(5, max(k), 5)), col = grey, lwd = .7)
  axis(2, at = ticks, col = grey, lwd = .7)
  for (m in sharing_methods) {
    d <- a[a$method == m, ]
    lines(d$k, d$pct_of_eligible, col = sharing_col[m], type = "o", lwd = 1.3,
          lty = if (m == "npmle") 1 else 2, pch = if (m == "npmle") 16 else 2, cex = .73)
  }
  labels <- paste0(c("NPMLE", "Unimodal"), " (n = ", format(base, big.mark = ","), ")")
  legend("topright", labels, title = "Estimable in at least 2 tissues",
         col = sharing_col[sharing_methods], lty = 1:2, pch = c(16, 2), bg = "white", box.col = NA,
         cex = .80, text.col = ink, title.col = ink)
}

# Plot the signs for every NPMLE gene-SNP pair called as a lead in at
# least ten tissues. Select on call count only, before counting signs.
write_sign_rows <- function(x, tissues, out, min_calls = 10L) {
  calls <- x$lfsr < .05
  eligible <- table(x$key[calls])
  keys <- names(eligible)[eligible >= min_calls]
  keys <- keys[order(-as.integer(eligible[keys]), keys)]
  z <- x[x$key %in% keys, ]
  z$row <- match(z$key, keys)
  z$col <- match(z$tissue, tissues)
  z$called <- z$lfsr < .05
  z <- z[order(z$row, z$col), ]
  stopifnot(length(keys) > 0, !anyNA(z$col),
            !anyDuplicated(z[c("row","col")]),
            all(z$direction[z$called] ==
                  ifelse(z$delta_mean[z$called] > 0, "positive", "negative")))
  z <- z[c("row", "col", "gene", "snp", "tissue", "pip", "delta_mean",
           "lfsr", "direction", "called")]
  write.csv(z, file.path(out, "shared_lead_signs.csv"), row.names = FALSE)
}

# Figure 2g. Each row holds the same gene and allele-oriented lead SNP.
# A dot indicates an estimable lead above the lfsr cutoff. Empty cells have
# no estimable lead. Include tissue labels here since panel g stands alone.
plot_shared_signs <- function(out = sharing_dir) {
  d <- read.csv(file.path(out, "shared_lead_signs.csv"), stringsAsFactors = FALSE)
  a <- read.csv(file.path(out, "correlations.csv"), stringsAsFactors = FALSE)
  tissues <- sort(unique(c(a$tissue_x, a$tissue_y)))
  r <- d[!duplicated(d$row), ]
  n <- nrow(r)
  m <- length(tissues)
  stopifnot(all(d$tissue == tissues[d$col]), all(r$row == seq_len(n)))
  op <- par(mar = c(6.1, 6.65, 2.3, 3.1), family = "sans", cex = 1,
            xaxs = "i", yaxs = "i", xpd = FALSE)
  on.exit(par(op))
  plot.new()
  plot.window(c(.5, m + .5), c(n + .5, .5))
  bg <- expand.grid(x = seq_len(m), y = seq_len(n))
  rect(bg$x - .48, bg$y - .46, bg$x + .48, bg$y + .46,
       col = "#F0F4F6", border = NA)
  plus <- "#006D71"
  minus <- "#B54B13"
  muted <- "#94A8B6"
  points(d$col[!d$called], d$row[!d$called], pch = 16, col = muted, cex = .48)
  h <- d[d$called, ]
  text(h$col, h$row, ifelse(h$direction == "positive", "+", "\u2212"),
       font = 2, cex = 1.05, col = ifelse(h$direction == "positive", plus, minus))
  axis(1, seq_len(m), labels = tissues, las = 2, tick = FALSE, line = -.53,
       col.axis = sharing_col["ink"], cex.axis = .77)
  axis(2, seq_len(n), labels = r$gene, las = 1, tick = FALSE, line = -.55,
       col.axis = sharing_col["ink"], cex.axis = .78, font.axis = 3)
  par(xpd = NA)
  text(m + 1.5, seq_len(n), tabulate(h$row, nbins = n), cex = .76,
       col = sharing_col["grey"])
  text(m + 1.5, -.14, "Calls", cex = .73, col = sharing_col["grey"])
  legend(m-.4, grconvertY(.952,from="nfc"), yjust=.5, horiz=TRUE, bty="n",
         pch = c(3, 45, 16), pt.cex = c(.86, 1.12, .58), pt.lwd = 1.3,
         legend = c("Positive", "Negative", "lfsr \u2265 0.05"), cex = .77,
         col = c(plus, minus, muted), text.col = sharing_col["ink"],
         x.intersp = .87, xjust = 1)
}

plot_sharing_supplement <- function(out = sharing_dir) {
  layout(rbind(c(1, 1), c(2, 3)), heights = c(5.85, 2.8))
  heading <- function(label, title) {
    op <- par(xpd = NA, cex = 1)
    on.exit(par(op))
    x <- grconvertX(c(.07, .29) / par("fin")[1], from = "nfc")
    y <- grconvertY(1 - .12 / par("fin")[2], from = "nfc")
    text(x[1], y, label, adj = c(0, .5), cex = 1.14, font = 2, col = sharing_col["ink"])
    text(x[2], y, title, adj = c(0, .5), cex = .97, font = 2, col = sharing_col["ink"])
  }
  plot_sharing_matrix(out)
  heading("a", "Correlation of posterior means across tissue pairs")
  plot_sharing_panel(out, tissues = sharing_pairs[[2]], label_gene = NULL)
  heading("b", "Shared leads in brain and nerve")
  plot_recurrence_panel(out)
  heading("c", "Shared leads with calls in multiple tissues")
}

render_sharing <- function(out = sharing_dir) {
  draw <- function(name, width, height, plot_fun) {
    cairo_pdf(file.path(out, paste0(name, ".pdf")), width, height, pointsize = 9)
    tryCatch(plot_fun(out), finally = dev.off())
    png(file.path(out, paste0(name, ".png")), width = width, height = height,
        units = "in", res = 200, pointsize = 9, type = "cairo")
    tryCatch(plot_fun(out), finally = dev.off())
    invisible(NULL)
  }
  draw("sharing_main", 3.4, 2.8, plot_sharing_panel)
  draw("sharing", 7.15, 8.65, plot_sharing_supplement)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(args) <= 1L)
  out <- if (length(args)) args[1L] else sharing_dir
  sharing_tables(out = out)
  render_sharing(out)
}
