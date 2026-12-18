#!/usr/bin/env Rscript
# From susie_mix run Rscript --vanilla script/figure_manuscript/02_agreement.R
# A full rerun on RCC uses summaries/<prior>/delta_summary.rds when present.
# For a composite figure, source this script, then call plot_agreement_counts(),
# plot_agreement_jaccard() or plot_agreement_enrichment() on an open device.

agreement_root <- "slider_fit_npmle_unimod/summaries"
agreement_out <- "output/figure_manuscript/agreement"
agreement_methods <- c(npmle = "NPMLE", unimodal = "Unimodal")
agreement_ink <- "#132C3D"
agreement_rule <- "#DBE5E9"
agreement_cols <- c(npmle = "#046B75", unimodal = "#B44617")
agreement_palette <- c("#F3F6F8", "#B2DEDB", "#53B3AD", "#13797D", "#164466", "#102645")

# The agreement scan matches all sets. Repeat the same optimization after
# filtering purity, as a discarded set may have taken a match. This calls
# the original assignment solver and uses its tie-breaking order.
agreement_match <- function(p, a, b) {
  source("slider_fit_npmle_unimod/runtime/agreement_functions.R", local = TRUE)
  stopifnot(nrow(p) == sum(a * b), all(p$jaccard == p$n_intersection / p$n_union))
  keep <- p$n_intersection > 0
  multiple <- which(a[p$region] * b[p$region] > 1L)
  for (i in split(multiple, p$region[multiple])) {
    r <- p$region[i[1]]
    compact <- function(x) match(x, sort(unique(x)))
    ij <- cbind(compact(p$add_index[i]), compact(p$slider_index[i]))
    w <- matrix(0, a[r], b[r])
    stopifnot(nrow(ij) == length(w), !anyDuplicated(ij, MARGIN = 1L))
    # One more positive-overlap pair outweighs any gain in total Jaccard.
    w[ij] <- keep[i] * (min(dim(w)) + 1 + p$jaccard[i])
    selected <- matrix(FALSE, a[r], b[r])
    selected[sem_maximum_assignment(w)] <- TRUE
    keep[i] <- selected[ij]
  }
  p[keep, ]
}

agreement_id <- function(d) paste(d$gene, d$tissue, d$cs, sep = "\r")

# Local member exports contain only a subset of the variants. Bound the
# CS-level lfsr using the probability of each variant's more probable sign.
# Unknown sign mass and missing SNPs may increase that probability, but
# cannot lower it. No missing score is set to zero or treated as negative.
agreement_bounds <- function(s, path) {
  vars <- c("gene", "tissue", "cs", "alpha", "lfsr", "direction", "status")
  cols <- names(read.csv(path, nrows = 0))
  types <- ifelse(cols %in% vars, "character", "NULL")
  types[cols %in% c("alpha", "lfsr")] <- "numeric"
  d <- read.csv(path, colClasses = types)
  i <- match(agreement_id(d), agreement_id(s))
  d <- d[!is.na(i), ]
  i <- i[!is.na(i)]
  stopifnot(all(d$status %in% c("ok", "forced_delta_zero", "zero_mass")),
            all(tabulate(i, nrow(s)) <= s$n_snps), all(d$alpha >= 0))
  forced <- d$status != "ok"
  d$lfsr[forced] <- 1
  d$direction[forced] <- "tied"
  stopifnot(all(d$direction %in% c("positive", "negative", "tied")),
            all(d$lfsr >= 0 & d$lfsr <= 1 + 1e-9))

  # For each SNP, the other sign has probability between 0 and the smaller
  # of lfsr and 1-lfsr. A tie fixes both signs. Weights are component alpha.
  best <- 1 - d$lfsr
  other <- pmin(best, d$lfsr)
  pos <- d$direction != "negative"
  neg <- d$direction != "positive"
  mass <- rowsum(d$alpha * cbind(pos_lo = best * pos, neg_lo = best * neg,
                                pos_loss = 1 - ifelse(pos, best, other),
                                neg_loss = 1 - ifelse(neg, best, other),
                                total = 1), i, reorder = FALSE)
  z <- matrix(0, nrow(s), ncol(mass), dimnames = list(NULL, colnames(mass)))
  z[as.integer(rownames(mass)), ] <- mass
  stopifnot(all(z[, "total"] <= s$coverage + 1e-7))
  lower <- pmin(z[, "pos_loss"], z[, "neg_loss"]) / s$coverage
  upper <- 1 - pmax(z[, "pos_lo"], z[, "neg_lo"]) / s$coverage
  stopifnot(all(lower <= upper + 1e-7))
  data.frame(lower, upper)
}

agreement_scores <- function(s, folder, method) {
  full <- file.path(folder, "delta_summary.rds")
  plots <- file.path(folder, "vs_susie1.0", "plot")
  id <- agreement_id(s)
  stopifnot(!anyDuplicated(id))
  if (file.exists(full)) {
    d <- readRDS(full)$results
    j <- match(id, agreement_id(d))
    stopifnot(!anyDuplicated(agreement_id(d)), !anyNA(j),
              all(d$purity[j] > .5), all(is.finite(d$cs_lfsr[j])))
    s$cs_lfsr <- d$cs_lfsr[j]
    s$lt05 <- s$cs_lfsr < .05
    s$lt10 <- s$cs_lfsr < .10
    s$score_source <- "delta_summary"
    return(s)
  }

  # The local case export is complete for every .05 call and for regions
  # where Slider has more high-purity sets. Verify both properties.
  audit <- read.csv(file.path(plots, "slider_selection_audit.csv"))
  d <- read.csv(file.path(plots, "slider_case_credible_sets.csv"))
  selected <- read.csv(file.path(plots, "slider_cs_lfsr_lt_0.05/selected_cs.csv"))
  stopifnot(audit$method == method, audit$n_delta_errors == 0,
            audit$n_selected_cs_without_delta == 0,
            audit$n_cs_lfsr05 == nrow(selected), all(selected$cs_lfsr < .05),
            !anyDuplicated(agreement_id(d)), !anyDuplicated(agreement_id(selected)),
            setequal(agreement_id(d)[d$cs_lfsr < .05], agreement_id(selected)),
            audit$n_high_purity_slider == nrow(s))
  j <- match(id, agreement_id(d))
  s$cs_lfsr <- d$cs_lfsr[j]
  exact <- is.finite(s$cs_lfsr)
  stopifnot(all(exact[s$more]), all(d$count_target[j[s$more]]))
  s$lt05 <- id %in% agreement_id(selected)
  s$lt10 <- s$cs_lfsr < .10
  s$score_source <- ifelse(exact, "case_export", "unresolved_at_10")

  path <- file.path(plots, "multi_tissue_slider", "high_purity_members.csv")
  if (file.exists(path)) {
    z <- agreement_bounds(s, path)
    eps <- 1e-7
    stopifnot(all(z$lower[exact] <= s$cs_lfsr[exact] + eps),
              all(z$upper[exact] >= s$cs_lfsr[exact] - eps),
              all(s$lt05[z$upper < .05 - eps]), !any(s$lt05[z$lower > .05 + eps]))
    s$lt10[!exact & z$lower > .10 + eps] <- FALSE
    s$lt10[!exact & z$upper < .10 - eps] <- TRUE
    s$score_source[!exact & !is.na(s$lt10)] <- "member_bound"
  }
  s
}

# The first three contrasts have different scopes. "New" is a subset of
# "additional". An unmatched CS can share SNPs with a higher-scoring match,
# so exclude it from both sides of the no-overlap vs low-purity contrast.
agreement_rates <- function(s, method, rule) {
  groups <- list(all = rep(TRUE, nrow(s)), matched = s$matched,
                 unmatched = !s$matched, additional = s$additional, new = s$new,
                 disjoint_with_positive_baseline = !s$hp & !s$new,
                 unmatched_but_overlaps = !s$matched & s$hp)
  for (scope in c("unmatched", "additional", "new")) {
    eligible <- groups[[scope]] & !s$hp
    groups[[paste0(scope, "_no_overlap")]] <- eligible & !s$low
    groups[[paste0(scope, "_low_only")]] <- eligible & s$low
  }
  rates <- list()
  for (g in names(groups)) {
    i <- groups[[g]]
    for (t in c(.05, .10)) {
      call <- if (t == .05) s$lt05[i] else s$lt10[i]
      n <- length(call)
      unknown <- sum(is.na(call))
      lower <- sum(call, na.rm = TRUE)
      upper <- lower + unknown
      rates[[length(rates) + 1]] <- data.frame(
        method, rule, group = g, threshold = t, n, positives = sum(call), unknown,
        percent = 100 * mean(call), min_hits = lower, max_hits = upper,
        min_percent = 100 * lower / n, max_percent = 100 * upper / n)
    }
  }
  rates <- do.call(rbind, rates)
  ratios <- list()
  for (g in c("unmatched", "additional", "new")) {
    x <- rates[rates$group == paste0(g, "_no_overlap"), ]
    y <- rates[rates$group == paste0(g, "_low_only"), ]
    ratios[[g]] <- data.frame(
      method, rule, group = g, threshold = x$threshold, n_no_overlap = x$n,
      positive_no_overlap = x$positives, n_low_only = y$n, positive_low_only = y$positives,
      fold = x$percent / y$percent, min_fold = x$min_percent / y$max_percent,
      max_fold = x$max_percent / y$min_percent)
  }
  list(rates = rates, enrichment = do.call(rbind, ratios))
}

agreement_analyse <- function(method, root = agreement_root) {
  folder <- file.path(root, method)
  x <- readRDS(file.path(folder, "vs_susie1.0", "agreement_summary.rds"))
  stopifnot(isTRUE(x$metadata$progress$complete))
  d <- x$results
  cs <- x$cs[c("gene", "tissue", "model", "cs", "lead_snp", "n_snps",
               "purity", "coverage", "converged")]
  p <- x$overlap_pairs
  key <- function(z) paste(z$gene, z$tissue, sep = "\r")
  ids <- key(d)
  cs$region <- match(key(cs), ids)
  p$region <- match(key(p), ids)
  stopifnot(!anyDuplicated(ids), !anyNA(cs$region), !anyNA(p$region),
            all(is.finite(cs$purity)))
  ok <- d$status == "comparable" &
    d$sample_check %in% c("ids_match", "counts_match_ids_unavailable") &
    d$n_snps_additive == d$n_common_snps & d$n_snps_slider == d$n_common_snps
  stopifnot(!anyNA(ok), all(d$n_additive[ok] == d$n_slider[ok]))
  cs <- cs[ok[cs$region] & cs$purity > .5, ]
  s <- cs[cs$model == "slider", ]
  a <- tabulate(cs$region[cs$model == "additive"], nrow(d))
  b <- tabulate(s$region, nrow(d))

  # Match only high-purity sets, but retain lower-purity SuSiE overlaps.
  p <- p[ok[p$region] & p$slider_purity > .5, ]
  h <- p[p$additive_purity > .5, ]
  pairs <- agreement_match(h, a, b)
  pair_id <- function(z) paste(z$region, z$slider_cs)
  sid <- paste(s$region, s$cs)
  s$matched <- sid %in% pair_id(pairs)
  s$hp <- sid %in% pair_id(h[h$n_intersection > 0, ])
  s$low <- sid %in% pair_id(p[p$additive_purity <= .5 & p$n_intersection > 0, ])
  s$new <- a[s$region] == 0
  s$more <- b[s$region] > a[s$region]
  s$additional <- s$more & !s$matched
  stopifnot(sum(s$matched) == nrow(pairs), !any(s$matched & !s$hp),
            all(s$additional[s$new]), !anyNA(s$converged))
  s <- agreement_scores(s, folder, method)

  # Every eligible gene-tissue pair, including pairs with two zero counts.
  counts <- table(susie = factor(a[ok], levels = 0:max(a)),
                  slider = factor(b[ok], levels = 0:max(b)))
  counts <- data.frame(method, as.data.frame(counts, responseName = "pairs"))
  active <- a > 0 | b > 0
  metrics <- data.frame(
    method, genes = length(unique(d$gene[ok])), tissues = length(unique(d$tissue[ok])),
    comparable = sum(ok), counts_only = sum(ok & d$sample_check == "counts_match_ids_unavailable"),
    both_zero = sum(ok & !active), either_positive = sum(active),
    same_count = sum(a[ok] == b[ok]), same_positive = sum(a == b & active),
    both_positive = sum(a > 0 & b > 0), only_slider = sum(a == 0 & b > 0),
    only_susie = sum(a > 0 & b == 0), more_slider = sum(a < b), fewer_slider = sum(a > b),
    susie = sum(a), slider = sum(b), net_change = sum(b - a),
    percent_gain = 100 * sum(b - a) / sum(a), matched = nrow(pairs),
    pct_susie_matched = 100 * nrow(pairs) / sum(a), pct_slider_matched = 100 * mean(s$matched),
    unmatched_susie = sum(a) - nrow(pairs), unmatched_slider = sum(!s$matched),
    identical_members = sum(pairs$exact_cs), same_lead = sum(pairs$same_lead),
    mean_jaccard = mean(pairs$jaccard), median_jaccard = median(pairs$jaccard),
    q25_jaccard = unname(quantile(pairs$jaccard, .25)),
    q75_jaccard = unname(quantile(pairs$jaccard, .75)),
    jaccard_ge_05 = sum(pairs$jaccard >= .5))
  jaccard <- data.frame(method, pairs[c("gene", "tissue", "additive_cs", "slider_cs",
    "additive_size", "slider_size", "additive_purity", "slider_purity", "n_intersection",
    "n_union", "jaccard", "exact_cs", "same_lead")])
  all_fits <- agreement_rates(s, method, "all")
  conv <- agreement_rates(s[s$converged, ], method, "slider_converged")
  list(metrics = metrics, cs_counts = counts, jaccard = jaccard,
       cs_rates = rbind(all_fits$rates, conv$rates),
       enrichment = rbind(all_fits$enrichment, conv$enrichment),
       cs_details = data.frame(method, s[setdiff(names(s), c("region", "model"))]))
}

make_agreement_tables <- function(root = agreement_root, out = agreement_out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  results <- lapply(names(agreement_methods), agreement_analyse, root = root)
  for (k in names(results[[1]])) {
    tab <- do.call(rbind, lapply(results, "[[", k))
    write.csv(tab, file.path(out, paste0("agreement_", k, ".csv")), row.names = FALSE)
  }
  invisible(out)
}

# Single-panel graphics. Expose dimensions and colours for easy editing.
agreement_input <- function(name, out) {
  path <- file.path(out, paste0("agreement_", name, ".csv"))
  if (!file.exists(path)) stop("Run make_agreement_tables() before plotting.")
  read.csv(path, stringsAsFactors = FALSE)
}

plot_agreement_counts <- function(method = "npmle", out = agreement_out, top_margin = 2.2) {
  d <- agreement_input("cs_counts", out)
  d <- d[d$method == method, ]
  stopifnot(nrow(d) > 0)
  old <- par(mar = c(3.0, 3.0, top_margin, .5), family = "sans", cex = 1)
  on.exit(par(old))
  xs <- 0:max(d$susie)
  ys <- 0:max(d$slider)
  plot.new()
  plot.window(range(xs) + c(-.5,.5), range(ys) + c(-.5,.5), xaxs = "i", yaxs = "i")
  # Intensity uses log(1 + n) so low-count off-diagonal cells stay visible.
  z <- log1p(d$pairs) / log1p(max(d$pairs))
  col <- colorRampPalette(agreement_palette)(101)[1 + round(100 * z)]
  rect(d$susie - .5, d$slider - .5, d$susie + .5, d$slider + .5,
       col = col, border = "white", lwd = 1.3)
  label <- ifelse(d$pairs > 0, format(d$pairs, big.mark = ",", trim = TRUE), "")
  size <- min(.88, .91 / max(strwidth(label)))
  text(d$susie, d$slider, label, cex = size, col = ifelse(z > .54, "white", agreement_ink))
  axis(1, at = xs, tick = FALSE, line = -.65, col.axis = agreement_ink, cex.axis = .9)
  axis(2, at = ys, tick = FALSE, line = -.6, las = 1, col.axis = agreement_ink, cex.axis = .9)
  mtext("SuSiE 1.0 credible sets", side = 1, line = 1.65, col = agreement_ink, cex = .95)
  mtext(paste0("Slider (", agreement_methods[method], ") credible sets"),
        side = 2, line = 1.5, col = agreement_ink, cex = .95)
  invisible(d)
}

plot_agreement_jaccard <- function(method = "npmle", out = agreement_out, top_margin = 2.2) {
  d <- agreement_input("jaccard", out)
  j <- d$jaccard[d$method == method]
  stopifnot(length(j) > 0L, all(j > 0 & j <= 1))
  bins <- cut(j, breaks = c(0, .5, .75, .9, 1, Inf), right = FALSE,
              labels = c("<0.50", "0.50 to <0.75", "0.75 to <0.90", "0.90 to <1", "1 (identical)"))
  pct <- 100 * as.numeric(table(bins)) / length(j)
  old <- par(mar = c(3.0, 6.1, top_margin, .8), family = "sans", cex = 1)
  on.exit(par(old))
  plot.new()
  plot.window(c(0, 70), c(.48, 5.52), xaxs = "i", yaxs = "i")
  ticks <- seq(0, 60, 20)
  abline(v = ticks, col = agreement_rule, lwd = .8)
  y <- seq_along(pct)
  rect(0, y - .3, pct, y + .3, col = agreement_cols[method], border = NA)
  text(pct + 1.5, y, sprintf("%.1f", pct), cex = .85, adj = 0, col = agreement_ink)
  axis(1, at = ticks, tick = FALSE, line = -.6, cex.axis = .9, col.axis = agreement_ink)
  axis(2, at = y, labels = levels(bins), las = 1, tick = FALSE,
       line = -.65, cex.axis = .85, col.axis = agreement_ink)
  mtext("Matched credible sets (%)", side = 1, line = 1.65, cex = .95, col = agreement_ink)
  invisible(table(bins))
}

# Compare disjoint sets with and without an overlapping low-purity SuSiE CS.
# Each row uses the same lfsr threshold for both groups. The text at the
# right is the no-overlap percentage divided by the low-only percentage.
plot_agreement_enrichment <- function(group = "additional", rule = "all",
                                      out = agreement_out, top_margin = 2.2) {
  d <- agreement_input("enrichment", out)
  d <- d[d$group == group & d$rule == rule, ]
  stopifnot(nrow(d) == 4, !anyNA(d$fold))
  no <- 100 * d$positive_no_overlap / d$n_no_overlap
  low <- 100 * d$positive_low_only / d$n_low_only
  xmax <- if (group == "new") 35 else 20
  y <- c(4.2, 3.2, 1.9, .9)
  old <- par(mar = c(3.0, 6.7, top_margin, 2.9), family = "sans", cex = 1, xpd = FALSE)
  on.exit(par(old))
  plot.new()
  plot.window(c(0, xmax), c(.35, 6.05), xaxs = "i", yaxs = "i")
  ticks <- seq(0, xmax, 5)
  segments(ticks, .35, ticks, 4.7, col = agreement_rule, lwd = .8)
  segments(low, y, no, y, col = "#93A8B1", lwd = 1.8)
  points(low, y, pch = 15, col = "#536978", cex = 1.15)
  points(no, y, pch = 16, col = agreement_cols[d$method], cex = 1.35)
  axis(1, at = ticks, tick = FALSE, line = -.55, cex.axis = .85, col.axis = agreement_ink)
  mtext("Credible sets below the lfsr threshold (%)",
        side = 1, line = 1.65, cex = .94, col = agreement_ink)
  par(xpd = NA)
  text(-.04*xmax, y, sprintf("%.2f", d$threshold), adj = 1, col = agreement_ink, cex = .85)
  text(-.24*xmax, y, agreement_methods[d$method], adj = 1, col = agreement_ink, cex = .85)
  text(1.04*xmax, y, sprintf("%.2f", d$fold), adj = 0, col = agreement_ink, cex = .85)
  text(-.04*xmax, 4.92, "lfsr", adj = 1, font = 2, cex = .85, col = agreement_ink)
  text(-.24*xmax, 4.92, "Prior", adj = 1, font = 2, cex = .85, col = agreement_ink)
  text(1.04*xmax, 4.92, "Ratio", adj = 0, font = 2, cex = .85, col = agreement_ink)
  points(-.32*xmax, 5.74, pch = 15, col = "#536978", cex = 1.05)
  text(-.26*xmax, 5.74, "Low-purity only", adj = 0, cex = .88, col = agreement_ink)
  points(c(.49,.57)*xmax, rep(5.74, 2), pch = 16, col = agreement_cols, cex = 1.15)
  text(.63*xmax, 5.74, "No overlap", adj = 0, cex = .88, col = agreement_ink)
  invisible(d)
}

make_agreement_figures <- function(out = agreement_out) {
  page <- function(name, panels, titles) {
    cairo_pdf(file.path(out, paste0(name, ".pdf")), width = 7.2, height = 5.9,
              pointsize = 9)
    on.exit(dev.off())
    par(mfrow = c(2, 2), oma = c(.3, .5, .6, .5), cex = 1)
    for (i in seq_along(panels)) {
      panels[[i]]()
      # Label positions use panel coordinates so unequal axis margins are fine.
      text(grconvertX(.028, "nfc", "user"), grconvertY(.956, "nfc", "user"),
           letters[i], font = 2, adj = 0, cex = 1.2, xpd = NA, col = agreement_ink)
      text(grconvertX(.09, "nfc", "user"), grconvertY(.956, "nfc", "user"),
           titles[i], font = 2, adj = 0, cex = 1, xpd = NA, col = agreement_ink)
    }
  }
  page("agreement_cs_counts", list(
    function() plot_agreement_counts("npmle", out),
    function() plot_agreement_counts("unimodal", out),
    function() plot_agreement_jaccard("npmle", out),
    function() plot_agreement_jaccard("unimodal", out)),
    c("Gene-tissue counts, NPMLE", "Gene-tissue counts, unimodal",
      "Jaccard index, NPMLE", "Jaccard index, unimodal"))
  page("agreement_enrichment", list(
    function() plot_agreement_enrichment("additional", "all", out),
    function() plot_agreement_enrichment("new", "all", out),
    function() plot_agreement_enrichment("additional", "slider_converged", out),
    function() plot_agreement_enrichment("new", "slider_converged", out)),
    c("Additional sets, all fits", "New sets, all fits",
      "Additional sets, converged Slider fits", "New sets, converged Slider fits"))
  invisible(out)
}

if (sys.nframe() == 0L) {
  make_agreement_tables()
  make_agreement_figures()
}
