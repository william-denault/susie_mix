#!/usr/bin/env Rscript
# From susie_mix run Rscript --vanilla script/figure_manuscript/02_agreement.R
# To redraw only Fig. 2d and S37 from the small archived table, append --panel.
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
  csv <- file.path("output/figure_manuscript/score_inputs", paste0(method, ".csv"))
  plots <- file.path(folder, "vs_susie1.0", "plot")
  id <- agreement_id(s)
  stopifnot(!anyDuplicated(id))
  # The recovered four-model export has complete scores for the paired
  # study. It cannot supply scores for the larger expression scan.
  paired <- file.path("enrichment/comparison/mix18_followup",
      "e1997c7d83caa2c6e82a0fcef191cbf6","20261225T224609_2437963",
      "tables/cs/cs_membership.csv")
  if (file.exists(full) || file.exists(csv) || file.exists(paired)) {
    if (file.exists(full)) {
      d <- readRDS(full)$results
      src <- "delta_summary"
    } else if (file.exists(csv)) {
      d <- read.csv(csv)
      src <- "score_inputs"
    } else {
      d <- read.csv(paired)
      d <- d[d$method == method, ]
      ix <- match(id, agreement_id(d))
      stopifnot(nrow(d)==nrow(s),!anyNA(ix),all(d$n_snps[ix]==s$n_snps),
                all(abs(d$purity[ix]-s$purity)<1e-8),
                all(d$paper_class[ix] == unname(c(Replicated="shared",New="new",
                    Additional="additional","Outside panel"="other_unmatched")[s$panel_group])))
      src <- "followup_65958480"
    }
    stopifnot(all(c("gene", "tissue", "cs", "cs_lfsr", "purity") %in% names(d)))
    j <- match(id, agreement_id(d))
    stopifnot(!anyDuplicated(agreement_id(d)), !anyNA(j),
              all(d$purity[j] > .5), all(is.finite(d$cs_lfsr[j])),
              all(d$cs_lfsr[j] >= 0 & d$cs_lfsr[j] <= 1))
    s$cs_lfsr <- d$cs_lfsr[j]
    s$lt05 <- s$cs_lfsr < .05
    s$lt10 <- s$cs_lfsr < .10
    s$score_source <- src
    calls <- file.path(plots, "slider_cs_lfsr_lt_0.05/selected_cs.csv")
    if (file.exists(calls))
      stopifnot(all(s$lt05 == (id %in% agreement_id(read.csv(calls)))))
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

# Keep the original nested masks for the annotation and sensitivity analyses:
# s$new = zero high-purity additive CSs in this gene and tissue.
# s$additional = unmatched in a region with more high-purity Slider CSs.
# Use panel_group for the mutually exclusive labels in Fig. 2d and S37.
agreement_panel_group <- function(s) {
  stopifnot(all(s$additional == (s$more & !s$matched)),
            all(s$additional[s$new]), !any(s$new & s$hp))
  group <- rep("Outside panel", nrow(s))
  group[s$matched] <- "Replicated"
  group[s$additional] <- "Additional"
  group[s$new & !s$low & !s$hp] <- "New"
  stopifnot(all((group %in% c("Additional", "New")) == s$additional),
            all(group[s$new & s$low] == "Additional"))
  group
}

# A split set can overlap a high-purity match. It contributes to Additional
# in the figure, but neither side of the low-purity sensitivity contrast.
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
  # Retain narrower contrasts separately for the overlap analysis.
  groups$additional_existing_no_overlap <- groups$additional_no_overlap & !s$new
  panel <- agreement_panel_group(s)
  groups$panel_additional <- panel == "Additional"
  stopifnot(all(groups$new_no_overlap == (panel == "New")),
            all(groups$matched == (panel == "Replicated")),
            all(groups$additional == (groups$new_no_overlap | groups$panel_additional)))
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

# Use the one-to-one matches as the baseline. Additional now includes
# all overlaps in count-gain regions that remain after one-to-one matching.
agreement_panel_rates <- function(rates) {
  labels <- c(matched = "Replicated", panel_additional = "Additional",
              new_no_overlap = "New")
  d <- rates[rates$group %in% names(labels),
             c("method", "group", "threshold", "n", "positives", "unknown", "percent")]
  d$group <- unname(labels[d$group])
  d <- d[order(match(d$group, labels), d$threshold, match(d$method, names(agreement_methods))), ]
  rownames(d) <- NULL
  d
}

agreement_analyse <- function(method, root = agreement_root) {
  folder <- file.path(root, method)
  x <- readRDS(file.path(folder, "vs_susie1.0", "agreement_summary.rds"))
  stopifnot(isTRUE(x$metadata$progress$complete))
  d <- x$results
  cs <- x$cs[c("gene", "tissue", "model", "cs", "lead_snp", "n_snps",
               "purity", "coverage")]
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
  s$panel_group <- agreement_panel_group(s)
  stopifnot(sum(s$matched) == nrow(pairs), !any(s$matched & !s$hp),
            all(s$additional[s$new]))
  s <- agreement_scores(s, folder, method)

  # Every eligible gene-tissue pair, including pairs with two zero counts.
  counts <- table(susie = factor(a[ok], levels = 0:max(a)),
                  slider = factor(b[ok], levels = 0:max(b)))
  counts <- data.frame(method, as.data.frame(counts, responseName = "pairs"))
  # The first column in Fig. 2c counts pairs. Weight by the number of
  # Slider sets to recover the denominator split across two rows of 2d.
  first <- subset(counts, susie == "0" & slider != "0")
  stopifnot(sum(first$pairs) == sum(a == 0 & b > 0),
            sum(as.integer(as.character(first$slider))*first$pairs) == sum(s$new))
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
  list(metrics = metrics, cs_counts = counts, jaccard = jaccard,
       cs_rates = all_fits$rates, enrichment = all_fits$enrichment,
       panel_rates = agreement_panel_rates(all_fits$rates),
       cs_details = data.frame(method, s[setdiff(names(s), c("region", "model"))]))
}

# How much of Fig. 2d is accounted for by tissues with a negative prior mean?
agreement_panel_by_tissue_group <- function(out = agreement_out) {
  a <- agreement_input("cs_details", out)
  a$group <- agreement_panel_group(a)
  if ("panel_group" %in% names(a)) stopifnot(all(a$group == a$panel_group))
  # Audit all sets, including those outside the plotted groups.
  a$baseline <- ifelse(a$new, "Zero high-purity additive CSs", "At least one high-purity additive CS")
  a$overlap <- with(a, ifelse(hp, "High purity", ifelse(low, "Low purity only", "None")))
  a$n <- 1L
  audit <- aggregate(cbind(n, lt05, lt10) ~ method + group + baseline + overlap,
                     a, sum, na.action=na.pass)
  stopifnot(sum(audit$n) == nrow(a))
  write.csv(audit,file.path(out,"agreement_panel_reconciliation.csv"),row.names=FALSE)
  a <- subset(a, group != "Outside panel")
  four <- c("Ovary", "Prostate", "Uterus", "Vagina")
  a$tissues <- ifelse(a$tissue %in% four, "Four", "Other 23")
  a$positives <- as.integer(a$lt05)
  z <- aggregate(cbind(n,positives) ~ method + group + tissues, a, sum)
  z$percent <- 100 * z$positives/z$n
  totals <- aggregate(cbind(n,positives) ~ method + group, z, sum)
  ref <- subset(agreement_input("panel_rates",out), threshold==.05)
  test <- merge(totals,ref,by=c("method","group"))
  stopifnot(nrow(test)==6, all(test$n.x==test$n.y), all(test$positives.x==test$positives.y))
  write.csv(z,file.path(out,"agreement_panel_by_tissue_group.csv"),row.names=FALSE)
  invisible(z)
}

make_agreement_tables <- function(root = agreement_root, out = agreement_out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  results <- lapply(names(agreement_methods), agreement_analyse, root = root)
  for (k in names(results[[1]])) {
    tab <- do.call(rbind, lapply(results, "[[", k))
    write.csv(tab, file.path(out, paste0("agreement_", k, ".csv")), row.names = FALSE)
  }
  agreement_panel_by_tissue_group(out)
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

# Fig. 2d shows both priors at .05. S37 adds .10 and the counts behind
# each percentage. Hide a percentage whenever any call status is unknown.
plot_agreement_enrichment <- function(out = agreement_out, top_margin = 2.2,
                                      supplement = FALSE,
                                      rates = agreement_input("panel_rates", out)) {
  classes <- c("Replicated", "Additional", "New")
  cutoffs <- if (supplement) c(.05, .10) else .05
  d <- rates[rates$threshold %in% cutoffs, ]
  stopifnot(all(table(factor(d$group, classes), factor(d$threshold, cutoffs),
                      factor(d$method, names(agreement_methods))) == 1L),
            all(is.na(d$percent) == (d$unknown > 0)),
            all(is.na(d$positives) == (d$unknown > 0)),
            all(d$unknown[d$threshold == .05] == 0),
            all(abs(d$percent - 100*d$positives/d$n) < 1e-6, na.rm = TRUE))
  margins <- if (supplement) c(2.9, 8.2, .65, 12.3) else c(2.9, 5.4, top_margin, .8)
  old <- par(mar = margins, family = "sans", cex = 1, xpd = FALSE)
  on.exit(par(old))
  plot.new()
  xmax <- max(35, 5 * ceiling(max(d$percent, na.rm = TRUE) / 5) + 5)
  # Keep a threshold row only if at least one prior has a known rate.
  index <- (match(d$group, classes)-1)*length(cutoffs) + match(d$threshold, cutoffs)
  displayed <- sort(unique(index[d$unknown==0]))
  d <- d[index %in% displayed, ]
  n <- length(displayed)
  row <- n + 1 - match(index[index %in% displayed], displayed)
  plot.window(c(0, xmax), c(.5, n + 1.38), xaxs = "i", yaxs = "i")
  ticks <- seq(0, xmax, 5)
  segments(ticks, .52, ticks, n + .48, col = agreement_rule, lwd = .8)
  axis(1, at = ticks, tick = FALSE, line = -.55, cex.axis = .84, col.axis = agreement_ink)
  caption <- if (supplement) "Credible sets below the lfsr threshold (%)" else
    "Credible sets with lfsr < 0.05 (%)"
  mtext(caption, side = 1, line = 1.55, cex = .94, col = agreement_ink)

  y <- row + ifelse(d$method == "npmle", .17, -.17)
  col <- agreement_cols[d$method]
  ok <- d$unknown == 0
  rect(0, y[ok]-.135, d$percent[ok], y[ok]+.135, col = col[ok], border = NA)
  par(xpd = NA)
  # A white backing keeps grid lines from obscuring the percentages.
  end_label <- function(x, y, label, col = agreement_ink) {
    h <- .65 * strheight("1", cex = .86)
    rect(x-.004*xmax, y-h, x+strwidth(label, cex = .86)+.004*xmax, y+h,
         col = "white", border = NA)
    text(x, y, label, cex = .86, adj = 0, col = col)
  }
  end_label(d$percent[ok] + .02*xmax, y[ok], sprintf("%.2f", d$percent[ok]))
  if (supplement) {
    # Align the count columns with the grouped bars. Use absolute spacing
    # in inches so that the labels stay clear of each other on a wider page.
    inch <- diff(par("usr")[1:2]) / par("pin")[1]
    head_y <- n + .97
    lab <- function(x, y, label, adj = .5, font = 1, col = agreement_ink)
      text(x, y, label, adj = c(adj,.5), col = col, cex = .92, font = font)
    labels <- -1.01*inch
    cuts <- -.20*inch
    cols <- xmax + c(.46,1.35)*inch
    band <- split(row,factor(d$group,classes))
    lines <- c(n+.5, vapply(band, min, numeric(1))-.5)
    segments(labels, lines, xmax + 1.72*inch, lines, col = agreement_rule, lwd = .85)
    lab(labels, head_y, "CS group", adj = 0, font = 2)
    lab(labels, vapply(band,mean,numeric(1)), c("Matched","Additional","New"), adj = 0)
    lab(cuts, head_y, "lfsr <", font = 2)
    lab(cuts, n:1, sprintf("%.2f", d$threshold[match(n:1,row)]))
    lab(xmax / 2, head_y, "Percentage of CSs", font = 2)
    points(cols-.32*inch, rep(head_y, 2), pch = 15, col = agreement_cols, cex = 1.25)
    lab(cols+.06*inch, head_y, agreement_methods, font = 2)
    counts <- function(z) format(z, trim = TRUE, big.mark = ",")
    values <- ifelse(ok, paste0(counts(d$positives), "/", counts(d$n)), "\u2014")
    lab(cols[match(d$method, names(agreement_methods))], row, values)
  } else {
    text(-.04*xmax, n:1, c("Matched","Additional","New"), adj = 1, col = agreement_ink, cex = .92)
    points(c(.06,.58)*xmax, rep(n+.92, 2), pch = 15, col = agreement_cols, cex = 1.15)
    text(c(.12,.64)*xmax, n + .92, agreement_methods, adj = 0, cex = .9,
         col = agreement_ink)
  }
  invisible(d)
}

# Draw both versions from one small table. The manuscript uses the compact
# version in the composite figure and the wide version as its supplement.
save_agreement_panels <- function(out = agreement_out,
                                  rates = agreement_input("panel_rates", out)) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  for (supplement in c(FALSE, TRUE)) {
    file <- file.path(out, if (supplement) "agreement_enrichment" else "agreement_2d")
    width <- if (supplement) 7.2 else 3.6
    height <- if (supplement) 3.65 else 2.82
    draw <- function() plot_agreement_enrichment(supplement = supplement, rates = rates,
                                                top_margin = .5)
    cairo_pdf(paste0(file, ".pdf"), width = width, height = height, pointsize = 9)
    tryCatch(draw(), finally = dev.off())
    png(paste0(file, ".png"), width = width, height = height, units = "in",
        res = 200, pointsize = 9, type = "cairo")
    tryCatch(draw(), finally = dev.off())
  }
  invisible(out)
}

make_agreement_figures <- function(out = agreement_out) {
  page <- function(name, panels, titles) {
    rows <- ceiling(length(panels) / 2)
    draw <- function() {
      par(mfrow = c(rows, 2), oma = c(.3, .5, .6, .5), cex = 1)
      for (i in seq_along(panels)) {
        panels[[i]]()
        # Label positions use panel coordinates so unequal axis margins are fine.
        text(grconvertX(.028, "nfc", "user"), grconvertY(.956, "nfc", "user"),
             letters[i], font = 2, adj = 0, cex = 1.2, xpd = NA, col = agreement_ink)
        text(grconvertX(.09, "nfc", "user"), grconvertY(.956, "nfc", "user"),
             titles[i], font = 2, adj = 0, cex = 1, xpd = NA, col = agreement_ink)
      }
    }
    cairo_pdf(file.path(out, paste0(name, ".pdf")), width = 7.2, height = 2.95 * rows,
              pointsize = 9)
    tryCatch(draw(), finally = dev.off())
    png(file.path(out, paste0(name, ".png")), width = 7.2, height = 2.95 * rows,
        units = "in", res = 200, pointsize = 9, type = "cairo")
    tryCatch(draw(), finally = dev.off())
  }
  page("agreement_cs_counts", list(
    function() plot_agreement_counts("npmle", out),
    function() plot_agreement_counts("unimodal", out),
    function() plot_agreement_jaccard("npmle", out),
    function() plot_agreement_jaccard("unimodal", out)),
    c("Gene-tissue counts, NPMLE", "Gene-tissue counts, unimodal",
      "Jaccard index, NPMLE", "Jaccard index, unimodal"))
  save_agreement_panels(out)
  invisible(out)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (identical(args, "--panel")) {
    save_agreement_panels(rates = agreement_input("panel_rates", "script/figure_manuscript/data"))
  } else {
    if (length(args)) stop("Usage: Rscript --vanilla script/figure_manuscript/02_agreement.R [--panel]")
    make_agreement_tables()
    make_agreement_figures()
  }
}
