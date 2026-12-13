# Multi-tissue Slider examples. Source runtime/slider_em_utils.R first.
# The screen uses the same gene and exact biological SNP ID, including alleles.
# No SuSiE 1.0 fit or TSS annotation is necessary for this analysis.

mt_empty <- function() {
  data.frame(gene = character(), tissue = character(), snp = character(),
             cs = character(), component = integer(), n_cs = integer(), purity = numeric(),
             lead = logical(), converged = logical(), pip = numeric(), alpha = numeric(),
             n0 = numeric(), n1 = numeric(), n2 = numeric(),
             delta_mean = numeric(), delta_lo = numeric(), delta_hi = numeric(),
             lfsr = numeric(), direction = character(), status = character())
}

mt_key <- function(gene, snp) paste(gene, snp, sep = "\r", recycle0 = TRUE)
mt_repeats <- function(k) duplicated(k) | duplicated(k, fromLast = TRUE)

# Agreement contains the full member lists, unlike the lead-seeded cross-tissue
# summary. When a list is missing, expand all high-purity CSs for that gene
# from the fits. An NA SNP in the plan is an explicit request for this fallback.
mt_plan <- function(agreement_cs, purity = 0.5, delta_cs = NULL) {
  empty <- mt_empty()[c("gene", "tissue", "snp")]
  high <- function(x) {
    if (!NROW(x)) return(NULL)
    if ("model" %in% names(x)) x <- x[which(x$model == "slider"), , drop = FALSE]
    x[which(is.finite(x$purity) & x$purity > purity), , drop = FALSE]
  }
  a <- high(agreement_cs)
  d <- high(delta_cs)
  if (!NROW(d)) d <- a
  if (!NROW(d)) return(empty)
  # Include a gene even if the additive fit was absent, or if only one
  # source recorded a Slider CS. The per-tissue list is checked against the fit.
  id <- function(z) paste(z$gene, z$tissue, z$cs, sep = "\r")
  pairs <- unique(rbind(d[c("gene", "tissue")], if (NROW(a)) a[c("gene", "tissue")]))
  pairs <- pairs[mt_repeats(pairs$gene), , drop = FALSE]
  if (!nrow(pairs)) return(empty)
  pairs$snp <- NA_character_
  if (!NROW(a) || !"members" %in% names(a)) return(pairs)
  a <- a[a$gene %in% pairs$gene, , drop = FALSE]
  d <- d[d$gene %in% pairs$gene, , drop = FALSE]
  if (!nrow(a)) return(pairs)
  missing <- d$gene[!id(d) %in% id(a)]
  members <- strsplit(as.character(a$members), ";", fixed = TRUE)
  bad <- is.na(a$members) | !nzchar(a$members) | lengths(members) == 0L
  if ("n_snps" %in% names(a)) bad <- bad | is.na(a$n_snps) | lengths(members) != a$n_snps
  if ("lead_snp" %in% names(a))
    bad <- bad | !vapply(seq_along(members), function(i) a$lead_snp[i] %in% members[[i]], logical(1))
  fallback <- unique(c(missing, a$gene[bad]))
  keep <- !a$gene %in% fallback
  ans <- pairs[pairs$gene %in% fallback, , drop = FALSE]
  if (any(keep)) {
    ix <- rep(which(keep), lengths(members[keep]))
    lookup <- data.frame(gene = a$gene[ix], tissue = a$tissue[ix],
                         snp = unlist(members[keep], use.names = FALSE))
    # Duplicated sets within one tissue do not constitute a replication.
    lookup <- unique(lookup)
    ans <- rbind(ans, lookup[mt_repeats(mt_key(lookup$gene, lookup$snp)), , drop = FALSE])
  }
  ans <- ans[order(ans$gene, ans$tissue, ans$snp), , drop = FALSE]
  rownames(ans) <- NULL
  ans
}

mt_extract_tissue <- function(gene, tissue, x, snps, purity) {
  f <- x$fit_slide_prior
  if (is.null(f)) stop("Missing planned Slider fit for ", gene, " / ", tissue)
  ids <- sem_snps(f, x$predictor_map)
  cs <- sem_cs(f)
  hp <- which(is.finite(cs$purity) & cs$purity > purity)
  if (!length(hp)) stop("Missing planned high-purity CS for ", gene, " / ", tissue)
  members <- f$sets$cs[hp]
  j <- unlist(members, use.names = FALSE)
  k <- rep(hp, lengths(members))
  if (!anyNA(snps)) {
    if (!all(snps %in% ids[j])) stop("Fit and planned CS membership differ for ", gene, " / ", tissue)
    use <- ids[j] %in% snps
    j <- j[use]
    k <- k[use]
  }
  # For overlapping CSs pick one component without looking at delta or lfsr.
  # Ties go to the smallest component index, then the saved CS order.
  alpha <- f$alpha[cbind(cs$component[k], j)]
  ix <- order(j, -alpha, cs$component[k], k)
  ix <- ix[!duplicated(j[ix])]
  n_cs <- tabulate(j, nbins = length(ids))[j[ix]]
  j <- j[ix]
  k <- k[ix]
  alpha <- alpha[ix]
  grid <- f$delta_grid
  if (!length(grid) || any(!is.finite(grid)) || any(abs(grid) > 1) || anyDuplicated(grid) ||
      !any(grid == 0) || !identical(dim(f$alpha_delta), c(dim(f$alpha), length(grid))) ||
      !is.logical(f$delta_forced) || length(f$delta_forced) != length(ids) || anyNA(f$delta_forced))
    stop("Invalid saved posterior grid or forced flags for ", gene, " / ", tissue)
  w <- matrix(0, nrow = length(j), ncol = length(grid))
  for (h in unique(k)) {
    ii <- which(k == h)
    w[ii, ] <- matrix(f$alpha_delta[cs$component[h], j[ii], , drop = FALSE], nrow = length(ii))
  }
  mass <- rowSums(w)
  if (any(!is.finite(w) | w < 0) || any(abs(mass - alpha) > 1e-7))
    stop("Invalid joint posterior for ", gene, " / ", tissue)
  counts <- f$genotype_counts
  if (!is.matrix(counts) || nrow(counts) != length(ids) || !all(c("0", "1", "2") %in% colnames(counts)))
    counts <- matrix(NA_real_, length(ids), 3L, dimnames = list(NULL, c("0", "1", "2")))
  ans <- data.frame(gene = gene, tissue = tissue, snp = ids[j],
    cs = cs$cs[k], component = cs$component[k], n_cs = n_cs, purity = cs$purity[k],
    lead = j == cs$lead_index[k], converged = isTRUE(f$converged) && !identical(x$status, "iteration_cap"),
    pip = sem_pip(f)[j], alpha = alpha, n0 = counts[j,"0"], n1 = counts[j,"1"], n2 = counts[j,"2"],
    delta_mean = NA_real_, delta_lo = NA_real_, delta_hi = NA_real_,
    lfsr = NA_real_, direction = NA_character_,
    status = ifelse(f$delta_forced[j], "forced_delta_zero", ifelse(mass <= 0, "zero_mass", "ok")),
    row.names = NULL)
  ok <- ans$status == "ok"
  if (!any(ok)) return(ans)
  # The posterior is conditional on this SNP in the chosen single effect.
  p <- w[ok, , drop = FALSE] / mass[ok]
  neg <- rowSums(p[, grid < 0, drop = FALSE])
  pos <- rowSums(p[, grid > 0, drop = FALSE])
  ans$lfsr[ok] <- rowSums(p[, grid == 0, drop = FALSE]) + pmin(neg, pos)
  ans$delta_mean[ok] <- as.vector(p %*% grid)
  ans$direction[ok] <- ifelse(pos > neg, "positive", ifelse(pos < neg, "negative", "tied"))
  # Discrete equal-tailed credible intervals. Keep the actual grid points.
  cum <- numeric(nrow(p))
  lo <- hi <- rep(NA_real_, nrow(p))
  for (v in order(grid)) {
    cum <- cum + p[, v]
    lo[is.na(lo) & cum >= .025] <- grid[v]
    hi[is.na(hi) & cum >= .975] <- grid[v]
  }
  ans$delta_lo[ok] <- lo
  ans$delta_hi[ok] <- hi
  ans
}

mt_extract <- function(gene, g, targets, purity = 0.5) {
  if (!NROW(targets)) return(mt_empty())
  targets <- targets[targets$gene == gene, , drop = FALSE]
  if (!nrow(targets)) return(mt_empty())
  if (!is.null(attr(g, "gene")) && !identical(attr(g, "gene"), gene))
    stop("Incorrect gene loaded for ", gene)
  by_tissue <- split(targets$snp, targets$tissue, drop = TRUE)
  z <- do.call(rbind, lapply(names(by_tissue), function(t)
    mt_extract_tissue(gene, t, g[[t]], by_tissue[[t]], purity)))
  z[mt_repeats(z$snp), , drop = FALSE]
}

mt_rank <- function(rows) {
  if (!NROW(rows)) rows <- mt_empty()
  for (v in setdiff(c("n0", "n1", "n2"), names(rows))) rows[[v]] <- NA_real_
  stopifnot(all(names(mt_empty()) %in% names(rows)))
  if (anyDuplicated(rows[c("gene", "snp", "tissue")]))
    stop("Repeated gene/SNP/tissue in the multi-tissue aggregation.")
  rows$qualifies <- rows$status == "ok" & is.finite(rows$lfsr) & rows$lfsr < 0.05
  rows$strong_lead <- rows$qualifies & rows$converged & rows$lead & rows$pip >= .50
  key <- mt_key(rows$gene, rows$snp)
  hits <- which(rows$qualifies)
  hits <- hits[mt_repeats(key[hits])]
  groups <- split(hits, key[hits])
  ranked <- data.frame(gene = character(), snp = character(), n_tissues = integer(),
    n_lead = integer(), n_high_pip = integer(), n_high_pip_lead = integer(),
    n_converged_high_pip_lead = integer(), n_converged = integer(), n_positive = integer(),
    n_negative = integer(), n_tied = integer(), min_pip = numeric(), max_lfsr = numeric(),
    median_abs_delta = numeric(), tissues = character())
  if (length(groups)) {
    ranked <- do.call(rbind, lapply(groups, function(ii) {
      x <- rows[ii, , drop = FALSE]
      data.frame(gene = x$gene[1], snp = x$snp[1], n_tissues = nrow(x),
        n_lead = sum(x$lead), n_high_pip = sum(x$pip >= .50),
        n_high_pip_lead = sum(x$pip >= .50 & x$lead),
        n_converged_high_pip_lead = sum(x$strong_lead), n_converged = sum(x$converged),
        n_positive = sum(x$direction == "positive"), n_negative = sum(x$direction == "negative"),
        n_tied = sum(x$direction == "tied"),
        min_pip = min(x$pip), max_lfsr = max(x$lfsr), median_abs_delta = median(abs(x$delta_mean)),
        tissues = paste(sort(x$tissue), collapse = ", "))
    }))
    ranked <- ranked[with(ranked, order(-n_converged_high_pip_lead, -n_high_pip_lead,
      -n_lead, -n_tissues, -min_pip, max_lfsr, gene, snp)), , drop = FALSE]
    rownames(ranked) <- NULL
  }
  ranked$strong_example <- ranked$n_converged_high_pip_lead >= 2L
  ranked$rank <- seq_len(nrow(ranked))
  rows$rank <- match(key, mt_key(ranked$gene, ranked$snp))
  order_rows <- with(rows, order(rank, !strong_lead, !qualifies, !lead, -pip, lfsr, gene, snp, tissue))
  rows <- rows[order_rows, , drop = FALSE]
  profiles <- split(seq_len(nrow(rows)), rows$rank)
  npages <- ceiling(lengths(profiles[as.character(ranked$rank)]) / 27)
  ranked$profile_page <- 1L + cumsum(npages) - npages + 1L
  ranked$profile_last_page <- 1L + cumsum(npages)
  list(ranked = ranked, rows = rows, profiles = profiles)
}

# Base graphics keep this report independent of ggplot2 and PLINK.
mt_pdf <- function(x, method, path, purity = .5) {
  r <- x$ranked
  ink <- "#172E41"
  mid <- "#4C6070"
  mute <- "#74828B"
  pale <- "#F3F6F9"
  green <- "#007763"
  purple <- "#903F80"
  label <- if (method == "npmle") "NPMLE" else if (method == "unimodal") "Unimodal" else method
  device_width <- 11.5
  grd <- function(y, col = "#C8D2DA") segments(.37, y, 11.13, y, col = col, lwd = .7)
  txt <- function(at, y, s, size = .92, col = ink, font = 1, adj = 0, width = NULL) {
    if (!is.null(width)) size <- size * min(1, width / max(.01, strwidth(s, font = font, cex = size)))
    text(at, y, s, adj = c(adj, .5), cex = size, col = col, font = font)
  }
  num <- function(v, digits = 2) ifelse(!is.finite(v), "-", formatC(v, format = "f", digits = digits))
  lfsr_label <- function(v) ifelse(!is.finite(v), "-", ifelse(v < .0001, "<0.0001",
    ifelse(v < .05 & v >= .04995, "<0.0500", num(v, 4))))
  header <- function(title, flag, page) {
    par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "Helvetica")
    plot.new()
    plot.window(c(0, device_width), c(0, 8.75))
    txt(.38, 8.43, paste("SLIDER", toupper(label), "CROSS-TISSUE EVIDENCE", sep = "   /   "), .91, green, 2)
    txt(11.12, 8.43, paste("PAGE", page), .85, mid, 2, 1)
    txt(.37, 8.02, title, 1.66, ink, 2, width = 8.63)
    txt(11.12, 8.02, flag, 1, mid, 2, 1, width = 1.98)
  }
  grDevices::pdf(path, width = device_width, height = 8.75, pointsize = 11,
                 onefile = TRUE, useDingbats = FALSE, title = paste("Slider", label, "multi-tissue candidates"))
  on.exit(grDevices::dev.off())
  header("Shared SNPs with evidence for nonzero delta", paste(nrow(r), "candidates"), 1)
  txt(.38, 7.60, sprintf("Same gene and SNP in a CS with minimum |r| > %.2f and SNP lfsr < 0.05 in at least two tissues.", purity), 1.08)
  txt(.38, 7.31, sprintf("%d candidates are high-PIP leads in at least two qualifying tissues with converged fits.", sum(r$strong_example)), 1.06, green, 2)
  grd(7.06)
  txt(.40, 6.84, "Rank", .88, mid, 2)
  txt(1.07, 6.84, "Gene", .88, mid, 2)
  txt(2.69, 6.84, "Variant", .88, mid, 2)
  at <- c(6.05, 6.95, 7.80, 8.71, 9.63, 10.36, 10.98)
  txt(at, 6.84, c("Tissues", "Strong", "Lead", "+ / -", "Min PIP", "Max lfsr", "Page"), .85, mid, 2, .5)
  grd(6.66)
  if (!nrow(r)) {
    txt(.4, 6.25, "No gene and SNP met the multi-tissue criteria.", 1.14, mid)
  }
  for (i in seq_len(min(nrow(r), 20L))) {
    a <- r[i, ]
    y <- 6.52 - (i - 1) * .247
    if (i %% 2 == 0) rect(.37, y - .122, 11.13, y + .122, border = NA, col = pale)
    txt(.44, y, i, .93, if (a$strong_example) green else mid, 2)
    txt(1.07, y, a$gene, .94, ink, 2, width = 1.52)
    txt(2.69, y, a$snp, .93, width = 2.95)
    txt(at, y, c(a$n_tissues, a$n_converged_high_pip_lead, a$n_lead, paste(a$n_positive, a$n_negative, sep = " / "),
                 num(a$min_pip), lfsr_label(a$max_lfsr), a$profile_page), .90, adj = .5)
  }
  grd(1.54)
  txt(.38, 1.33, "The table shows up to 20 candidates. The following pages cover every ranked gene and SNP.", .96, ink, 2)
  txt(.38, 1.06, "Strong counts converged qualifying tissues where this SNP leads the selected CS with PIP >= 0.50. Lead counts all qualifying leads.", .92, mid)
  txt(.38, .81, "Ranking favours more strong leads, then more high-PIP leads, more leads, more tissues, higher minimum PIP and lower maximum lfsr.", .92, mid)
  txt(.38, .56, "Signs refer to the side of zero with more posterior mass. A mixed direction is allowed. Counts and PIP ranges use qualifying tissues only.", .92, mid)
  txt(.38, .30, "These descriptive candidates come from separate tissue fits. Shared association may reflect LD and does not establish causality.", .94, mid)
  for (i in seq_len(nrow(r))) {
    a <- r[i, ]
    ii <- x$profiles[[as.character(i)]]
    sections <- split(ii, ceiling(seq_along(ii) / 27))
    for (part in seq_along(sections)) {
      z <- x$rows[sections[[part]], , drop = FALSE]
      header(paste(a$gene, a$snp, sep = "    /    "), paste("Rank", i, "of", nrow(r)), a$profile_page + part - 1L)
      txt(.38, 7.60, sprintf("Qualifying tissues    %d total     /     %d positive     /     %d negative     /     %d as lead     /     %d as converged lead with PIP >= 0.50",
                             a$n_tissues, a$n_positive, a$n_negative, a$n_lead, a$n_converged_high_pip_lead), 1.04, ink, 2)
      txt(.38, 7.30, sprintf("Membership in a CS with minimum |r| > %.2f. Colour marks unforced SNP estimates with lfsr < 0.05.", purity), 1, mid)
      grd(7.08)
      txt(.40, 6.87, "Tissue", .88, mid, 2)
      xaxis <- function(v) 4.53 + 1.66 * v
      tick <- seq(-1, 1, .5)
      txt(xaxis(tick), 6.87, sprintf("%.1f", tick), .86, mid, 2, .5)
      at <- c(6.70, 7.40, 8.16, 8.97, 9.75, 10.72)
      txt(at, 6.87, c("Mean", "PIP", "lfsr", "Lead", "Min |r|", "Fit"), .90, mid, 2, .5)
      grd(6.70)
      gt <- as.matrix(z[c("n0", "n1", "n2")])
      genotype_panel <- nrow(z) <= 10 && all(is.finite(gt)) && all(gt >= 0) && all(rowSums(gt) > 0)
      step <- if (genotype_panel) min(.52, 2.16 / nrow(z)) else min(.44, 5.10 / nrow(z))
      y <- 6.69 - step * (seq_len(nrow(z)) - .5)
      for (k in which(seq_along(y) %% 2 == 0))
        rect(.37, y[k] - step/2, 11.13, y[k] + step/2, border = NA, col = pale)
      segments(xaxis(tick), 6.69, xaxis(tick), min(y) - step/2, col = c("#DAE1E5", "#DAE1E5", "#768A96", "#DAE1E5", "#DAE1E5"),
               lty = c(1, 1, 2, 1, 1))
      for (k in seq_len(nrow(z))) {
        b <- z[k, ]
        col <- if (!b$qualifies) mute else if (b$direction == "negative") purple else green
        txt(.40, y[k], b$tissue, .92, if (b$qualifies) ink else mute, if (b$qualifies) 2 else 1, width = 2.28)
        if (b$status == "ok") {
          segments(xaxis(b$delta_lo), y[k], xaxis(b$delta_hi), y[k], col = col, lwd = 1.65)
          points(xaxis(b$delta_mean), y[k], pch = if (b$lead) 18 else 16, cex = if (b$lead) 1.1 else .78, col = col)
        } else {
          txt(4.53, y[k], if (b$status == "forced_delta_zero") "Forced zero" else "No mass", .82, mute, adj = .5)
        }
        txt(at[1], y[k], num(b$delta_mean, 3), .90, col, 2, .5)
        txt(at[2:6], y[k], c(num(b$pip, 3), lfsr_label(b$lfsr), if (b$lead) "Yes" else "No",
                             num(b$purity, 3), if (b$converged) "OK" else "Check"), .88, if (b$qualifies) ink else mute, adj = .5)
      }
      if (genotype_panel) {
        grd(4.36)
        txt(.38, 4.10, "Genotype support", 1.08, ink, 2)
        txt(2.87, 4.10, "Observed genotype proportions", .93, mid, 2)
        cols <- c("#22567B", "#5A9DA7", "#AC6A23")
        at <- c(7.20, 8.20, 9.20, 10.57)
        txt(at, 4.10, c("G = 0", "G = 1", "G = 2", "Total"), .94, c(cols, mid), 2, .5)
        grd(3.90)
        st <- min(.49, 2.33 / nrow(z))
        for (k in seq_len(nrow(z))) {
          yy <- 3.90 - st * (k - .5)
          txt(.40, yy, z$tissue[k], .92, ink, 1, width = 2.28)
          xx <- 2.87 + 3.32 * c(0, cumsum(gt[k, ]) / sum(gt[k, ]))
          rect(xx[1:3], yy - .072, xx[2:4], yy + .072, col = cols, border = NA)
          txt(at, yy, c(gt[k, ], sum(gt[k, ])), .93, c(cols, mid), 2, .5)
        }
      }
      grd(1.46)
      txt(.38, 1.22, "Posterior delta   /   mean and 95% equal-tailed credible interval conditional on the SNP and selected component", 1, ink, 2)
      txt(.38, .96, "Green indicates positive and purple negative sign support. Grey shows other high-purity memberships. Diamonds denote leads.", .93, mid)
      txt(.38, .71, "For overlapping CSs, the component with highest SNP alpha wins. Fit marked Check indicates convergence was not confirmed.", .93, mid)
      txt(.38, .46, "The lfsr includes all posterior mass at zero plus the smaller of the two sign probabilities.", .93, mid)
      txt(.38, .21, "SNP lfsr concerns the sign of delta conditional on inclusion. PIP describes inclusion support and can be low even when lfsr is small.", .93, mid)
    }
  }
}

mt_report <- function(rows, method, out, purity = 0.5) {
  if (NROW(rows) && any(!is.finite(rows$purity) | rows$purity <= purity))
    stop("A multi-tissue membership failed the declared purity rule.")
  if (NROW(rows)) rows$method <- method
  x <- mt_rank(rows)
  x$ranked$method <- rep(method, nrow(x$ranked))
  x$rows$method <- rep(method, nrow(x$rows))
  selected <- x$rows[x$rows$qualifies & !is.na(x$rows$rank), , drop = FALSE]
  sem_write(x$ranked, file.path(out, "ranked_candidates.csv"))
  sem_write(selected, file.path(out, "candidate_tissues.csv"))
  sem_write(x$rows, file.path(out, "high_purity_members.csv"))
  sem_atomic_write(file.path(out, "tissue_profiles.pdf"), function(tmp) mt_pdf(x, method, tmp, purity))
  invisible(list(ranked = x$ranked, rows = selected))
}
