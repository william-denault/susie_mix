# One region per id in each prior, arm and replicate block. Run after combining
# all simulation batches. Percentages and their Monte Carlo SEs use 0-100 units.
direction_summary <- function(fits, leads, out) {
  f <- as.data.frame(fits)
  key <- function(x) paste(x$block, x$id, x$prior, x$arm, sep = "\r")
  stopifnot(nrow(f) > 0, !anyNA(f[c("block","id","prior","arm","status")]),
            !anyDuplicated(key(f)))
  f$ok <- f$status == "ok"
  # Count each estimable CS lead. A fit with multiple calls counts just once
  # in call_fit_pct. A zero estimate contributes no sign to concordance.
  if (!NROW(leads)) leads <- data.frame(beta = numeric(), delta = numeric(),
      lfsr = numeric(), joint = numeric(), causal_lead = logical())
  j <- if (NROW(leads)) match(key(leads), key(f)) else integer()
  stopifnot(!anyNA(j), all(f$ok[j]), all(is.finite(leads$lfsr)),
            all(is.finite(leads$beta)), all(is.finite(leads$delta)))
  count <- function(test) tabulate(j[which(test)], nbins = nrow(f))
  hit <- leads$lfsr < .05
  signed <- leads$beta != 0 & leads$delta != 0
  same <- signed & sign(leads$beta) == sign(leads$delta)
  f$n_leads <- tabulate(j, nbins = nrow(f))
  f$n_signed <- count(signed)
  f$n_same <- count(same)
  f$n_calls <- count(hit)
  f$n_signed_calls <- count(hit & signed)
  f$n_same_calls <- count(hit & same)
  f$n_causal_calls <- count(hit & leads$causal_lead)
  f$n_joint <- count(hit & is.finite(leads$joint))
  f$n_above <- count(hit & is.finite(leads$joint) & leads$joint > 0)
  f$n_called_fits <- as.integer(f$n_calls > 0)

  # Each column is a ratio of totals. Sum numerator and denominator first
  # within blocks, retaining the paired +/- simulations and all scenarios.
  # The last column uses the joint posterior mean, a separate diagnostic.
  ratio <- function(d) {
    valid <- is.finite(d$D)
    num <- with(d, cbind(call_fit_pct = n_called_fits, call_pct = n_calls,
                         same_pct = n_same, called_same_pct = n_same_calls,
                         called_joint_positive_pct = n_above)) * 100
    num <- cbind(num, mean_D = ifelse(valid, d$D, 0))
    den <- with(d, cbind(ok, n_leads, n_signed, n_signed_calls, n_joint, valid))
    u <- rowsum(num, d$block)
    v <- rowsum(den, d$block)
    n <- colSums(v)
    estimate <- colSums(u) / ifelse(n > 0, n, NA_real_)
    influence <- sweep(u - sweep(v, 2, estimate, "*"), 2, n, "/")
    influence[, colSums(v > 0) < 2L] <- NA_real_
    list(value = estimate, influence = influence, denominator = n)
  }
  mcse <- function(influence) {
    b <- nrow(influence)
    if (b < 2L) return(setNames(rep(NA_real_, ncol(influence)), colnames(influence)))
    sqrt(b / (b - 1) * colSums(influence^2))
  }
  summarise <- function(x, by = character()) {
    cols <- c("prior","arm",by)
    parts <- split(seq_len(nrow(x)), x[cols], drop = TRUE)
    do.call(rbind, lapply(parts, function(i) {
      d <- x[i, , drop = FALSE]
      r <- ratio(d)
      totals <- colSums(d[c("n_leads","n_signed","n_same","n_calls","n_signed_calls",
                           "n_same_calls","n_causal_calls","n_called_fits")])
      se <- setNames(mcse(r$influence), paste0(names(r$value), "_mcse"))
      data.frame(d[1, cols, drop = FALSE], n_blocks = nrow(r$influence), n_fits = nrow(d),
                 n_ok = sum(d$ok), n_cs = sum(d$n_cs[d$ok]), n_D = sum(is.finite(d$D)),
                 n_split_zero = sum(d$split_zero, na.rm = TRUE),
                 as.list(c(totals, r$value, se)), row.names = NULL)
    }))
  }
  # Compare arms on identical successful regions. Each arm selects its own
  # calls. Subtract the block influences before computing the paired SE.
  paired <- list()
  for (p in unique(as.character(f$prior))) {
    d <- f[f$prior == p & f$ok, , drop = FALSE]
    for (pair in list(c("gtex","raw"), c("tie_safe","gtex"))) {
      a <- d[d$arm == pair[1], , drop = FALSE]
      b <- d[d$arm == pair[2], , drop = FALSE]
      if (!nrow(a) || !nrow(b)) next
      id <- function(x) paste(x$block, x$id, sep = "\r")
      i <- match(id(a), id(b))
      if (!any(!is.na(i))) next
      x <- ratio(a[!is.na(i), , drop = FALSE])
      y <- ratio(b[i[!is.na(i)], , drop = FALSE])
      paired[[length(paired)+1L]] <- data.frame(
        prior = p, arm = pair[1], reference = pair[2], n_pairs = sum(!is.na(i)),
        n_blocks = nrow(x$influence), metric = names(x$value),
        denominator = x$denominator, reference_denominator = y$denominator,
        estimate = x$value, reference_estimate = y$value, difference = x$value - y$value,
        mcse = mcse(x$influence - y$influence), row.names = NULL)
    }
  }
  # Cumulative limits apply to whole gene-tissue pairs. All fits, including
  # controls without a measured zero fraction, are reported in pooled.
  zero <- lapply(c(1,.5,.2,.05,0), function(limit) {
    d <- f[which(f$zero_fraction <= limit), , drop = FALSE]
    if (nrow(d)) data.frame(max_zero = limit, summarise(d))
  })
  bind <- function(parts) {
    ans <- do.call(rbind, parts)
    if (is.null(ans)) data.frame() else ans
  }
  result <- list(pooled = summarise(f), by_scenario = summarise(f, c("scenario","tissue")),
                 by_sign = summarise(f, "effect_sign"), by_zero = bind(zero),
                 paired = bind(paired),
                 status = aggregate(list(n = rep(1L,nrow(f))),f[c("prior","arm","status")],sum))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  for (nm in names(result))
    write.csv(result[[nm]], file.path(out, paste0(nm, ".csv")), row.names = FALSE)
  if (capabilities("png") && capabilities("cairo"))
    plot_direction_stress(result$pooled, file.path(out,"direction_summary.png"))
  invisible(result)
}

plot_direction_stress <- function(d, path) {
  labels <- c(raw = "Raw", rank1 = "One rank", gtex = "GTEx",
              tie_safe = "Ties preserved", gaussian = "Gaussian")
  d <- d[order(d$prior, match(d$arm,names(labels))),]
  method <- ifelse(d$prior=="npmle","NPMLE","Unimodal")
  arm <- labels[as.character(d$arm)]
  png(path, width = 11, height = 1.5 + .36*nrow(d), units = "in", res = 160,
      type = "cairo", pointsize = 10)
  on.exit(dev.off())
  par(mfrow = c(1,2), mar = c(3,14,2,2), mgp = c(1.6,.4,0), tcl = -.2,
      las = 1, fg = "#123448", col.axis = "#123448", col.main = "#123448")
  y <- rev(seq_len(nrow(d)))
  for (m in c("call_fit_pct","called_same_pct")) {
    rate <- d[[m]]
    first <- m == "call_fit_pct"
    n <- if (first) d$n_ok else d$n_signed_calls
    hi <- if (first) min(100,max(1,pretty(c(0,rate[is.finite(rate)])))) else 100
    plot(NA, xlim = c(0,hi), ylim = c(.5,nrow(d)+.5), xlab = "Percent", ylab = "",
         axes = FALSE, main = if (first) "Fits with a call" else "Matching signs among calls")
    abline(h = y, col = "#DFE8EA")
    axis(1)
    axis(2, at = y, labels = paste(method, arm, "  n =", n), tick = FALSE, line = -.4,
         cex.axis = .9)
    points(rate,y,pch = 16,col = ifelse(d$arm == "gtex","#B44617","#046B75"),cex = 1.2)
  }
}
