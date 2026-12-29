# Summaries use the same GWAS component and the same additive CS in all
# four models. Match each alternative to additive separately, keeping the
# unfiltered and purity-filtered assignments separate throughout.
mc18_keys <- c("scope","gene","tissue","locus","trait","signal","additive_cs")

mc18_four <- function(changes, archive, threshold = .8) {
  x <- data.table::as.data.table(changes)
  x <- x[comparison == "matched" & status == "ok"]
  if (!nrow(x)) return(list())
  cols <- c("additive_lead","additive_H4","additive_top_snp","additive_top_pp")
  arm <- c("cs","lead","H4","top_snp","top_pp")
  fields <- function(m) paste0(m, "_", arm)
  keep <- c(mc18_keys, cols, fields("mix"))
  x <- x[, keep, with = FALSE]
  x[, signal := as.character(signal)]
  stopifnot(!anyDuplicated(x, by = mc18_keys), !anyNA(x[, mc18_keys, with = FALSE]))
  old <- data.table::rbindlist(lapply(unique(x$scope), function(sc) {
    z <- data.table::fread(file.path(archive, sc, "coloc_changes.csv"),
                           na.strings = "NA", colClasses = c(signal = "character"))
    z <- z[comparison == "matched" & status == "ok"]
    z[, scope := sc]
    z
  }))
  for (m in c("npmle","unimodal")) {
    sel <- c(mc18_keys, cols, fields("slider"))
    d <- old[method == m, sel, with = FALSE]
    stopifnot(!anyDuplicated(d, by = mc18_keys))
    data.table::setnames(d, c(cols, fields("slider")), c(paste0("old_",cols), fields(m)))
    x <- merge(x, d, by = mc18_keys, all.x = TRUE, sort = FALSE)
    # The shared anchor is recalculated from the original baseline in the
    # MIX run. Fail rather than combine incompatible GWAS runs or priors.
    ok <- !is.na(x$old_additive_H4)
    same <- function(a,b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)
    if (!all(same(x$old_additive_lead, x$additive_lead)[ok]) ||
        !all(same(x$old_additive_top_snp, x$additive_top_snp)[ok]) ||
        !all(abs(x$old_additive_H4[ok] - x$additive_H4[ok]) < 1e-8) ||
        !all(abs(x$old_additive_top_pp[ok] - x$additive_top_pp[ok]) < 1e-8))
      stop("Replayed additive colocalization disagrees with archived ", m, " comparison")
    x[, (paste0("old_",cols)) := NULL]
  }
  support <- x[, .(assessed_mix = .N, also_npmle = sum(!is.na(npmle_H4)),
                   also_unimodal = sum(!is.na(unimodal_H4)),
                   all_four = sum(!is.na(npmle_H4) & !is.na(unimodal_H4))), by = .(scope, trait)]
  out <- list(four_model_support = support)
  x <- x[!is.na(npmle_H4) & !is.na(unimodal_H4)]
  if (!nrow(x)) return(out)
  x[, all_supported := pmin(additive_H4, mix_H4, npmle_H4, unimodal_H4) >= threshold]
  x[, all_unique := !is.na(additive_top_snp) & !is.na(mix_top_snp) &
                      !is.na(npmle_top_snp) & !is.na(unimodal_top_snp)]
  contrasts <- combn(c("additive","mix","npmle","unimodal"), 2, simplify = FALSE)
  # Both pairwise and all-four denominators are shown. Ties in either
  # winner stay out of the corresponding switch denominator.
  summary <- data.table::rbindlist(lapply(contrasts, function(pair) {
    a <- pair[1]
    b <- pair[2]
    left <- x[[paste0(a, "_H4")]]
    right <- x[[paste0(b, "_H4")]]
    switched <- x[[paste0(a, "_top_snp")]] != x[[paste0(b, "_top_snp")]]
    z <- data.table::data.table(scope = x$scope, trait = x$trait, locus = x$locus,
      left = left, right = right, switched = switched,
      pair_ok = pmin(left,right) >= threshold & !is.na(switched),
      all_ok = x$all_supported & x$all_unique)
    measure <- function(t) t[, .(reference = a, alternative = b, threshold = threshold,
       comparisons = .N, loci = data.table::uniqueN(locus),
       mean_H4_reference = mean(left), mean_H4_alternative = mean(right),
       mean_delta_H4 = mean(right-left), gain = sum(left < threshold & right >= threshold),
       loss = sum(left >= threshold & right < threshold),
       pair_supported = sum(pmin(left, right) >= threshold),
       pair_supported_unique = sum(pair_ok), pair_switches = sum(switched[pair_ok]),
       pair_switch_pct = if (any(pair_ok)) 100*mean(switched[pair_ok]) else NA_real_,
       all_supported_unique = sum(all_ok), all_switches = sum(switched[all_ok]),
       all_switch_pct = if (any(all_ok)) 100*mean(switched[all_ok]) else NA_real_),
       by = .(scope, trait)]
    by_trait <- measure(z)
    z[, trait := "all"]
    data.table::rbindlist(list(by_trait, measure(z)))
  }))
  out$four_model_matched <- x
  out$four_model_summary <- summary
  out$four_model_switches <- x[all_supported & all_unique &
    (additive_top_snp != mix_top_snp | additive_top_snp != npmle_top_snp |
     additive_top_snp != unimodal_top_snp)]
  out
}

mc18_summary <- function(rows, out, archive = NULL, config = list()) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  tab <- function(x) data.table::as.data.table(x)
  results <- list(regions = tab(rows$regions))
  if (NROW(rows$coloc_pairs)) {
    p <- results$coloc_pairs <- tab(rows$coloc_pairs)
    ch <- tab(rows$coloc_changes)
    if (nrow(ch)) results$coloc_changes <- ch
    stopifnot(all((p$status == "ok") == is.finite(p$H4)),
              all(p$method == "mix"), all(p$model %in% c("additive","mix")))
    results$bf_audit <- p[, .(comparisons = .N), by = .(scope, model, lbf_status, status)]
    # Use the same overlapping subgroups and thresholds as the Slider report.
    sub <- lapply(unique(p$scope), function(sc) {
      y <- if (nrow(ch)) ch[scope == sc] else NULL
      # fc_summarize also sorts switches by the smaller of the two H4s.
      if (NROW(y)) y[, ':='(slider_class=mix_class, slider_H4=mix_H4)]
      ans <- fc_summarize(list(coloc_pairs = p[scope == sc], coloc_changes = y), config)
      if (!is.null(ans$coloc_switches)) {
        stopifnot(nrow(ans$coloc_switches)==sum(y$switched,na.rm=TRUE))
        ans$coloc_switches[, c("slider_class","slider_H4") := NULL]
      }
      lapply(ans, function(t) { t[, scope := sc]; t })
    })
    for (s in unique(unlist(lapply(sub, names))))
      results[[s]] <- data.table::rbindlist(lapply(sub, "[[", s))
    if (!is.null(archive) && nrow(ch))
      results <- c(results, mc18_four(ch, archive, fc_settings(config)$h4_threshold))
  }
  for (s in names(results)) data.table::fwrite(results[[s]], file.path(out, paste0(s, ".csv")),
                                               na = "NA", quote = "auto")
  invisible(results)
}
