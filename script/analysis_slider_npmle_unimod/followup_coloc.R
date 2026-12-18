# Each CS is the index of one fitted component. All tested SNPs contribute
# to its Bayes factors. No thresholding on PIPs, leads or CS membership.
fc_settings <- function(config) {
  defaults <- list(min_mass = .9, min_snps = 100L, p1 = 1e-4, p2 = 1e-4,
                   p12 = 1e-5, h4_threshold = .8)
  keys <- intersect(names(config), names(defaults))
  defaults[keys] <- config[keys]
  if (!all(vapply(defaults, function(x) is.numeric(x) && length(x) == 1L &&
                  is.finite(x) && x > 0, logical(1))) ||
      defaults$min_snps < 2 || defaults$min_snps != floor(defaults$min_snps) ||
      defaults$min_mass > 1 || defaults$h4_threshold > 1 ||
      defaults$p12 > min(defaults$p1, defaults$p2) ||
      max(defaults$p1, defaults$p2) * defaults$min_snps >= 1)
    stop("Invalid coloc priors, coverage or H4 threshold")
  defaults
}

fc_lse <- function(x) {
  if (!length(x)) return(-Inf)
  m <- max(x)
  m + log(sum(exp(x - m)))
}

# GWAS evidence is fixed across tissues, models and Slider priors. Retain the
# full GWAS normalization even if only a subset of SNPs occurs in a QTL fit.
fc_prepare_gwas <- function(gwas) {
  stopifnot(all(c("trait", "signal", "snp", "lbf") %in% names(gwas)))
  if (length(unique(gwas$gene)) > 1L) stop("Supply one GWAS region per gene")
  if (!is.numeric(gwas$lbf) || any(!is.finite(gwas$lbf)) ||
      anyNA(gwas$snp) || anyNA(gwas$trait) || anyNA(gwas$signal) ||
      any(!nzchar(gwas$snp)) || any(!nzchar(gwas$trait)) || any(!nzchar(gwas$signal)))
    stop("Invalid GWAS identifiers or log BFs")
  groups <- split(seq_len(nrow(gwas)), list(match(gwas$trait, unique(gwas$trait)),
                  match(gwas$signal, unique(gwas$signal))), drop = TRUE)
  signals <- lapply(groups, function(i) {
    snp <- as.character(gwas$snp[i])
    reverse <- as.character(gwas$snp_reverse[i])
    if (anyDuplicated(c(snp, reverse[!is.na(reverse)])))
      stop("Duplicate GWAS SNP within trait and signal")
    list(trait = as.character(gwas$trait[i[1]]), signal = as.character(gwas$signal[i[1]]),
         snp = snp, reverse = if (any(!is.na(reverse))) reverse else NULL,
         lbf = gwas$lbf[i], total = fc_lse(gwas$lbf[i]))
  })
  structure(signals, class = "fc_gwas", gene = as.character(unique(gwas$gene)))
}

fc_overlap <- function(g, i, keep) {
  b <- g$lbf[keep]
  total <- fc_lse(b)
  # For H3 use sum_i BF1_i * sum_{j != i} BF2_j. Directly subtracting
  # the shared term from the product of sums loses precision at sharp peaks.
  others <- numeric()
  if (length(b) > 1L) {
    k <- which.max(b)
    w <- exp(b - b[k])
    rest <- sum(w) - w
    rest[k] <- 1
    others <- log(rest) + b[k]
    others[k] <- fc_lse(b[-k])
  }
  list(index = i[keep], b = b, others = others, total = total,
       mass = exp(total - g$total))
}

# Exact five-configuration weights in log space, with per-variant priors.
fc_posterior <- function(a, total, overlap, p) {
  joint <- a + overlap$b
  log_shared <- fc_lse(joint)
  weights <- c(0, log(p$p1) + total, log(p$p2) + overlap$total,
               log(p$p1) + log(p$p2) + fc_lse(a + overlap$others),
               log(p$p12) + log_shared)
  pp <- exp(weights - fc_lse(weights))
  top <- which.max(joint)
  tied <- sum(joint >= joint[top] - 1e-10)
  runner_up <- max(joint[-top])
  list(pp = pp, snp_pp = exp(joint - log_shared),
       top = if (tied == 1L) top else NA_integer_, n_top = tied,
       top_pp = exp(joint[top] - log_shared), runner_up_pp = exp(runner_up - log_shared))
}

fc_component <- function(region, k, full, overlap, p) {
  i <- overlap$index
  a <- region$lbf[k, i]
  total <- if (is.finite(full)) fc_lse(a) else NA_real_
  native <- sum(region$alpha[k, i])
  uniform <- exp(total - full)
  status <- if (!is.finite(full)) "missing_eqtl_lbf" else
    if (length(i) < p$min_snps) "insufficient_snps" else
    if (length(i) * max(p$p1, p$p2) >= 1) "prior_too_large_for_region" else
    if (overlap$mass < p$min_mass - 1e-10) "low_gwas_mass" else
    if (min(native, uniform) < p$min_mass - 1e-10) "low_eqtl_mass" else "ok"
  post <- if (status == "ok") fc_posterior(a, total, overlap, p) else
    list(pp = rep(NA_real_, 5L), snp_pp = NA_real_, top = NA_integer_,
         n_top = NA_integer_, top_pp = NA_real_, runner_up_pp = NA_real_)
  lead <- region$signals$lead_snp[k]
  tied <- isTRUE(region$signals$lead_tied[k])
  lead_index <- if (tied) NA_integer_ else match(match(lead, region$snps), i)
  row <- list(status = status, n_common = length(i), alpha_mass = native,
              eqtl_bf_mass = uniform, gwas_bf_mass = overlap$mass,
              lead_in_common = if (tied) NA else !is.na(lead_index), lead_pp = post$snp_pp[lead_index],
              H0 = post$pp[1], H1 = post$pp[2], H2 = post$pp[3],
              H3 = post$pp[4], H4 = post$pp[5], top_snp = region$snps[i[post$top]],
              top_pp = post$top_pp, n_top = post$n_top, runner_up_pp = post$runner_up_pp)
  list(row = row, snp_pp = post$snp_pp, top = post$top)
}

fc_contrast <- function(cs, results, a, s, comparison, threshold) {
  x <- results[[a]]
  y <- results[[s]]
  r <- x$row
  t <- y$row
  ok <- r$status == "ok" && t$status == "ok"
  tied_lead <- any(cs$lead_tied[c(a, s)])
  both <- ok && r$H4 >= threshold && t$H4 >= threshold
  switched <- r$top_snp != t$top_snp
  transition <- if (!ok) "unassessed" else if (both) "both" else
    if (t$H4 >= threshold) "gain" else if (r$H4 >= threshold) "loss" else "neither"
  list(comparison = comparison, status = if (ok) "ok" else "filtered_component",
       additive_cs = cs$cs[a], slider_cs = cs$cs[s], additive_class = cs$class[a],
       slider_class = cs$class[s], same_pair = !anyNA(cs$pair[c(a, s)]) && cs$pair[a] == cs$pair[s],
       additional = cs$additional[s], clean_additional = cs$clean_additional[s],
       additive_lead = cs$lead_snp[a], slider_lead = cs$lead_snp[s],
       changed_lead = if (tied_lead) NA else cs$lead_snp[a] != cs$lead_snp[s],
       additive_H4 = r$H4, slider_H4 = t$H4, delta_H4 = t$H4 - r$H4,
       transition = transition, additive_top_snp = r$top_snp, slider_top_snp = t$top_snp,
       additive_top_pp = r$top_pp, slider_top_pp = t$top_pp,
       slider_top_pp_under_additive = if (ok) x$snp_pp[y$top] else NA_real_,
       additive_top_pp_under_slider = if (ok) y$snp_pp[x$top] else NA_real_,
       switched = switched, supported_switch = if (ok) both && switched else NA,
       follows_both_leads = if (tied_lead || is.na(switched)) NA else
         r$top_snp == cs$lead_snp[a] && t$top_snp == cs$lead_snp[s])
}

fc_analyze <- function(region, gwas, config = list()) {
  cs <- region$signals
  if (!nrow(cs)) return(list())
  p <- fc_settings(config)
  if (!inherits(gwas, "fc_gwas")) gwas <- fc_prepare_gwas(gwas)
  if (length(attr(gwas, "gene")) && attr(gwas, "gene") != region$gene)
    stop("GWAS and eQTL genes disagree")
  if (!length(gwas)) return(list())
  idx <- seq_len(nrow(cs))
  add <- which(cs$model == "additive")
  slider <- which(cs$model == "slider")
  paired <- slider[!is.na(cs$pair[slider])]
  partners <- add[match(cs$pair[paired], cs$pair[add])]
  can_compare <- length(add) && length(slider) && !any(cs$class == "unpaired")
  complete <- all(region$tested)
  if (!complete && (can_compare || length(paired)))
    stop("Paired coloc requires identical eQTL SNP universes")
  full <- vapply(idx, function(k) {
    a <- region$lbf[k, region$tested[k, ]]
    if (all(is.finite(a))) fc_lse(a) else NA_real_
  }, numeric(1))
  prefix <- region[c("gene", "tissue", "method", "locus")]
  info <- lapply(idx, function(k) lapply(cs, `[`, k))
  pairs <- changes <- list()
  for (g in gwas) {
    key <- c(prefix, list(trait = g$trait, signal = g$signal))
    i <- match(g$snp, region$snps)
    # Only previously harmonized legacy effect/other-allele inputs permit
    # reverse order. Drop both-order matches from the numerator only.
    if (length(g$reverse)) {
      j <- match(g$reverse, region$snps)
      ambiguous <- !is.na(i) & !is.na(j)
      i[is.na(i)] <- j[is.na(i)]
      i[ambiguous] <- NA_integer_
    }
    if (complete) common <- fc_overlap(g, i, !is.na(i))
    results <- lapply(idx, function(k) {
      ov <- if (complete) common else fc_overlap(g, i, !is.na(i) & region$tested[k, i])
      fc_component(region, k, full[k], ov, p)
    })
    for (k in idx)
      pairs[[length(pairs) + 1L]] <- c(key, info[[k]], results[[k]]$row)
    for (k in seq_along(paired))
      changes[[length(changes) + 1L]] <- c(key, fc_contrast(cs, results, partners[k],
                   paired[k], "matched", p$h4_threshold))
    # This second, explicitly descriptive comparison can capture a different
    # signal winning under Slider. Never match disjoint CSs as the same effect.
    if (can_compare) {
      h <- vapply(results, function(r) r$row$H4, numeric(1))
      best <- function(ids) ids[which(h[ids] >= max(h[ids]) - 1e-12)]
      a <- best(add)
      s <- best(slider)
      if (anyNA(h) || length(a) != 1L || length(s) != 1L) {
        template <- fc_contrast(cs, results, add[1], slider[1], "best_per_gwas_signal", p$h4_threshold)
        contrast <- lapply(template, `[`, NA_integer_)
        contrast$comparison <- "best_per_gwas_signal"
        contrast$status <- if (anyNA(h)) "filtered_component" else "tied_components"
        contrast$transition <- "unassessed"
      } else contrast <- fc_contrast(cs, results, a, s, "best_per_gwas_signal", p$h4_threshold)
      changes[[length(changes) + 1L]] <- c(key, contrast)
    }
  }
  out <- list(coloc_pairs = data.table::rbindlist(pairs))
  if (length(changes)) out$coloc_changes <- data.table::rbindlist(changes)
  out
}

# A summary row counts CS x GWAS signal comparisons. Subgroups overlap
# deliberately. Keep matched effects and best-signal rankings separate.
fc_groups <- function(x, summarise) {
  groups <- list(summarise(x, rep("all", nrow(x))), summarise(x, x$class))
  labels <- list(additional = x$additional, clean_additional = x$clean_additional,
                 extra_disjoint = x$clean_additional & x$class == "non_overlapping",
                 shared_changed_lead = x$class == "shared" & x$changed_lead,
                 shared_same_lead = x$class == "shared" & !x$changed_lead)
  if ("model" %in% names(x)) {
    labels$comparable <- x$class != "unpaired"
    labels$any_overlap <- x$class %in% c("shared", "unmatched_overlap")
  }
  for (nm in names(labels)) {
    i <- which(labels[[nm]])
    if (length(i)) groups[[nm]] <- summarise(x[i], rep(nm, length(i)))
  }
  data.table::rbindlist(groups)
}

fc_summarize <- function(tables, config = list()) {
  p <- fc_settings(config)
  x <- tables$coloc_pairs
  if (!NROW(x)) return(list())
  subset_table <- function(z, cols) data.table::as.data.table(
    if (data.table::is.data.table(z)) z[, cols, with = FALSE] else z[cols])
  cols <- c("method", "trait", "additional", "clean_additional", "changed_lead", "status")
  x <- subset_table(x, c(cols, "model", "class", "H4"))
  audit <- x[, list(n = .N), by = list(method, trait, model, class, status)]
  signals <- fc_groups(x, function(z, strata) {
    z[, list(n = .N, assessed = sum(status == "ok"),
             supported = sum(H4 >= p$h4_threshold, na.rm = TRUE),
             mean_H4 = if (all(is.na(H4))) NA_real_ else mean(H4, na.rm = TRUE)),
      by = list(method, trait, model, group = strata)]
  })
  out <- list(coloc_audit = audit, coloc_summary = signals)
  y <- tables$coloc_changes
  if (!NROW(y)) return(out)
  changed <- subset_table(y, c(cols, "comparison", "slider_class", "delta_H4",
                                "switched", "transition", "supported_switch", "same_pair"))
  # A changed component in the descriptive best-signal analysis does not
  # establish a lead change within a matched signal.
  changed$class <- ifelse(is.na(changed$slider_class), "unassessed", changed$slider_class)
  changed$changed_lead[which(!changed$same_pair)] <- NA
  out$coloc_change_summary <- fc_groups(changed, function(z, strata) {
    z[, list(n = .N, assessed = sum(status == "ok"),
             increased = sum(delta_H4 > 0, na.rm = TRUE), decreased = sum(delta_H4 < 0, na.rm = TRUE),
             mean_delta_H4 = if (all(is.na(delta_H4))) NA_real_ else mean(delta_H4, na.rm = TRUE),
             gain = sum(transition == "gain"), loss = sum(transition == "loss"),
             both_supported = sum(transition == "both"),
             unique_tops = sum(!is.na(switched)), switches = sum(switched, na.rm = TRUE),
             supported_unique_tops = sum(transition == "both" & !is.na(switched)),
             supported_switches = sum(supported_switch, na.rm = TRUE)),
      by = list(method, trait, comparison, group = strata)]
  })
  i <- which(y$switched)
  i <- i[order(pmin(y$additive_H4[i], y$slider_H4[i]), decreasing = TRUE)]
  out$coloc_switches <- if (data.table::is.data.table(y)) y[i] else y[i, , drop = FALSE]
  out
}
