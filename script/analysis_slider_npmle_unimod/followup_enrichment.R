# Full component posteriors and annotation vectors use the same variant order.
# Score the whole tested window. CS membership is used only to define signals.
fe_analyze <- function(region, annotations, config = list()) {
  s <- as.data.frame(region$signals)
  if (!nrow(s) || !length(annotations)) return(list())
  cutoff <- config$min_annotation_mass
  if (is.null(cutoff)) cutoff <- 0.8
  if (length(cutoff) != 1L || !is.finite(cutoff) || cutoff < 0 || cutoff > 1)
    stop("min_annotation_mass must be in [0, 1].")
  valid <- function(a) (is.numeric(a) || is.logical(a)) && is.null(dim(a)) &&
    length(a) == length(region$snps) && !any(is.infinite(a))
  if (is.null(names(annotations)) || anyNA(names(annotations)) ||
      any(!nzchar(names(annotations))) || anyDuplicated(names(annotations)) ||
      !all(vapply(annotations, valid, logical(1))))
    stop("Expected unique annotation names and one finite score or NA per SNP.")
  alpha <- region$alpha
  tested <- region$tested
  lead <- match(s$lead_snp, region$snps)
  stopifnot(identical(dim(alpha), c(nrow(s), length(region$snps))),
            identical(dim(tested), dim(alpha)), !anyNA(tested), !anyNA(lead),
            all(tested[cbind(seq_len(nrow(s)), lead)]))
  if (!all(tested)) alpha[!tested] <- 0
  if (any(!is.finite(alpha)) || any(alpha < 0) || any(abs(rowSums(alpha) - 1) > 1e-6))
    stop("Expected normalized full component alpha on tested SNPs.")

  a <- do.call(cbind, annotations)
  known <- !is.na(a)
  lead_score <- a[lead, , drop = FALSE]
  if (!is.null(s$lead_tied)) lead_score[which(s$lead_tied), ] <- NA_real_
  a[!known] <- 0  # numerator only, missing values are excluded from both denominators
  binary <- colSums(a != 0 & a != 1) == 0
  if (any(!binary & names(annotations) %in% config$binary_annotations))
    stop("A declared binary annotation contains values other than 0 and 1.")
  n_tested <- rowSums(tested)
  n_known <- tested %*% known
  background <- (tested %*% a) / n_known
  background[n_known == 0] <- NA_real_
  mass <- alpha %*% known
  full <- alpha %*% a
  score <- full / mass
  score[mass <= 0 | mass + 1e-12 < cutoff] <- NA_real_
  full[n_known != n_tested] <- NA_real_

  i <- rep(seq_len(nrow(s)), times = ncol(a))
  d <- data.frame(method = region$method, gene = region$gene, tissue = region$tissue,
    locus = region$locus, s[i, , drop = FALSE],
    annotation = rep(names(annotations), each = nrow(s)),
    binary_values = rep(unname(binary), each = nrow(s)),
    n_tested = n_tested[i], n_annotated = as.vector(n_known),
    mass = as.vector(mass), full_A = as.vector(full), score = as.vector(score),
    background = as.vector(background), excess = as.vector(score - background),
    lead_A = as.numeric(lead_score), lead_excess = as.vector(lead_score - background),
    row.names = NULL)
  result <- list(enrichment_signals = d)

  # Each selected pair has two rows in s. Preserve this pairing separately for
  # every annotation, including annotations missing from one or both leads.
  b <- which(s$model == "slider" & s$class == "shared")
  if (!length(b)) return(result)
  j <- which(s$model == "additive" & s$class == "shared")
  if (anyNA(s$pair[c(j, b)]) || anyDuplicated(s$pair[j]) || anyDuplicated(s$pair[b]) ||
      !setequal(s$pair[j], s$pair[b])) stop("Invalid shared signal pairing.")
  j <- j[match(s$pair[b], s$pair[j])]
  offset <- rep((seq_len(ncol(a)) - 1L) * nrow(s), each = length(b))
  b <- b + offset
  j <- j + offset
  p <- d[b, c("method", "gene", "tissue", "locus", "annotation", "pair", "changed_lead", "jaccard")]
  for (field in c("cs", "lead_snp", "mass", "full_A", "score", "lead_A")) {
    p[[paste0("additive_", field)]] <- d[[field]][j]
    p[[paste0("slider_", field)]] <- d[[field]][b]
  }
  p$delta_A <- p$slider_full_A - p$additive_full_A
  p$delta_score <- p$slider_score - p$additive_score
  p$delta_lead <- p$slider_lead_A - p$additive_lead_A
  result$enrichment_pairs <- p
  result
}

# One draw samples all genomic loci with replacement. Reuse these multiplicities
# across groups so shared loci contribute jointly to both sides of a contrast.
fe_draws <- function(loci, B) {
  n <- length(loci)
  if (!B || n < 2L) return(NULL)
  z <- vapply(seq_len(B), function(i) tabulate(sample.int(n, n, replace = TRUE), n), integer(n))
  rownames(z) <- loci
  z
}

fe_group <- function(x, draws, binary = FALSE, paired = FALSE) {
  # Each estimate has its own denominator. For the fold, average the local
  # background on exactly the CSs contributing to the conditional score.
  m <- cbind(full_A = x$full_A, score = x$score, excess = x$excess,
             lead_A = x$lead_A, lead_excess = x$lead_excess,
             background = ifelse(is.na(x$score), NA_real_, x$background))
  ok <- !is.na(m)
  m[!ok] <- 0
  k <- seq_len(ncol(m))
  averages <- function(totals) {
    num <- totals[, k, drop = FALSE]
    den <- totals[, k + length(k), drop = FALSE]
    ans <- num / den
    ans[den == 0] <- NA_real_
    fold <- rep(NA_real_, nrow(ans))
    if (binary) {
      has_bg <- which(ans[, "background"] > 0)
      fold[has_bg] <- ans[has_bg, "score"] / ans[has_bg, "background"]
    }
    cbind(ans, fold = fold)
  }
  totals <- cbind(m, ok)
  by_tissue <- rowsum(totals, x$tissue)
  point <- averages(rbind(colSums(totals), by_tissue))
  counts <- function(locus, full, score, lead, mass) {
    list(n = length(locus), n_loci = data.table::uniqueN(locus),
         n_full = sum(!is.na(full)), n_score = sum(!is.na(score)), n_lead = sum(!is.na(lead)),
         loci_full = data.table::uniqueN(locus[!is.na(full)]),
         loci_score = data.table::uniqueN(locus[!is.na(score)]),
         loci_lead = data.table::uniqueN(locus[!is.na(lead)]),
         mean_mass = mean(mass),
         n_lead_gain = if (paired) sum(lead > 0, na.rm = TRUE) else NA_integer_,
         n_lead_loss = if (paired) sum(lead < 0, na.rm = TRUE) else NA_integer_,
         n_lead_equal = if (paired) sum(lead == 0, na.rm = TRUE) else NA_integer_)
  }
  pooled <- x[, counts(locus, full_A, score, lead_A, mass)]
  tissue_rows <- x[, counts(locus, full_A, score, lead_A, mass), by = tissue]
  counts_table <- data.table::rbindlist(list(
    cbind(data.table::data.table(tissue = "All tissues"), pooled),
    tissue_rows[match(rownames(by_tissue), tissue)]))
  boot <- NULL
  if (!is.null(draws)) {
    cluster <- rowsum(totals, x$locus)
    boot <- averages(crossprod(draws[rownames(cluster), , drop = FALSE], cluster))
  }
  list(point = point, counts = counts_table, boot = boot)
}

# The pooled row is first. With only one measured locus (or many invalid
# bootstrap replicates) report the point estimate without a confidence interval.
fe_intervals <- function(d, boot, metrics, other = NULL) {
  for (metric in metrics) {
    field <- switch(metric, full_A = "loci_full", lead_A = "loci_lead",
                    lead_excess = "loci_lead", "loci_score")
    ci <- c(NA_real_, NA_real_)
    if (!is.null(boot) && d[[field]][1] >= 2 &&
        (is.null(other) || other[[field]][1] >= 2)) {
      v <- boot[, metric]
      if (mean(is.finite(v)) >= 0.9)
        ci <- stats::quantile(v[is.finite(v)], c(0.025, 0.975), names = FALSE)
    }
    for (i in 1:2) {
      name <- paste0(metric, c("_low", "_high")[i])
      data.table::set(d, j = name, value = c(ci[i], rep(NA_real_, nrow(d) - 1L)))
    }
  }
  d
}

fe_contrast <- function(label, left, right = NULL) {
  paired <- is.null(right)
  if (paired) right <- left
  j <- match(left$counts$tissue, right$counts$tissue)
  i <- which(!is.na(j))
  j <- j[i]
  # For shared signals left already contains the within-pair differences.
  point <- left$point[i, , drop = FALSE]
  boot <- left$boot
  if (!paired) {
    point <- point - right$point[j, , drop = FALSE]
    if (!is.null(boot)) boot <- boot - right$boot
  }
  metrics <- c("full_A", "score", "excess", "lead_A", "lead_excess")
  d <- cbind(left$counts[i], data.table::as.data.table(point[, metrics, drop = FALSE]))
  d <- fe_intervals(d, boot, metrics, right$counts)
  d[, mean_mass := NULL]
  renamed <- c("delta_A", "delta_score", "delta_excess", "delta_lead", "delta_lead_excess")
  for (suffix in c("", "_low", "_high"))
    data.table::setnames(d, paste0(metrics, suffix), paste0(renamed, suffix))
  cols <- c("n", "n_loci", "n_full", "n_score", "n_lead", "loci_full", "loci_score", "loci_lead")
  r <- right$counts[j, cols, with = FALSE]
  data.table::setnames(r, paste0(cols, "_right"))
  data.table::setnames(d, cols, paste0(cols, "_left"))
  cbind(contrast = label, paired = paired, d, r)
}

fe_strata <- function(s, p, config) {
  draws <- fe_draws(sort(unique(as.character(s$locus))), config$bootstrap)
  binary <- if (is.null(config$binary_annotations))
    any(s$n_annotated > 0) && all(s$binary_values) else s$annotation[1] %in% config$binary_annotations
  groups <- summaries <- contrasts <- list()
  for (who in c("additive", "slider")) {
    d <- s[model == who]
    masks <- list(all = rep(TRUE, nrow(d)), comparable = d$class != "unpaired",
      any_overlap = d$degree > 0, shared = d$class == "shared",
      changed_lead = d$class == "shared" & d$changed_lead,
      same_lead = d$class == "shared" & !d$changed_lead,
      unmatched_overlap = d$class == "unmatched_overlap",
      non_overlapping = d$class == "non_overlapping",
      new = d$class == "new", lost = d$class == "lost", unpaired = d$class == "unpaired",
      additional = d$additional, clean_additional = d$clean_additional,
      extra_disjoint = d$clean_additional & d$class == "non_overlapping")
    for (stratum in names(masks)) {
      i <- which(masks[[stratum]])
      if (!length(i)) next
      z <- fe_group(d[i], draws, binary)
      key <- paste(who, stratum, sep = "_")
      groups[[key]] <- z
      out <- cbind(z$counts, data.table::as.data.table(z$point))
      out <- fe_intervals(out, z$boot, c("full_A", "score", "excess", "lead_excess", "fold"))
      out[, c("n_lead_gain", "n_lead_loss", "n_lead_equal") := NULL]
      summaries[[key]] <- cbind(model = who, stratum = stratum, binary = binary, out)
    }
  }
  if (!is.null(groups$slider_comparable) && !is.null(groups$additive_comparable))
    contrasts$all <- fe_contrast("slider_vs_additive_comparable",
                                groups$slider_comparable, groups$additive_comparable)
  if (!is.null(groups$slider_shared)) {
    for (kind in c("additional", "clean_additional", "extra_disjoint", "new", "non_overlapping", "unmatched_overlap")) {
      g <- groups[[paste0("slider_", kind)]]
      if (!is.null(g))
        contrasts[[kind]] <- fe_contrast(paste0(kind, "_vs_shared"), g, groups$slider_shared)
    }
    # In the same gene and tissue, compare disjoint extra signals with the
    # shared Slider signals there. One difference per region, even for many CSs.
    if (!is.null(groups$slider_extra_disjoint)) {
      local <- s[model == "slider" & (class == "shared" | (clean_additional & class == "non_overlapping"))]
      local <- local[, list(full_A = mean(full_A), score = mean(score), lead_A = mean(lead_A),
                            mass = mean(mass)), by = list(gene, tissue, locus, class)]
      local <- merge(local[class == "non_overlapping"], local[class == "shared"],
                     by = c("gene", "tissue", "locus"))
      if (nrow(local)) {
        delta <- local[, list(locus, tissue, full_A = full_A.x - full_A.y, score = score.x - score.y,
          excess = score.x - score.y, lead_A = lead_A.x - lead_A.y, lead_excess = lead_A.x - lead_A.y,
          background = 0, mass = pmin(mass.x, mass.y))]
        contrasts$within <- fe_contrast("extra_disjoint_vs_shared_within_region",
                                       fe_group(delta, draws, paired = TRUE))
      }
    }
  }
  if (NROW(p)) {
    # The local background cancels on a common variant set. Each difference
    # requires observations from both models, even under incomplete assays.
    changes <- p[, list(locus, tissue, changed_lead, full_A = delta_A, score = delta_score,
      excess = delta_score, lead_A = delta_lead, lead_excess = delta_lead,
      background = 0, mass = pmin(slider_mass, additive_mass))]
    masks <- list(paired_shared = rep(TRUE, nrow(p)), paired_changed_lead = p$changed_lead,
                  paired_same_lead = !p$changed_lead)
    for (kind in names(masks)) {
      i <- which(masks[[kind]])
      if (length(i))
        contrasts[[kind]] <- fe_contrast(kind, fe_group(changes[i], draws, paired = TRUE))
    }
  }
  bind <- function(x) {
    if (!length(x)) return(NULL)
    cbind(method = s$method[1], annotation = s$annotation[1], data.table::rbindlist(x))
  }
  list(summary = bind(summaries), contrasts = bind(contrasts))
}

fe_summarize <- function(tables, config = list()) {
  if (!NROW(tables$enrichment_signals)) return(list())
  if (is.null(config$bootstrap)) config$bootstrap <- 1000L
  if (is.null(config$seed)) config$seed <- 1729L
  if (length(config$bootstrap) != 1L || !is.finite(config$bootstrap) ||
      config$bootstrap < 0 || config$bootstrap != as.integer(config$bootstrap))
    stop("bootstrap must be a nonnegative integer.")
  set.seed(config$seed)
  s <- tables$enrichment_signals
  p <- tables$enrichment_pairs
  if (!data.table::is.data.table(s)) s <- data.table::as.data.table(s)
  if (!data.table::is.data.table(p)) p <- data.table::as.data.table(p)
  if (anyNA(s$locus) || any(!nzchar(as.character(s$locus)))) stop("Missing bootstrap locus.")
  if (sum(s$class == "shared") != 2 * nrow(p))
    stop("Incomplete annotation pair table for the shared signals.")
  keys <- unique(s[, list(method, annotation)])[order(method, annotation)]
  out <- lapply(seq_len(nrow(keys)), function(i) {
    prior <- keys$method[i]
    target <- keys$annotation[i]
    fe_strata(s[method == prior & annotation == target],
              if (nrow(p)) p[method == prior & annotation == target], config)
  })
  ans <- list(enrichment_summary = data.table::rbindlist(lapply(out, "[[", "summary")),
              enrichment_contrasts = data.table::rbindlist(lapply(out, "[[", "contrasts")))
  Filter(nrow, ans)
}
