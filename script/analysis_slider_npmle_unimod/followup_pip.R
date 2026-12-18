# Marginal PIP enrichment. Each tested SNP contributes once per comparable
# gene/tissue, including those with no CS. No purity or lead conditioning.
fp_edges <- c(0, .001, .01, .1, .5, .9, 1)
fp_bins <- c("[0,0.001)", "[0.001,0.01)", "[0.01,0.1)", "[0.1,0.5)",
             "[0.5,0.9)", "[0.9,1)", "1")

fp_count <- function(r, annotations) {
  if (is.null(r$pip) || !length(annotations)) return(NULL)
  b <- length(fp_edges)
  idx <- c(findInterval(r$pip[, "additive"], fp_edges),
           b + findInterval(r$pip[, "slider"], fp_edges))
  n <- tabulate(idx, 2L*b)
  counts <- lapply(annotations, function(x) {
    if (length(x) != nrow(r$pip)) stop("Annotation/PIP length mismatch")
    a <- tabulate(idx[rep(!is.na(x), 2L)], 2L*b)
    h <- tabulate(idx[rep(!is.na(x) & x == 1, 2L)], 2L*b)
    list(tested = n, measured = a, hits = h, binary = all(is.na(x) | x == 0 | x == 1))
  })
  data.table::rbindlist(counts, idcol = "annotation")[, c("method","tissue","locus","bin","model") :=
    list(r$method, r$tissue, r$locus, rep(seq_len(b), 2L*length(counts)),
         rep(rep(c("additive","slider"), each = b), length(counts)))]
}

# Collapse the genotype tests to sufficient counts per block.
fp_collapse <- function(x, group) {
  x[, list(tested = sum(as.numeric(tested)), measured = sum(as.numeric(measured)),
           hits = sum(as.numeric(hits)), binary = all(binary)),
    by = c("method","annotation","model","bin", group)]
}

fp_intervals <- function(x, B) {
  levels <- sort(unique(x$locus))
  draws <- fe_draws(levels, B)
  if (is.null(draws)) return(NULL)
  means <- list()
  for (m in c("slider","additive")) {
    z <- x[model == m]
    counts <- function(value) {
      mat <- matrix(0, length(levels), length(fp_bins))
      mat[cbind(match(z$locus, levels), z$bin)] <- value
      mat
    }
    known <- counts(z$measured)
    total <- crossprod(draws, known)
    positive <- crossprod(draws, counts(z$hits))
    enrichment <- (positive / total) / (rowSums(positive) / rowSums(total))
    enrichment[, colSums(known > 0) < 2] <- NA_real_
    means[[m]] <- enrichment
  }
  diff <- means$slider - means$additive
  limits <- apply(diff, 2L, function(x) {
    ok <- is.finite(x)
    if (mean(ok) < .9) return(c(NA_real_, NA_real_))
    quantile(x[ok], c(.025, .975), names = FALSE)
  })
  data.frame(bin = seq_along(fp_bins), delta_low = limits[1, ], delta_high = limits[2, ])
}

fp_summarize <- function(tables, config) {
  if (!NROW(tables$pip_loci)) return(list())
  by_locus <- fp_collapse(tables$pip_loci, "locus")
  by_tissue <- fp_collapse(tables$pip_tissues, "tissue")
  pooled <- fp_collapse(by_locus, character())
  pooled$tissue <- "All tissues"
  both <- data.table::rbindlist(list(pooled, by_tissue), use.names = TRUE)
  both[, binary := all(binary), by = annotation]
  audit <- unique(both[, list(annotation, binary)])
  both <- both[binary == TRUE]
  if (!nrow(both)) return(list(pip_annotation_audit = audit))
  both[, background := sum(hits)/sum(measured), by = list(method,tissue,annotation,model)]
  both[, fraction := hits / measured]
  both[, fold := fraction / background]
  for (field in c("background","fraction","fold"))
    data.table::set(both, which(!is.finite(both[[field]])), field, NA_real_)
  keys <- c("method","tissue","annotation","bin")
  contrast <- merge(both[model == "slider"], both[model == "additive"], by = keys,
                    suffixes = c("_slider","_additive"))
  contrast[, delta_fold := fold_slider - fold_additive]
  contrast[, delta_fraction := fraction_slider - fraction_additive]
  contrast[, c("delta_low","delta_high") := list(NA_real_,NA_real_)]
  set.seed(config$seed)
  for (method_id in unique(contrast$method)) for (track in unique(contrast$annotation)) {
    target <- which(contrast$method == method_id & contrast$annotation == track &
                    contrast$tissue == "All tissues")
    if (!length(target)) next
    ci <- fp_intervals(by_locus[method == method_id & annotation == track], config$bootstrap)
    if (!is.null(ci)) for (col in c("delta_low","delta_high"))
      data.table::set(contrast, target, col, ci[[col]][contrast$bin[target]])
  }
  contrast[, c("model_slider","model_additive","binary_slider","binary_additive") := NULL]
  contrast[, pip_bin := fp_bins[bin]]
  both[, pip_bin := fp_bins[bin]]
  list(pip_annotation_audit = audit, pip_enrichment = both, pip_contrasts = contrast)
}

# MPRA is measured once per variant and cell line. A site can fall in
# several cis windows. Use a single vote at the maximum PIP per model.
fp_mpra <- function(r, annotations) {
  if (is.null(r$pip)) return(NULL)
  tracks <- intersect(names(annotations), c("mpra_k562_tier1","mpra_k562_tier12",
                                             "mpra_hepg2_tier1","mpra_hepg2_tier12"))
  if (!length(tracks)) return(NULL)
  data.table::rbindlist(lapply(tracks, function(label) {
    x <- annotations[[label]]
    i <- which(!is.na(x))
    if (!length(i)) return(NULL)
    data.table::data.table(annotation = label, tissue = r$tissue, method = r$method,
       snp = r$snps[i], hit = x[i], additive = r$pip[i,"additive"], slider = r$pip[i,"slider"])
  }))
}

fp_mpra_summary <- function(x) {
  if (!NROW(x)) return(list())
  z <- x[, list(hit = min(hit), max_hit = max(hit), genes = .N,
                 additive = max(additive), slider = max(slider)),
         by = list(method, tissue, annotation, snp)]
  stopifnot(all(z$hit == z$max_hit), all(z$hit %in% 0:1))
  z[, max_hit := NULL]
  bins <- data.table::rbindlist(lapply(c("additive","slider"), function(m) {
    z[, list(model = m, measured = .N, hits = sum(hit), fraction = mean(hit)),
      by = list(method, tissue, annotation, bin = findInterval(get(m), fp_edges))]
  }))
  bins[, pip_bin := fp_bins[bin]]
  bins[, background := sum(hits)/sum(measured), by = list(method, tissue, annotation, model)]
  bins[, fold := ifelse(background > 0, fraction/background, NA_real_)]
  data.table::setorder(bins, method, tissue, annotation, model, bin)
  list(mpra_unique_variants = z, mpra_hit_rates = bins)
}
