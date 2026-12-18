#!/usr/bin/env Rscript
# Optional preflight from completed agreement summaries. No raw fits, functional
# annotations or GWAS evidence are used. Run from the project root.
source("slider_fit_npmle_unimod/runtime/agreement_functions.R")

# Reuse the saved overlap matrix, re-solving the same cardinality-first,
# Jaccard-second assignment after excluding low-purity CSs. In particular, a
# previously unmatched CS can acquire a match when another CS is excluded.
fi_match <- function(p, a, b) {
  stopifnot(nrow(p) == sum(a * b))
  selected <- p$n_intersection > 0L
  multi <- which(a[p$region] * b[p$region] > 1L)
  for (ii in split(multi, p$region[multi])) {
    k <- p$region[ii[1L]]
    compact <- function(x) match(x, sort(unique(x)))
    ij <- cbind(compact(p$add_index[ii]), compact(p$slider_index[ii]))
    weight <- matrix(0, a[k], b[k])
    stopifnot(nrow(ij) == length(weight), !anyDuplicated(ij, MARGIN = 1L))
    weight[ij] <- selected[ii] * (min(dim(weight)) + 1 + p$jaccard[ii])
    keep <- matrix(FALSE, a[k], b[k])
    keep[sem_maximum_assignment(weight)] <- TRUE
    selected[ii] <- keep[ij]
  }
  selected
}

fi_counts <- function(method, r, cs, p, high, leads = FALSE) {
  if (high) {
    cs <- cs[cs$purity > .5, ]
    p <- p[p$additive_purity > .5 & p$slider_purity > .5, ]
  }
  n <- nrow(r)
  eligible <- r$status == "comparable" &
    r$sample_check %in% c("ids_match", "counts_match_ids_unavailable") &
    r$n_snps_additive == r$n_common_snps & r$n_snps_slider == r$n_common_snps
  stopifnot(!anyNA(eligible))
  counts <- function(model) tabulate(cs$region[cs$model == model], nbins = n)
  a <- counts("additive")
  b <- counts("slider")
  if (!high) stopifnot(all(a[eligible] == r$n_cs_additive[eligible]),
                       all(b[eligible] == r$n_cs_slider[eligible]))
  p <- p[eligible[p$region], ]
  unpaired_a <- sum(a[!eligible])
  unpaired_b <- sum(b[!eligible])
  a[!eligible] <- b[!eligible] <- 0L
  matched <- fi_match(p, a, b)
  m <- tabulate(p$region[matched], nbins = n)
  if (!high) stopifnot(all(matched == p$matched), all(m[eligible] == r$n_matched_cs[eligible]))

  # Per-side totals follow the same definitions as ff_classify. A CS that
  # overlaps many counterparts contributes only once to the count with degree > 0.
  edges <- p[p$n_intersection > 0L, ]
  overlap <- function(side) sum(!duplicated(edges[c("region", side)]))
  oa <- overlap("add_index")
  ob <- overlap("slider_index")
  additional <- which(b > a)
  clean <- additional[a[additional] == m[additional]]
  if (leads) {
    # Derive the same strata for a lead-only analysis when alpha is unavailable.
    id <- function(region, model, cs) paste(region, model, cs)
    key <- id(cs$region, cs$model, cs$cs)
    stopifnot(!anyDuplicated(key))
    ai <- match(id(edges$region, "additive", edges$additive_cs), key)
    si <- match(id(edges$region, "slider", edges$slider_cs), key)
    stopifnot(!anyNA(ai), !anyNA(si))
    cs$class <- ifelse(!eligible[cs$region], "unpaired",
      ifelse(a[cs$region] == 0, "new", ifelse(b[cs$region] == 0, "lost", "non_overlapping")))
    cs$class[c(ai, si)] <- "unmatched_overlap"
    take <- matched[p$n_intersection > 0L]
    paired <- c(ai[take], si[take])
    cs$class[paired] <- "shared"
    cs$pair <- NA_integer_
    cs$pair[paired] <- rep(seq_len(sum(take)), 2L)
    cs$additional <- cs$model == "slider" & is.na(cs$pair) & cs$region %in% additional
    cs$clean_additional <- cs$additional & cs$region %in% clean
    cs$changed_lead <- NA
    cs$changed_lead[paired] <- rep(!edges$same_lead[take], 2L)
    return(cs)
  }
  data.frame(method, scope = if (high) "purity_gt_0.5" else "all_reported",
    regions_total = n, comparable = sum(eligible),
    comparable_counts_only = sum(eligible & r$sample_check == "counts_match_ids_unavailable"),
    both_zero_regions = sum(eligible & a == 0 & b == 0), both_positive_regions = sum(a > 0 & b > 0),
    slider_only_regions = sum(a == 0 & b > 0), additive_only_regions = sum(b == 0 & a > 0),
    slider_more_regions = length(additional),
    total_additive = sum(a) + unpaired_a, total_slider = sum(b) + unpaired_b,
    unpaired_additive = unpaired_a, unpaired_slider = unpaired_b,
    comparable_additive = sum(a), comparable_slider = sum(b), shared_pairs = sum(m),
    changed_saved_lead_pairs = sum(!p$same_lead[matched]),
    same_saved_lead_pairs = sum(p$same_lead[matched]),
    new_slider = sum(b[a == 0]), lost_additive = sum(a[b == 0]),
    non_overlapping_slider = sum(b[a > 0]) - ob, non_overlapping_additive = sum(a[b > 0]) - oa,
    unmatched_overlap_slider = ob - sum(m), unmatched_overlap_additive = oa - sum(m),
    additional_slider = sum(b[additional] - m[additional]),
    clean_additional_slider = sum(b[clean] - m[clean]))
}

fi_inventory <- function(method, leads = FALSE) {
  x <- readRDS(file.path("slider_fit_npmle_unimod/summaries", method,
                         "vs_susie1.0/agreement_summary.rds"))
  stopifnot(isTRUE(x$metadata$progress$complete))
  r <- x$results
  cs <- x$cs[c("gene", "tissue", "model", "purity", "cs", "lead_snp")]
  p <- x$overlap_pairs
  key <- function(d) paste(d$gene, d$tissue, sep = "\t")
  ids <- key(r)
  cs$region <- match(key(cs), ids)
  p$region <- match(key(p), ids)
  stopifnot(!anyDuplicated(ids), !anyNA(cs$region), !anyNA(p$region),
            all(is.finite(cs$purity)), !anyNA(p$same_lead))
  if (leads) {
    genes <- x$metadata$settings$gene_index
    cs$locus <- paste0("chr", genes$chromosome, "_", (genes$tss - 1) %/% 1e6)[match(cs$gene, genes$gene)]
    stopifnot(!anyNA(cs$locus))
    return(lapply(c(FALSE, TRUE), function(high) fi_counts(method, r, cs, p, high, TRUE)))
  }
  rbind(fi_counts(method, r, cs, p, FALSE), fi_counts(method, r, cs, p, TRUE))
}

if (sys.nframe() == 0L) {
  inventory <- do.call(rbind, lapply(c("npmle", "unimodal"), fi_inventory))
  dir.create("output", showWarnings = FALSE)
  write.csv(inventory, "output/slider_followup_inventory.csv", row.names = FALSE)
  message("Saved output/slider_followup_inventory.csv. Saved lead ties cannot be checked here.")
}
