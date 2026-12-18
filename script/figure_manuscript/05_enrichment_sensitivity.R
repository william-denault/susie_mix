#!/usr/bin/env Rscript
# Run from susie_mix after 02_agreement.R. Base R only.
# Rscript --vanilla script/figure_manuscript/05_enrichment_sensitivity.R
#
# Numerator and comparator are restricted to high-purity Slider sets with
# no high-purity SuSiE overlap. Contrast no SuSiE overlap at any purity
# versus overlap with one or more low-purity SuSiE sets (purity <= 0.5).
# Filters remove existing sets after matching, without assigning new matches.

negative_prior_tissues <- c("Vagina", "Uterus", "Ovary", "Prostate")

# BED coordinates are zero-based and half-open. Count all starts <= p and
# subtract all ends <= p, allowing for nested and overlapping duplications.
in_segmental_duplication <- function(chrom, pos1, bed) {
  stopifnot(all(chrom %in% bed$chrom), all(pos1 >= 1), all(bed$end > bed$start))
  found <- logical(length(pos1))
  for (chr in unique(chrom)) {
    i <- which(chrom == chr)
    d <- bed[bed$chrom == chr, ]
    p <- pos1[i] - 1
    found[i] <- findInterval(p, sort(d$start)) > findInterval(p, sort(d$end))
  }
  found
}

enrichment_inputs <- function(agreement, root, bed_path) {
  s <- read.csv(file.path(agreement, "agreement_cs_details.csv"), stringsAsFactors = FALSE)
  s <- s[!s$hp, ]
  stopifnot(all(s$purity > .5), !any(s$matched), all(s$additional[s$new]),
            !anyNA(s$lt05), !anyNA(s$low), all(negative_prior_tissues %in% s$tissue))
  s$unmatched <- !s$matched
  # Use the scan TSS, identical to followup_inventory.R, on both priors.
  index <- function(method) {
    x <- readRDS(file.path(root, method, "vs_susie1.0/agreement_summary.rds"))
    stopifnot(isTRUE(x$metadata$progress$complete))
    g <- x$metadata$settings$gene_index[c("gene", "chromosome", "tss")]
    stopifnot(!anyDuplicated(g$gene))
    g[match(s$gene, g$gene), ]
  }
  g <- index("npmle")
  stopifnot(identical(g, index("unimodal")), !anyNA(g), all(g$tss >= 1))
  chrom <- paste0("chr", g$chromosome)
  s$block <- paste(chrom, (g$tss - 1) %/% 1e6, sep = "_")
  stopifnot(all(grepl("^chr[0-9]+_[0-9]+_.*_b38_", s$lead_snp)),
            all(sub("_.*", "", s$lead_snp) == chrom))
  pos1 <- as.integer(sub("^chr[0-9]+_([0-9]+)_.*", "\\1", s$lead_snp))
  bed <- read.delim(bed_path, header = FALSE, col.names = c("chrom","start","end"))
  s$segdup <- in_segmental_duplication(chrom, pos1, bed)
  s$four_tissues <- s$tissue %in% negative_prior_tissues
  s
}

# Resample the occupied 1-Mb TSS blocks of each contrast with replacement.
# Each draw retains every gene, tissue and CS from the selected block. Use
# the same draw on the two sides of the ratio and at both thresholds.
enrichment_boot <- function(s, B) {
  low <- s$low
  totals <- rowsum(cbind(n0 = !low, n1 = low,
                        a05 = !low & s$lt05, b05 = low & s$lt05,
                        a10 = !low & s$lt10, b10 = low & s$lt10) * 1,
                   s$block, reorder = TRUE)
  n <- nrow(totals)
  stopifnot(n >= 2, any(low), any(!low))
  counts <- replicate(B, colSums(totals[sample.int(n, n, replace = TRUE), , drop = FALSE]))
  summary_at <- function(t) {
    suffix <- if (t == .05) "05" else "10"
    call <- s[[paste0("lt", suffix)]]
    a <- sum(call[!low])
    b <- sum(call[low])
    # Leave the entire contrast unestimated if any classification is unknown.
    # In particular, missing calls cannot be counted as negative.
    skipped <- anyNA(call)
    ci <- c(NA_real_, NA_real_)
    infinite_draws <- NA_integer_
    if (!skipped) {
      rr <- (counts[paste0("a", suffix), ] / counts["n0", ]) /
            (counts[paste0("b", suffix), ] / counts["n1", ])
      # A draw with zero comparator hits has infinite ratio. Retain it in
      # the percentile order, report its frequency and reject undefined 0/0.
      stopifnot(!anyNA(rr))
      infinite_draws <- sum(is.infinite(rr))
      ci <- quantile(rr, c(.025,.975), names = FALSE)
    }
    data.frame(threshold = t, n_blocks = n, n_no_overlap = sum(!low),
               positive_no_overlap = a, n_low_only = sum(low), positive_low_only = b,
               unresolved = sum(is.na(call)), fold = (a / sum(!low)) / (b / sum(low)),
               lower95 = ci[1], upper95 = ci[2], replicates = if (skipped) 0 else B,
               infinite_draws)
  }
  rbind(summary_at(.05), summary_at(.10))
}

run_enrichment_sensitivity <- function(
    agreement = "output/figure_manuscript/agreement",
    root = "slider_fit_npmle_unimod/summaries",
    bed_path = "output/slider_followup_inputs/ucsc_hg38/genomicSuperDups.bed",
    out = "output/figure_manuscript/sensitivity", B = 1000L, seed = 14027L) {
  d <- enrichment_inputs(agreement, root, bed_path)
  set.seed(seed)
  keep <- list(all = rep(TRUE, nrow(d)), exclude_segdup = !d$segdup,
               exclude_four_tissues = !d$four_tissues,
               exclude_both = !d$segdup & !d$four_tissues)
  result <- list()
  for (method in c("npmle", "unimodal")) {
    for (group in c("additional", "new", "unmatched")) {
      for (filter in names(keep)) {
        i <- d$method == method & d[[group]] & keep[[filter]]
        z <- enrichment_boot(d[i, ], B)
        result[[length(result) + 1L]] <- data.frame(method, group, filter, z)
      }
    }
  }
  x <- do.call(rbind, result)
  # Check original counts, missing classifications and rate ratios if the
  # companion table is available. Only the details CSV is required.
  ref <- file.path(agreement, "agreement_enrichment.csv")
  if (file.exists(ref)) {
    a <- subset(read.csv(ref), rule == "all")
    b <- subset(x, filter == "all")
    key <- function(q) paste(q$method, q$group, q$threshold)
    stopifnot(setequal(key(a), key(b)))
    a <- a[match(key(b), key(a)), ]
    for (field in c("n_no_overlap","positive_no_overlap","n_low_only","positive_low_only","fold"))
      stopifnot(isTRUE(all.equal(a[[field]], b[[field]], tolerance = 1e-10)))
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(x, file.path(out, "enrichment_sensitivity.csv"), row.names = FALSE)
  print(subset(x, group == "additional",
               select = c(method, filter, threshold, n_blocks, fold, lower95, upper95)),
        digits = 4, row.names = FALSE)
  invisible(x)
}

if (sys.nframe() == 0L) run_enrichment_sensitivity()
