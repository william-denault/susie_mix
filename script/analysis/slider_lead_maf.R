# From the susie_mix root. Automatic mode uses the full RCC summary when
# present, otherwise the complete local lfsr < 0.05 lead export.
# source("script/analysis/slider_lead_maf.R")
# a <- slider_lead_maf()
# a$overall
# a$bins
# a$slopes
# a <- slider_lead_maf(priors="unimodal", lead_effects=lead_effects)
# a <- slider_lead_maf(maf_basis="cohort")  # one value per SNP in the 866 donors
source("script/analysis/slider_maf_data.R")

maf_cor <- function(x, y) {
  if (length(unique(x)) < 2L || length(unique(y)) < 2L) return(NA_real_)
  cor(x, y, method = "spearman")
}

# Changes per +0.10 MAF within tissue, with a sandwich SE clustering
# observations of the same genomic 1 Mb block across genes and tissues.
maf_slope <- function(d, y, measure, subset_name) {
  n <- nrow(d)
  t <- length(unique(d$tissue))
  blocks <- length(unique(d$block))
  estimate <- lo <- hi <- NA_real_
  if (n > t + 1L && blocks > 1L) {
    center <- function(v) v - ave(v, d$tissue, FUN = mean)
    x <- center(d$maf / .10)
    den <- sum(x^2)
    if (den > 1e-10) {
      estimate <- sum(x * center(y)) / den
      scores <- rowsum(x * (center(y) - estimate*x), d$block, reorder = FALSE)
      correction <- blocks / (blocks - 1) * (n - 1) / (n - t - 1)
      half <- qt(.975, blocks - 1) * sqrt(sum(scores^2) * correction) / den
      lo <- estimate - half
      hi <- estimate + half
    }
  }
  data.frame(subset = subset_name, measure, n, blocks, estimate, lo, hi)
}

maf_group_summary <- function(d, cutoff, full) {
  # Retain forced leads only for all-CS denominators and eligibility rates.
  e <- d[!d$lead_delta_forced, , drop = FALSE]
  z <- e[e$lead_lfsr < cutoff, , drop = FALSE]
  pct <- function(v) if (length(v)) 100 * mean(v) else NA_real_
  b <- z[is.finite(z$beta) & z$beta != 0 & z$lead_delta_mean != 0, , drop = FALSE]
  neg <- z$lead_delta_mean < 0
  data.frame(leads = if (full) nrow(d) else NA_integer_,
             estimable = if (full) nrow(e) else NA_integer_,
             pct_estimable = if (full) pct(!d$lead_delta_forced) else NA_real_,
             pct_called_estimable = if (full) pct(e$lead_lfsr < cutoff) else NA_real_,
             rho_all_estimable = if (full) maf_cor(e$maf, e$lead_delta_mean) else NA_real_,
             calls = nrow(z), unique_snps = length(unique(z$lead_snp)),
             n_coded_af_gt_half = sum(z$counted_af > .5),
             negative = sum(neg), pct_negative = pct(neg), pct_positive = pct(z$lead_delta_mean > 0),
             large_negative = sum(z$lead_delta_mean < -.8),
             large_negative_min_lt10 = sum(z$lead_delta_mean < -.8 & z$min_class < 10),
             median_delta = median(z$lead_delta_mean), median_abs_delta = median(abs(z$lead_delta_mean)),
             median_min_class = median(z$min_class), rho_delta = maf_cor(z$maf, z$lead_delta_mean),
             rho_abs_delta = maf_cor(z$maf, abs(z$lead_delta_mean)),
             beta_pairs = nrow(b), pct_same = pct(b$beta * b$lead_delta_mean > 0),
             pct_negative_beta = pct(b$beta < 0),
             rho_abs_beta = maf_cor(b$maf, abs(b$beta)))
}

maf_annotate <- function(d) {
  d$min_class <- pmin(d$lead_n0, d$lead_n1, d$lead_n2)
  d$bin <- cut(d$maf, c(0,.2,.3,.4,.5), include.lowest = TRUE,
               labels = c("0-20%", "20-30%", "30-40%", "40-50%"))
  d$four <- d$tissue %in% c("Ovary", "Prostate", "Uterus", "Vagina")
  d$sex_specific <- d$four | d$tissue == "Testis"
  variant <- strsplit(as.character(d$lead_snp), "_", fixed = TRUE)
  chrom <- vapply(variant, "[", "", 1L)
  pos <- as.numeric(vapply(variant, "[", "", 2L))
  if (anyNA(pos) || any(pos < 1)) stop("Expected chromosome_position_... lead IDs.")
  d$block <- paste(chrom, (pos-1) %/% 1e6, sep = "_")
  d
}

maf_summary <- function(d, cutoff) {
  full <- all(d$source == "full")
  if (!full && cutoff > .05) stop("A higher threshold needs the full delta_summary.rds.")
  meta <- function(name) data.frame(prior = d$prior[1], source = d$source[1],
                                    maf_basis = d$maf_basis[1], cutoff, group = name)
  groups <- list(All = d, Other22 = d[!d$sex_specific, ], Sex5 = d[d$sex_specific, ],
                 Four = d[d$four, ], Testis = d[d$tissue == "Testis", ])
  groups <- Filter(nrow, groups)
  bind <- function(x) do.call(rbind, unname(x))
  by_group <- function(parts, f) bind(lapply(names(parts), function(g) {
    a <- f(parts[[g]])
    if (nrow(a)) cbind(meta(g), a)
  }))
  summarize <- function(x) maf_group_summary(x, cutoff, full)
  by_bin <- function(x) bind(lapply(split(x, x$bin, drop = TRUE), function(h)
    cbind(bin = as.character(h$bin[1]), summarize(h))))
  slopes <- function(x) {
    e <- x[!x$lead_delta_forced, ]
    z <- e[e$lead_lfsr < cutoff, ]
    one <- function(a, label) {
      rbind(maf_slope(a, a$lead_delta_mean, "signed_delta", label),
            maf_slope(a, abs(a$lead_delta_mean), "absolute_delta", label),
            maf_slope(a, 100 * (a$lead_delta_mean < 0), "negative_delta_pp", label))
    }
    b <- z[is.finite(z$beta) & z$beta != 0 & z$lead_delta_mean != 0, ]
    rbind(one(z, "calls"), one(z[z$min_class >= 10, ], "calls_min10"),
          one(z[z$counted_af <= .5, ], "calls_coded_af_le_half"),
          if (full) one(e, "all_estimable"),
          if (full) maf_slope(e, 100*(e$lead_lfsr < cutoff), "detection_pp", "all_estimable"),
          if (nrow(b)) maf_slope(b, 100*(b$beta*b$lead_delta_mean > 0), "sign_agreement_pp", "calls"))
  }
  tissue <- split(d, d$tissue, drop = TRUE)
  list(overall = by_group(groups, summarize), bins = by_group(groups, by_bin),
       tissue = by_group(tissue, summarize), tissue_bins = by_group(tissue, by_bin),
       slopes = by_group(groups, slopes))
}

slider_lead_maf <- function(priors = c("npmle","unimodal"), source = c("auto","full","calls"),
                            root = "slider_fit_npmle_unimod/summaries", lead_effects = NULL,
                            use_cache = TRUE, cutoffs = NULL, out = "output/slider_lead_maf",
                            plots = TRUE, maf_basis = c("fitted", "cohort"),
                            datadir = "/project2/mstephens/gtex") {
  source <- match.arg(source)
  maf_basis <- match.arg(maf_basis)
  stopifnot(length(priors) > 0L, !anyDuplicated(priors), all(priors %in% c("npmle","unimodal")))
  if (!is.null(lead_effects) && length(priors) != 1)
    stop("Give a single matching prior for lead_effects.")
  data <- lapply(priors, function(p)
    slider_maf_data(p, source, root, lead_effects, use_cache))
  if (maf_basis == "cohort") {
    source("script/analysis/slider_cohort_maf.R", local = TRUE)
    snps <- unique(unlist(lapply(data, "[[", "lead_snp"), use.names = FALSE))
    freq <- slider_cohort_maf(snps, datadir)
    if (!is.null(out)) out <- file.path(out, "cohort")
  }
  data <- lapply(data, function(d) {
    d$maf_basis <- maf_basis
    if (maf_basis == "cohort") d$maf <- unname(freq[as.character(d$lead_snp)])
    stopifnot(all(is.finite(d$maf)), all(d$maf >= 0 & d$maf <= .5))
    maf_annotate(d)
  })
  all_full <- all(vapply(data, function(d) all(d$source == "full"), logical(1)))
  if (is.null(cutoffs)) cutoffs <- if (all_full) c(.05,.10) else .05
  stopifnot(all(cutoffs > 0 & cutoffs <= .5), !anyDuplicated(cutoffs))
  if (!all_full) message("Selected leads only for at least one prior. Missing denominators are NA.")
  res <- do.call(c, lapply(data, function(d) lapply(cutoffs, function(t) maf_summary(d,t))))
  ans <- setNames(lapply(names(res[[1]]), function(nm) {
    z <- do.call(rbind, lapply(res, "[[", nm))
    rownames(z) <- NULL
    z
  }), names(res[[1]]))
  if (!is.null(out)) {
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    for (nm in names(ans)) write.csv(ans[[nm]], file.path(out, paste0(nm, ".csv")), row.names = FALSE)
    if (plots) {
      source("script/figure_manuscript/13_slider_maf.R", local = TRUE)
      plot_lead_maf(data, ans$bins, cutoffs, out)
    }
  }
  invisible(ans)
}

if (sys.nframe() == 0L) {
  a <- slider_lead_maf()
  print(a$overall[, c("prior","group","cutoff","calls","pct_negative","rho_delta","rho_abs_delta","pct_same")],
        row.names = FALSE, digits = 3)
}
