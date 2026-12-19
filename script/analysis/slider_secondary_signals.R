#!/usr/bin/env Rscript
# Work from susie_mix. No genotype data, no refits, no Slurm.
# Rebuild the portable comparison index from the same matches as Fig. 2d.
# Rscript --vanilla script/analysis/slider_secondary_signals.R
# In the portable bundle, source("slider_secondary/run.R") instead.
ss_dir <- "output/slider_secondary_signals"
ss_root <- "slider_fit_npmle_unimod/summaries"
ss_key <- function(d) paste(d$gene, d$tissue, sep = "\r")
ss_cs <- function(d) paste(ss_key(d), d$cs, sep = "\r")
ss_write <- function(x, out, name)
  write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)

# The likelihood table supplies high-purity counts for regions where BOTH
# methods have a high-purity set. comparison_summary includes low-purity sets,
# so take only the marginal association P value from that table.
ss_build_index <- function(root = ss_root, agreement = "output/figure_manuscript/agreement") {
  all <- read.csv(file.path(agreement, "agreement_cs_details.csv"))
  make <- function(m) {
    d <- all[all$method == m, ]
    v <- file.path(root, m, "vs_susie1.0")
    h <- read.csv(file.path(v, "agreement_likelihood_values.csv"))
    q <- read.csv(file.path(v, "comparison_summary.csv"))
    cse <- read.csv(file.path(v, "plot/slider_case_credible_sets.csv"))
    k <- ss_key(d)
    i <- match(k, ss_key(h))
    j <- match(k, ss_key(q))
    z <- match(ss_cs(d), ss_cs(cse))
    stopifnot(!anyDuplicated(ss_cs(d)), !anyDuplicated(ss_key(h)),
              !anyDuplicated(ss_key(q)), !anyDuplicated(ss_cs(cse)),
              all(d$purity > .5), all(is.na(i) == d$new),
              !anyNA(z[d$more]), all(cse$method == m),
              length(unique(cse$prior_md5)) == 1L)
    d$n_susie <- ifelse(d$new, 0L, h$n_cs_additive[i])
    d$n_slider <- as.integer(ave(rep(1L, nrow(d)), k, FUN = length))
    stopifnot(all(d$n_slider[!d$new] == h$n_cs_slider[i[!d$new]]),
              all(d$more == (d$n_slider > d$n_susie)))
    d$min_pv <- q$min_pv[j]
    d$overlap <- ifelse(d$hp, "High", ifelse(d$low, "Low only", "None"))
    d$prior_md5 <- unique(cse$prior_md5)
    for (nm in c("lead_pip", "lead_delta_forced", "cs_forced_mass",
                 "cs_delta_mean", "cs_p_additive")) d[[nm]] <- cse[[nm]][z]
    stopifnot(all(d$lead_snp[d$more] == cse$lead_snp[z[d$more]]),
              all(abs(d$cs_lfsr[d$more] - cse$cs_lfsr[z[d$more]]) < 1e-8))
    d
  }
  ans <- do.call(rbind, lapply(c("npmle","unimodal"), make))
  rownames(ans) <- NULL
  ans
}

# Read the full CS scores (including the .10 baseline) directly on RCC.
# Validate saved calls and matching identities before replacing missing values.
ss_fill_scores <- function(index, root = ss_root, out = ss_dir) {
  export <- list()
  for (m in unique(index$method)) {
    path <- file.path(root, m, "delta_summary.rds")
    if (!file.exists(path)) stop("Need the RCC file ", path,
                                 ". Use the supplied local tables for the 1-to-2 pairs.")
    x <- readRDS(path)
    stopifnot(isTRUE(x$metadata$progress$complete), !NROW(x$errors))
    d <- as.data.frame(x$results)
    stopifnot(all(is.finite(d$purity)))
    d <- d[d$purity > .5, ]
    i <- which(index$method == m)
    s <- index[i, ]
    j <- match(ss_cs(s), ss_cs(d))
    stopifnot(!anyNA(j), !anyDuplicated(ss_cs(d)),
              all(is.finite(d$cs_lfsr) & d$cs_lfsr >= 0 & d$cs_lfsr <= 1),
              all(abs(d$purity[j] - s$purity) < 1e-7))
    if ("lead_snp" %in% names(d)) stopifnot(all(d$lead_snp[j] == s$lead_snp))
    if ("prior_md5" %in% names(d)) stopifnot(all(d$prior_md5[j] == s$prior_md5))
    p <- d$cs_lfsr[j]
    stopifnot(all((p < .05) == s$lt05), all(is.na(s$lt10) | (p < .10) == s$lt10),
              all(is.na(s$cs_lfsr) | abs(s$cs_lfsr - p) < 1e-7))
    index$cs_lfsr[i] <- p
    index$lt10[i] <- p < .10
    index$score_source[i] <- "delta_summary"
    export[[m]] <- d[c("gene", "tissue", "cs", "purity", "cs_lfsr")]
  }
  folder <- file.path(out, "score_inputs")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  for (m in names(export)) {
    d <- export[[m]]
    d$purity <- sprintf("%.17g", d$purity)
    d$cs_lfsr <- sprintf("%.17g", d$cs_lfsr)
    ss_write(d, folder, m)
  }
  index
}

# Treat 'replicated' as a match, not an ordering by effect size or component.
ss_pairs <- function(d) {
  a <- subset(d, panel_group == "Additional" & n_susie == 1 & n_slider == 2)
  r <- subset(d, panel_group == "Replicated" & n_susie == 1 & n_slider == 2)
  a <- a[match(ss_key(r), ss_key(a)), ]
  stopifnot(!anyDuplicated(ss_key(r)), all(ss_key(r) == ss_key(a)),
            all(a$cs != r$cs), all(is.finite(a$cs_lfsr)), all(is.finite(r$cs_lfsr)))
  fields <- c("cs","lead_snp","n_snps","purity","cs_lfsr","cs_delta_mean","cs_p_additive",
              "lead_pip","lead_delta_forced","cs_forced_mass")
  side <- function(z, prefix) {
    y <- z[fields]
    names(y) <- paste0(prefix, "_", sub("^cs_", "", names(y)))
    y
  }
  cbind(r[c("method","gene","tissue","min_pv")], side(r,"replicated"), side(a,"additional"),
        additional_overlap = a$overlap)
}

ss_cross <- function(m, scope, threshold, R, A) {
  stopifnot(length(R) == length(A), !anyNA(R), !anyNA(A))
  data.frame(method = m, scope, threshold, n = length(R), replicated_only = sum(R & !A),
             additional_only = sum(!R & A), both = sum(R & A), neither = sum(!R & !A))
}

ss_tables <- function(d) {
  m <- unique(d$method)
  stopifnot(length(m) == 1L)
  p <- ss_pairs(d)
  a <- subset(d, panel_group == "Additional")
  r <- subset(d, panel_group == "Replicated" & more)
  has_r <- ss_key(a) %in% ss_key(r)
  census <- data.frame(method = m, additional = nrow(a), no_high_purity_susie = sum(a$new),
                       baseline_without_match = sum(!a$new & !has_r),
                       with_replicated = sum(has_r), regions = length(unique(ss_key(a)[has_r])),
                       one_to_two = nrow(p), additional_forced_gt90 = sum(p$additional_forced_mass > .9))
  stopifnot(!any(a$new & has_r), !anyNA(p), all(a$overlap[a$new] == "Low only"))
  # In more complex regions count each additional set once. A replicated
  # call here means at least one matched CS passed in that gene and tissue.
  broad <- paired <- controls <- strata <- list()
  free <- p$replicated_forced_mass == 0 & p$additional_forced_mass == 0
  no_overlap <- p$additional_overlap == "None"
  subsets <- list(all = rep(TRUE, nrow(p)), no_susie_overlap = no_overlap,
                  both_leads_free = !p$replicated_lead_delta_forced & !p$additional_lead_delta_forced,
                  additional_zero_forced_mass = p$additional_forced_mass == 0,
                  both_zero_forced_mass = free, no_overlap_and_both_free = no_overlap & free,
                  no_overlap_free_pip50 = no_overlap & free &
                    p$replicated_lead_pip >= .5 & p$additional_lead_pip >= .5)
  ctrl <- subset(d, n_susie == 1 & n_slider == 1 & matched)
  stopifnot(!anyNA(ctrl$min_pv), !anyDuplicated(ss_key(ctrl)))
  # Standardize 1:1 controls to the power distribution in 1:2 regions.
  # Report coverage. Empty control strata are excluded from BOTH denominators.
  bin <- function(z) cut(-log10(pmax(z$min_pv, .Machine$double.xmin)),
                         c(0,10,20,40,60,100,Inf), include.lowest = TRUE)
  for (t in c(.05, .10)) {
    pos <- ss_key(r)[r$cs_lfsr < t]
    for (g in c("with_replicated", "with_replicated_no_susie_overlap")) {
      w <- has_r & (g == "with_replicated" | a$overlap == "None")
      broad[[length(broad)+1L]] <- ss_cross(m, g, t, ss_key(a)[w] %in% pos, a$cs_lfsr[w] < t)
    }
    for (g in names(subsets)) {
      z <- p[subsets[[g]], ]
      paired[[length(paired)+1L]] <- ss_cross(m, g, t, z$replicated_lfsr < t,
                                              z$additional_lfsr < t)
    }
    calls <- if (t == .05) ctrl$lt05 else ctrl$lt10
    if (anyNA(calls)) next   # full .10 control denominator needs RCC
    for (g in c("all","no_susie_overlap")) for (by in c("strength","tissue_and_strength")) {
      z <- p[subsets[[g]], ]
      stratum <- function(x) if (by == "strength") as.character(bin(x)) else
        paste(x$tissue, bin(x), sep = " | ")
      k <- stratum(z)
      h <- stratum(ctrl)
      u <- unique(k)
      nr <- tabulate(match(k, u), length(u))
      nc <- tabulate(match(h, u), length(u))
      hit <- tabulate(match(h[calls], u), length(u))
      observed <- tabulate(match(k[z$replicated_lfsr < t], u), length(u))
      keep <- nc > 0
      stopifnot(any(keep), sum(nr) == nrow(z))
      n <- sum(nr[keep])
      obs <- sum(observed[keep])/n
      expected <- weighted.mean(hit[keep]/nc[keep], nr[keep])
      controls[[length(controls)+1L]] <- data.frame(method=m, scope=g, threshold=t, by,
        target_n=nrow(z), covered_n=n, control_n=nrow(ctrl), control_positive=sum(calls),
        target_pct=100*obs, crude_control_pct=100*mean(calls), standardized_control_pct=100*expected,
        standardized_ratio=obs/expected)
      strata[[length(strata)+1L]] <- data.frame(method=m, scope=g, threshold=t, by,
        stratum=u, target_n=nr, target_positive=observed, control_n=nc, control_positive=hit)
    }
  }
  list(census=census, all_additional_with_partner=do.call(rbind,broad), pairs=p,
       paired_calls=do.call(rbind,paired), controls=do.call(rbind,controls), strata=do.call(rbind,strata))
}

slider_secondary_signals <- function(index = ss_build_index(), out = ss_dir) {
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  s <- lapply(split(index, index$method), ss_tables)
  x <- lapply(names(s[[1]]), function(nm) do.call(rbind,lapply(s, "[[", nm)))
  names(x) <- names(s[[1]])
  stopifnot(all(with(x$paired_calls, replicated_only + additional_only + both + neither == n)),
            all(x$census$one_to_two == c(302L,298L)), all(x$census$additional == c(2209L,2203L)))
  for (nm in names(x)) ss_write(x[[nm]], out, nm)
  print(x$census, row.names=FALSE)
  print(subset(x$paired_calls, scope %in% c("all","no_overlap_and_both_free")), row.names=FALSE)
  print(subset(x$controls, scope == "all"), row.names=FALSE, digits=4)
  invisible(x)
}

if (sys.nframe() == 0L) {
  index <- ss_build_index()
  slider_secondary_signals(index)
  saveRDS(index, file.path(ss_dir,"comparison_index.rds"), compress="xz", version=2)
}
