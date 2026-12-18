#!/usr/bin/env Rscript
# Optional descriptive analysis from the saved agreement summaries. No inference
# about alpha, coloc or lead ties is possible from these exports.
source("script/analysis_slider_npmle_unimod/followup.R")
source(file.path(fu_code, "followup_inventory.R"))

fl_scores <- function(snps, track) {
  coords <- sem_coordinates(snps)
  data <- fu_track(track)
  score <- rep(0, length(snps))
  for (chr in unique(coords$chromosome)) {
    i <- which(coords$chromosome == chr)
    t <- list(list(data = data[[chr]], tissue = "*", absent = 0, name = track$annotation))
    score[i] <- fu_annotate(list(snps = snps[i], tissue = "*"), t, chr)[[1L]]
  }
  score
}

fl_compare <- function(d, method, scope, labels, B) {
  # The same cluster multiplicities apply to each group's numerator and
  # denominator. Shared pairs always belong to the same cluster.
  draws <- fe_draws(sort(unique(d$locus)), B)
  groups <- list()
  for (who in c("additive", "slider")) {
    groups[[paste0(who, "_all")]] <- which(d$model == who)
    groups[[paste0(who, "_comparable")]] <- which(d$model == who & d$class != "unpaired")
    groups[[paste0(who, "_shared")]] <- which(d$model == who & d$class == "shared")
    groups[[paste0(who, "_changed")]] <- which(d$model == who & d$changed_lead)
  }
  for (what in c("new","non_overlapping","unmatched_overlap"))
    groups[[what]] <- which(d$model == "slider" & d$class == what)
  groups$additional <- which(d$additional)
  groups$clean_additional <- which(d$clean_additional)
  groups$extra_disjoint <- which(d$clean_additional & d$class == "non_overlapping")
  # For a paired within-region sensitivity comparison, average over all
  # contributing Slider leads in each group before computing differences.
  if (length(groups$extra_disjoint)) {
    keys <- unique(d$region[groups$extra_disjoint])
    for (field in c("extra_disjoint", "slider_shared")) {
      sub <- data.table::as.data.table(d[groups[[field]], ])
      sub <- sub[region %in% keys, lapply(.SD, mean), by = list(region, locus), .SDcols = labels]
      stopifnot(setequal(keys, sub$region))
      sub$pair <- sub$region
      groups[[paste0("within_", field)]] <- nrow(d) + seq_len(nrow(sub))
      d <- as.data.frame(data.table::rbindlist(list(d, sub), fill = TRUE, use.names = TRUE))
    }
  }
  groups <- Filter(length, groups)
  estimates <- lapply(groups, function(i) {
    totals <- rowsum(cbind(as.matrix(d[i, labels, drop = FALSE]), count = 1), d$locus[i])
    boot <- if (!is.null(draws)) {
      b <- crossprod(draws[rownames(totals), , drop = FALSE], totals)
      b[, labels, drop = FALSE] / b[, "count"]
    }
    list(point = colMeans(d[i, labels, drop = FALSE]), n = length(i), loci = nrow(totals), boot = boot)
  })
  compare <- function(left, right, paired = FALSE) {
    l <- estimates[[left]]
    r <- estimates[[right]]
    if (is.null(l) || is.null(r)) return(NULL)
    gains <- losses <- rep(NA_integer_, length(labels))
    if (paired) {
      x <- d[groups[[left]], ]
      y <- d[groups[[right]], ]
      stopifnot(setequal(x$pair, y$pair), !anyDuplicated(x$pair), !anyDuplicated(y$pair))
      differences <- as.matrix(x[, labels, drop = FALSE]) - as.matrix(y[match(x$pair, y$pair), labels, drop = FALSE])
      gains <- colSums(differences > 0)
      losses <- colSums(differences < 0)
    }
    ci <- matrix(NA_real_, 2, length(labels))
    if (min(l$loci, r$loci) > 1 && !is.null(draws))
      ci <- apply(l$boot - r$boot, 2, function(x)
        if (mean(is.finite(x)) >= .9) quantile(x, c(.025,.975), na.rm = TRUE) else c(NA,NA))
    data.frame(method, scope, annotation = labels, left, right, paired,
      left_n = l$n, right_n = r$n, left_loci = l$loci, right_loci = r$loci,
      left_fraction = l$point, right_fraction = r$point, difference = l$point - r$point,
      low = ci[1, ], high = ci[2, ], gains, losses, row.names = NULL)
  }
  data.table::rbindlist(c(list(compare("slider_all", "additive_all"),
      compare("slider_comparable", "additive_comparable"),
      compare("slider_shared","additive_shared", TRUE),
      compare("within_extra_disjoint", "within_slider_shared", TRUE),
      compare("slider_changed","additive_changed", TRUE)),
    lapply(c("additional", "clean_additional", "extra_disjoint", "new", "non_overlapping",
             "unmatched_overlap"), compare, right = "slider_shared")))
}

fl_run <- function(input, out) {
  rows <- fu_manifest(input, "annotations", NULL, "*")
  stopifnot(all(rows$format == "bed" & rows$tissue == "*" & rows$missing == "zero"))
  cs <- lapply(fu_methods, fi_inventory, leads = TRUE)
  snps <- unique(unlist(lapply(cs, function(m) m[[1L]]$lead_snp)))
  scores <- data.frame(snp = ff_snp_id(snps))
  labels <- rows$annotation
  stopifnot(!any(labels %in% c("snp", names(cs[[1]][[1]]))))
  for (j in seq_along(labels)) {
    message("Scoring saved leads against ", labels[j])
    scores[[labels[j]]] <- fl_scores(scores$snp, rows[j, ])
    gc(FALSE)
  }
  config <- fu_config()
  set.seed(config$seed)
  result <- list()
  changes <- list()
  for (m in seq_along(cs)) for (k in seq_along(fu_scopes)) {
    d <- cs[[m]][[k]]
    d[labels] <- scores[match(d$lead_snp, snps), labels, drop = FALSE]
    result[[length(result)+1]] <- fl_compare(d, fu_methods[m], fu_scopes[k], labels, config$bootstrap)
    changes[[length(changes)+1]] <- data.frame(method = fu_methods[m], scope = fu_scopes[k],
      d[which(d$changed_lead), setdiff(names(d), "region")], row.names = NULL)
  }
  fu_csv(data.table::rbindlist(result), file.path(out, "saved_lead_contrasts.csv"))
  fu_csv(data.table::rbindlist(changes), file.path(out, "changed_saved_leads.csv"))
  message("Lead-only results in ", out)
}

if (sys.nframe() == 0L)
  fl_run(Sys.getenv("FU_INPUT", "data/slider_enrichment_coloc"), "output/slider_followup_leads")
