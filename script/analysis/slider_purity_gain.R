#!/usr/bin/env Rscript
# From susie_mix, run Rscript --vanilla script/analysis/slider_purity_gain.R.
# Uses existing Fig. 2 agreement outputs. Does not run any model.
purity_gain <- function(method, scores, root = "slider_fit_npmle_unimod/summaries") {
  x <- readRDS(file.path(root, method, "vs_susie1.0", "agreement_summary.rds"))
  stopifnot(isTRUE(x$metadata$progress$complete))
  d <- x$results
  valid <- with(d, status == "comparable" &
    sample_check %in% c("ids_match","counts_match_ids_unavailable") &
    n_snps_additive == n_common_snps & n_snps_slider == n_common_snps)
  stopifnot(!anyNA(valid), all(d$n_additive[valid] == d$n_slider[valid]))
  d <- d[valid, ]
  key <- function(z) paste(z$gene, z$tissue, sep = "\r")
  ids <- key(d)
  stopifnot(!anyDuplicated(ids))
  cs <- x$cs[c("gene","tissue","model","cs","purity","lead_pip")]
  cs$region <- match(key(cs), ids)
  cs <- cs[!is.na(cs$region), ]
  stopifnot(all(is.finite(cs$purity)), all(cs$model %in% c("additive","slider")))
  is_add <- cs$model == "additive"
  counts <- function(cut) {
    take <- cs$purity > cut
    a <- tabulate(cs$region[is_add & take], nrow(d))
    b <- tabulate(cs$region[!is_add & take], nrow(d))
    data.frame(method, purity_gt = cut,
               comparable = nrow(d), susie = sum(a), slider = sum(b),
               net = sum(b-a), pct_gain = 100*sum(b-a)/sum(a),
               zero_to_positive = sum(a==0 & b>0), positive_to_zero = sum(a>0 & b==0),
               slider_in_zero = sum(b[a==0]), susie_in_zero = sum(a[b==0]))
  }
  # The frozen Slider scan already filters at .5. Lower thresholds would
  # leave some low-purity sets available only for the additive method.
  sweep <- do.call(rbind, lapply(c(.5,.6,.7,.8,.9,.95,.99), counts))
  # Focus on every Slider CS above .5 in a region with zero SuSiE CSs above .5.
  s <- scores[scores$method == method & scores$new, ]
  s$region <- match(key(s), ids)
  sk <- paste(s$region, s$cs)
  n <- sweep[sweep$purity_gt == .5, ]
  stopifnot(!anyNA(s$region), !anyDuplicated(sk), nrow(s) == n$slider_in_zero,
            length(unique(s$region)) == n$zero_to_positive, !anyNA(s$cs_lfsr))
  p <- x$overlap_pairs
  p$region <- match(key(p), ids)
  p$row <- match(paste(p$region,p$slider_cs), sk)
  p <- p[!is.na(p$row) & p$n_intersection > 0, ]
  # Descriptive best overlap per Slider CS. A low-purity set can be reused.
  p <- p[order(p$row, -p$jaccard, p$add_index), ]
  p <- p[!duplicated(p$row), ]
  stopifnot(all(p$additive_purity <= .5),setequal(p$row, which(s$low)))
  o <- match(seq_len(nrow(s)), p$row)
  a <- cs[is_add, ]
  b <- cs[!is_add, ]
  k <- match(sk, paste(b$region,b$cs))
  stopifnot(!anyNA(k),all(abs(s$purity-b$purity[k])<1e-7))
  j <- match(paste(s$region,p$additive_cs[o]), paste(a$region,a$cs))
  stopifnot(all(!is.na(j) == s$low), all(p$slider_size[o[s$low]] == s$n_snps[s$low]))
  z <- data.frame(method, gene=s$gene, tissue=s$tissue, slider_cs=s$cs,
      slider_purity=s$purity, slider_size=s$n_snps, lfsr=s$cs_lfsr,
      any_susie_cs=d$n_cs_additive[s$region] > 0, overlaps_susie=s$low,
      susie_cs=p$additive_cs[o], susie_purity=p$additive_purity[o],
      nested=p$fraction_slider[o] == 1,
      susie_size=p$additive_size[o], jaccard=p$jaccard[o], same_lead=p$same_lead[o],
      slider_lead_in_susie=p$slider_lead_in_additive[o], susie_lead_pip=a$lead_pip[j],
      slider_lead_pip=b$lead_pip[k])
  sub <- list(all_overlap=z$overlaps_susie, overlap_lfsr_ge_10=z$overlaps_susie & z$lfsr>=.10,
              no_overlap=!z$overlaps_susie)
  summary <- do.call(rbind, lapply(names(sub), function(g) {
    v <- z[sub[[g]], ]
    data.frame(method, group=g, sets=nrow(v), regions=length(unique(key(v))),
       susie_no_cs_any_purity=sum(!v$any_susie_cs), lt05=sum(v$lfsr<.05), lt10=sum(v$lfsr<.10),
       susie_size=median(v$susie_size), slider_size=median(v$slider_size),
       smaller=sum(v$slider_size < v$susie_size),
       strict_subset=sum(v$nested & v$slider_size < v$susie_size),
       susie_purity=median(v$susie_purity),
       slider_purity=median(v$slider_purity), slider_gt_70=sum(v$slider_purity>.7),
       susie_lead_pip=median(v$susie_lead_pip), slider_lead_pip=median(v$slider_lead_pip),
       same_lead=sum(v$same_lead), lead_in_susie=sum(v$slider_lead_in_susie))
  }))
  list(sweep=sweep, summary=summary, details=z)
}

slider_purity_gain <- function(out="output/slider_purity_gain") {
  scores <- read.csv("output/figure_manuscript/agreement/agreement_cs_details.csv")
  x <- lapply(c("npmle","unimodal"),purity_gain,scores=scores)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  # Complement the selected gains with every one-to-one high-purity match.
  matched <- read.csv("output/figure_manuscript/agreement/agreement_jaccard.csv")
  contrast <- do.call(rbind,lapply(split(matched,matched$method),function(v) {
    data.frame(method=v$method[1], n=nrow(v),
      smaller=sum(v$slider_size < v$additive_size), equal=sum(v$slider_size == v$additive_size),
      larger=sum(v$slider_size > v$additive_size),
      median_susie=median(v$additive_size), median_slider=median(v$slider_size),
      median_relative_size=median(v$slider_size/v$additive_size))
  }))
  print(contrast,row.names=FALSE)
  write.csv(contrast,file.path(out,"matched.csv"),row.names=FALSE)
  for (nm in names(x[[1]])) {
    tab <- do.call(rbind,lapply(x,"[[",nm))
    write.csv(tab,file.path(out,paste0(nm,".csv")),row.names=FALSE)
    if (nm != "details") print(tab,row.names=FALSE,digits=4)
  }
  invisible(out)
}
if (sys.nframe()==0L) slider_purity_gain()
