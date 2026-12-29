#!/usr/bin/env Rscript
# Run after local_cs_audit.R, from the susie_mix project root.
# Rscript --vanilla script/enrichment/mix18/local_gain.R
#
# Paired percentile intervals for the excess in GTEx high-purity CS counts.
# The same TSS block draw is shared by both priors, additive SuSiE, and
# both filters. Draws include every paired block, even those with no CS.
# Adjacent 1 Mb blocks may share cis windows. Intervals are descriptive
# and do not model residual correlation across block boundaries.
suppressPackageStartupMessages(library(data.table))
source("script/enrichment/mix18/analysis.R")

local_gain <- function(out="enrichment/comparison/mix18/segdup_local",
                       draws=2000L,seed=1729L) {
  prior_threads <- getDTthreads()
  on.exit(setDTthreads(prior_threads))
  setDTthreads(min(4L,prior_threads))
  run <- file.path("slider_fit_npmle_unimod/summaries/followup/enrichment",e18_key)
  regions <- e18_support(run)
  counts <- fread(file.path(out,"counts.csv"))[rule %in% c("original","any_member")]
  flags <- fread(file.path(out,"cs_flags.csv"),
                 select=c("gene","tissue","method","cs","purity","any_segdup","n_members_segdup"))
  stopifnot(nrow(counts)==4L,!anyDuplicated(counts,by=c("rule","prior")),
            all(counts$regions==nrow(regions)),all(counts$excluded_regions==0L),
            !anyDuplicated(flags,by=c("gene","tissue","method","cs")),
            all(flags$purity>.5),all(flags$any_segdup==(flags$n_members_segdup>0L)),
            setequal(flags$method,c("additive","npmle","unimodal")))
  paired <- merge(flags,regions[,.(gene,tissue,locus)],by=c("gene","tissue"),all.x=TRUE)
  stopifnot(nrow(paired)==nrow(flags),!anyNA(paired$locus))
  blocks <- unique(regions[,.(locus)])
  setorder(blocks,locus)
  n <- nrow(blocks)
  index <- match(paired$locus,blocks$locus)
  stopifnot(!anyNA(index),n==2284L)
  # Columns 1-3 count the original sets and 4-6 count sets retained when
  # no member overlaps segmental duplication. The block order matches
  # local_window.R so its original-count intervals should reproduce here.
  methods <- c("additive","npmle","unimodal")
  matrix_for <- function(keep) {
    vapply(methods,function(m)
      tabulate(index[keep & paired$method==m],nbins=n),integer(n))
  }
  block_counts <- cbind(matrix_for(TRUE),matrix_for(!paired$any_segdup))
  totals <- colSums(block_counts)
  stopifnot(all(block_counts[,1:3]>=block_counts[,4:6]))
  gain <- function(x) {
    stopifnot(x[1]>0,x[4]>0)
    unfiltered <- 100*(x[2:3]-x[1])/x[1]
    retained <- 100*(x[5:6]-x[4])/x[4]
    c(unfiltered,retained,retained-unfiltered)
  }
  point <- gain(totals)
  set.seed(seed)
  bootstrap <- replicate(draws,{
    ids <- sample.int(n,n,replace=TRUE)
    gain(colSums(block_counts[ids,,drop=FALSE]))
  })
  stopifnot(all(is.finite(bootstrap)))
  limits <- apply(bootstrap,1,quantile,probs=c(.025,.975),names=FALSE)
  result <- rbindlist(lapply(1:2,function(i) {
    m <- methods[i+1]
    base <- counts[prior==m & rule=="original"]
    kept <- counts[prior==m & rule=="any_member"]
    stopifnot(nrow(base)==1L,nrow(kept)==1L,base$additive==totals[1],
              kept$additive==totals[4],base$slider==totals[i+1],kept$slider==totals[i+4],
              base$net==base$slider-base$additive,kept$net==kept$slider-kept$additive,
              base$net>0,abs(point[i]-base$gain_pct)<1e-10,
              abs(point[i+2]-kept$gain_pct)<1e-10)
    # Retained net excess is a ratio of differences in counts. It does
    # not identify individual CSs as recovered, lost or newly discovered.
    data.table(prior=m,paired_regions=nrow(regions),tss_blocks=n,
      original_additive=base$additive,original_slider=base$slider,original_net=base$net,
      original_gain_pct=point[i],original_lo95_pct=limits[1,i],original_hi95_pct=limits[2,i],
      any_member_additive=kept$additive,any_member_slider=kept$slider,any_member_net=kept$net,
      any_member_gain_pct=point[i+2],any_member_lo95_pct=limits[1,i+2],
      any_member_hi95_pct=limits[2,i+2],change_any_minus_original_pp=point[i+4],
      change_lo95_pp=limits[1,i+4],change_hi95_pp=limits[2,i+4],
      net_excess_retained_pct=100*kept$net/base$net,draws=draws,seed=seed)
  }))
  fwrite(result,file.path(out,"gain_intervals.csv"))
  print(result)
  invisible(result)
}
if (sys.nframe()==0L) local_gain()
