# GTEx. Reuse the verified region audit and per-locus PIP counts for Slider.
# Counts use gene-tissue occurrences. The archive validates sample and SNP
# counts and grouped additive PIP bins. It lacks donor IDs for a full recheck.
e18_tracks <- c("phastcons_100way_element","dnase_cluster_pooled","segmental_duplication")
e18_models <- c("additive","mix","npmle","unimodal")
e18_bins <- c("[0,0.001)","[0.001,0.01)","[0.01,0.1)","[0.1,0.5)","[0.5,0.9)","[0.9,1)","1")
e18_key <- "8f79c76c10da0bff72ac3bb867abdb24"

e18_score <- function(mix,ref,annotation) {
  # Use whole single-effect posteriors, including SNPs outside the 95% CS.
  a <- annotation[names(mix$pip), , drop=FALSE]
  stopifnot(!anyNA(a),setequal(colnames(a),e18_tracks))
  background <- colMeans(a)
  one <- function(f, model) {
    x <- f$cs_summary
    if (!NROW(x)) return(NULL)
    q <- f$alpha[x$component,,drop=FALSE]
    lead <- match(x$lead,colnames(q))
    tied <- rowSums(q == q[cbind(seq_len(nrow(q)),lead)])>1L
    score <- q %*% a
    lead_a <- a[lead,,drop=FALSE]
    lead_a[tied,] <- NA
    i <- rep(seq_len(nrow(q)),ncol(a))
    data.frame(model,cs=x$cs[i],purity=x$purity[i],retained=x$retained[i],
               n_snps=x$n_snps[i],annotation=rep(colnames(a),each=nrow(q)),
               full_A=as.numeric(score),lead_A=as.numeric(lead_a),
               background=rep(background,each=nrow(q)),row.names=NULL)
  }
  rbind(one(mix,"mix"),one(ref,"additive"))
}

e18_support <- function(run) {
  d <- data.table::fread(file.path(run,"all_reported","regions.csv"),
    select=c("gene","tissue","method","locus","n_common_snps","n_samples_additive",
             "n_samples_slider","n_snps_slider","n_snps_additive","sample_check","status","pip_status"))
  d <- d[status=="comparable" & pip_status=="ok"]
  stopifnot(!anyDuplicated(d[,.(gene,tissue,method)]),all(d$n_samples_additive==d$n_samples_slider),
            all(d$n_common_snps == d$n_snps_additive),all(d$n_common_snps == d$n_snps_slider),
            all(d$sample_check %in% c("counts_match_ids_unavailable","ids_match")))
  fields <- c("gene","tissue","locus","n_common_snps","n_samples_additive","sample_check")
  p <- d[method=="npmle",..fields]
  q <- d[method=="unimodal",..fields]
  data.table::setorder(p,gene,tissue)
  data.table::setorder(q,gene,tissue)
  if (!identical(p,q)) stop("Slider prior supports differ. Cannot reuse the per-locus counts.")
  if (basename(run)==e18_key)
    stopifnot(nrow(p)==398256,sum(as.numeric(p$n_common_snps))==838081571)
  p
}

e18_pip_cache <- function(run) {
  files <- list.files(file.path(run,"all_reported","blocks"),pattern="^b[0-9]+[.]rds$",full.names=TRUE)
  if (basename(run)==e18_key) stopifnot(length(files)==772L)
  rows <- data.table::rbindlist(lapply(files,function(p) {
    v <- readRDS(p)
    stopifnot(identical(v$key,basename(run)))
    x <- v$tables$pip_loci
    if (!NROW(x)) return(NULL)
    x <- data.table::as.data.table(x)
    x[annotation %in% e18_tracks,.(locus,annotation,method,model,bin,tested,measured,hits)]
  }))
  sums <- rows[,.(tested=sum(as.numeric(tested)),measured=sum(as.numeric(measured)),
                  hits=sum(as.numeric(hits))),by=.(method,model,annotation,locus,bin)]
  # Reconcile the whole cache to the original report before subsetting any loci.
  old <- data.table::fread(file.path(run,"all_reported","pip_enrichment.csv"))
  old <- old[tissue=="All tissues" & annotation %in% e18_tracks]
  total <- sums[,.(n=sum(tested),m=sum(measured),h=sum(hits)), by=.(method,model,annotation,bin)]
  cross <- merge(old,total,by=c("method","model","annotation","bin"),all=TRUE)
  stopifnot(nrow(cross)==84L, all(cross$tested==cross$n), all(cross$measured==cross$m),
            all(cross$hits==cross$h),all(sums$measured==sums$tested))
  sums
}

e18_match <- function(ref,regions) {
  # A partially observed locus is unusable for the archived binned PIPs.
  # Component score tables still have per-region records.
  x <- merge(ref, data.table::as.data.table(regions)[,.(gene,tissue,n_snps,n_ind)],
             by=c("gene","tissue"),all.x=TRUE)
  stopifnot(nrow(x)==nrow(ref), !anyDuplicated(x[,.(gene,tissue)]))
  x[, matched:=!is.na(n_ind) & n_samples_additive==n_ind & n_snps==n_common_snps]
  x[, complete_locus:=all(matched),by=locus]
  x
}

e18_bin_totals <- function(x) {
  x[,.(tested=sum(as.numeric(tested)),measured=sum(as.numeric(measured)),
       hits=sum(as.numeric(hits))),by=.(locus,annotation,model,bin)]
}

e18_pip_comparison <- function(run, matched, raw, out) {
  cache <- e18_pip_cache(run)
  expected <- matched[complete_locus==TRUE,.(tested_expected=sum(as.numeric(n_common_snps))),by=locus]
  stopifnot(nrow(expected)>0L)
  cache <- cache[locus %in% expected$locus]
  new <- merge(data.table::as.data.table(raw),
               matched[complete_locus==TRUE,.(gene,tissue,locus)],by=c("gene","tissue"))
  new[,bin:=match(lower,c(0,.001,.01,.1,.5,.9,1))]
  stopifnot(!anyNA(new$bin),all(new$measured==new$tested))
  # Check exact additive binned counts, not just the per-locus grand totals.
  calc <- e18_bin_totals(new)
  audit <- cache[model=="additive",.(method,locus,annotation,bin,tested,measured,hits)]
  checks <- merge(audit,calc[model=="additive"],by=c("locus","annotation","bin"),all=TRUE)
  for (v in c("tested.x","measured.x","hits.x","tested.y","measured.y","hits.y"))
    data.table::set(checks,which(is.na(checks[[v]])),v,0)
  bad <- checks[tested.x!=tested.y | measured.x!=measured.y | hits.x!=hits.y]
  data.table::fwrite(bad,file.path(out,"additive_bin_mismatches.csv"))
  if (nrow(bad)) stop("Additive PIP validation failed. Inspect additive_bin_mismatches.csv before combining.")
  slider <- cache[model=="slider",.(locus,annotation,model=method,bin,tested,measured,hits)]
  z <- rbind(calc,slider,use.names=TRUE)
  agg <- z[,.(n=sum(tested),h=sum(hits)),by=.(locus,annotation,model)]
  same <- agg[,.(models=data.table::uniqueN(model),n=min(n),nt=max(n),h=min(h),ht=max(h)),
              by=.(locus,annotation)]
  same <- merge(same,expected,by="locus",all=TRUE)
  stopifnot(nrow(same)==3L*nrow(expected),all(same$models==4),
            all(same$n==same$nt & same$nt==same$tested_expected & same$h==same$ht))
  data.table::fwrite(same,file.path(out,"pip_background_check.csv"))
  e18_pip_pool(z,e18_tracks,out,nrow(expected))
}

e18_pip_pool <- function(z,tracks,out,locus_count) {
  grid <- data.table::CJ(annotation=tracks,model=e18_models,bin=seq_along(e18_bins))
  b <- merge(grid,z[,.(n=sum(tested),hits=sum(hits)),by=.(annotation,model,bin)],
             all.x=TRUE,by=c("annotation","model","bin"))
  b[is.na(n),c("n","hits"):=list(0,0)]
  b[, `:=`(pip_bin=e18_bins[bin],n_total=sum(n),bg=sum(hits)/sum(n)),by=.(annotation,model)]
  b[,fraction:=ifelse(n>0,hits/n,NA_real_)]
  b[,fold:=ifelse(bg>0,fraction/bg,NA_real_)]
  b[,n_loci:=locus_count]
  data.table::fwrite(b,file.path(out,"pip_four_models.csv"))
  # For pooled PIP >= .90, pair both methods across the same blocks and
  # propagate background uncertainty along with the ratio denominators.
  cut <- z[,.(selected=sum(tested[bin>=6]),positive=sum(hits[bin>=6]),n=sum(tested),
              h=sum(hits)),by=.(locus,annotation,model)]
  comp <- cut[, {
    ref <- .SD[model=="additive"]
    data.table::rbindlist(lapply(e18_models,function(m) {
      d <- .SD[model==m]
      d <- d[match(ref$locus,d$locus)]
      stopifnot(identical(d$locus,ref$locus))
      bg <- sum(d$h)/sum(d$n)
      r <- function(x) sum(x$positive)/sum(x$selected)
      frac <- r(d)
      shift <- frac-r(ref)
      # A lack of observations does not constitute evidence of zero enrichment.
      estimable <- sum(d$selected)>0 && sum(ref$selected)>0 && bg>0
      point <- if (estimable) shift/bg else NA_real_
      se <- NA_real_
      if (estimable && sum(d$selected>0)>1L && sum(ref$selected>0)>1L) {
        inf <- function(x) (x$positive-r(x)*x$selected)/sum(x$selected)
        dz <- (inf(d)-inf(ref)-point*(d$h-bg*d$n)/sum(d$n))/bg
        se <- sqrt(length(dz)/(length(dz)-1)*sum(dz^2))
      }
      data.frame(model=m,selected=sum(d$selected),hits=sum(d$positive),loci=nrow(d),
                 fraction=if (is.finite(frac)) frac else NA_real_,background=bg,
                 fold=if (is.finite(frac) && bg>0) frac/bg else NA_real_,
                 fold_difference=point,lo95=point-1.96*se,hi95=point+1.96*se)
    }))
  },by=annotation]
  data.table::fwrite(comp,file.path(out,"pip_ge_090.csv"))
  invisible(b)
}
