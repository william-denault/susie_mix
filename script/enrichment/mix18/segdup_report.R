# Recalculate the unmasked baseline on the exact same four-model support.
sd_counts <- function(x,cutoffs=c(.5,.6,.7,.8,.9,.95,.99)) {
  data.table::rbindlist(lapply(cutoffs,function(t) {
    g <- x[purity>t]
    g[,pair_hit:=any(n_dup>0),by=.(gene,tissue)]
    count <- function(z) tabulate(match(z$model,e18_models),length(e18_models))
    original <- count(g)
    selected <- list(original=g,any_member=g[n_dup==0],lead=g[lead_dup==FALSE],
                     joint_region=g[pair_hit==FALSE],no_tested_hit=g[clean==tested])
    data.table::rbindlist(lapply(names(selected),function(rule) {
      n <- count(selected[[rule]])
      delta <- n-n[1]
      old <- original-original[1]
      data.frame(cutoff=t,rule=rule,model=e18_models,original=original,sets=n,
                 removed=original-n,additive=n[1],net=delta,
                 gain_pct=if(n[1]>0) 100*delta/n[1] else NA_real_,
                 pct_net_retained=ifelse(old>0,100*delta/old,NA_real_))
    }))
  }))
}

sd_cs_long <- function(x,mask) {
  prefix <- if (mask) "clean_" else ""
  if (mask) x <- x[n_dup==0]
  data.table::rbindlist(lapply(if (mask) sd_tracks else e18_tracks,function(k) {
    v <- x[,.(gene,tissue,locus,model,cs,purity,n_snps)]
    v[,annotation:=k]
    v[,full_A:=x[[paste0(prefix,k)]]]
    v[,lead_A:=x[[paste0("lead_",k)]]]
    v[,background:=x[[paste0("bg_",prefix,k)]]]
    v
  }))
}

sd_pip_long <- function(x,mask) {
  if (mask) x <- x[clean>0]
  data.table::rbindlist(lapply(if (mask) sd_tracks else e18_tracks,function(k) {
    z <- x[,.(locus,model,bin,tested=if(mask) clean else tested)]
    z[,measured:=tested]
    z[,annotation:=k]
    z[,hits:=if (k==sd_dup) x$tested-x$clean else if (mask) x[[paste0("clean_",k)]] else x[[k]]]
    stopifnot(all(z$hits>=0 & z$hits<=z$tested))
    z
  }))
}

sd_background <- function(z,tracks,expected,path) {
  b <- z[,.(n=sum(tested),h=sum(hits)),by=.(locus,annotation,model)]
  same <- b[,.(models=.N,denom=min(n),upper=max(n),hits=min(h),upper_hits=max(h)),
             by=.(locus,annotation)]
  same <- merge(same,expected[n_expected>0],by="locus",all=TRUE)
  stopifnot(nrow(same)==length(tracks)*sum(expected$n_expected>0),
            all(same$models==4L),all(same$denom==same$upper),
            all(same$hits==same$upper_hits),all(same$denom==same$n_expected))
  data.table::fwrite(same,file.path(path,"pip_background_check.csv"))
}

# Check original series against the archive. A partially matched locus
# has new per-pair results but no equivalent archived PIP aggregate.
sd_audit <- function(run,raw,cs,matched,out) {
  complete <- unique(matched[complete_locus==TRUE,locus])
  old <- e18_pip_cache(run)
  old <- old[locus %in% complete & (model=="slider" | method=="npmle")]
  old[model=="slider",model:=method]
  ids <- c("model","locus","annotation","bin")
  d <- merge(old[tested>0,.(model,locus,annotation,bin,tested,hits)],
             raw[locus %in% complete & model!="mix",.(model,locus,annotation,bin,tested,hits)],
             by=ids,all=TRUE)
  bad <- d[!complete.cases(d) | tested.x!=tested.y | hits.x!=hits.y]
  data.table::fwrite(bad,file.path(out,"pip_mismatches.csv"))
  if (nrow(bad)) stop("Disagreement with archived unmasked PIP counts. See pip_mismatches.csv.")
  a <- data.table::fread(file.path(run,"purity_gt_0.5","enrichment_signals.csv"),
    select=c("method","gene","tissue","model","cs","annotation","n_snps","full_A","background"))
  a <- a[annotation %in% e18_tracks & (model=="slider" | method=="npmle")]
  a[model=="slider",model:=method]
  a <- merge(a,matched[matched==TRUE,.(gene,tissue)],by=c("gene","tissue"))
  d <- merge(a,cs[model!="mix"],by=c("gene","tissue","model","cs","annotation","n_snps"),all=TRUE)
  bad <- d[is.na(full_A.x) | is.na(full_A.y) | abs(full_A.x-full_A.y)>1e-6 |
           abs(background.x-background.y)>1e-9]
  data.table::fwrite(bad,file.path(out,"cs_mismatches.csv"))
  if (nrow(bad) || nrow(d)!=nrow(a)) stop("Disagreement with archived CSs. See cs_mismatches.csv.")
  message("Validated original PIP counts for ",length(complete)," complete loci and ",
          nrow(a)/length(e18_tracks)," original CSs in matched regions.")
}

sd_report <- function(run,support,rows,out,check_archive=TRUE) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  key <- c("gene","tissue")
  matched <- e18_match(support,rows$regions)
  status <- matched[,.(regions=.N,genes=data.table::uniqueN(gene),
     loci=data.table::uniqueN(locus),observations=sum(as.numeric(n_common_snps))),
     by=.(matched,complete_locus,sample_check)]
  data.table::fwrite(status,file.path(out,"support.csv"))
  data.table::fwrite(matched[matched==FALSE],file.path(out,"omissions.csv"))
  d <- merge(matched[matched==TRUE],data.table::as.data.table(rows$sd_regions),by=key,all=TRUE)
  stopifnot(nrow(d)>0,nrow(d)==sum(matched$matched),!anyDuplicated(d,by=key),
            all(d$tested==d$n_common_snps),all(d$clean>=0 & d$clean<=d$tested))
  qc <- d[,.(pairs=.N,with_overlap=sum(clean<tested),fully_excluded=sum(clean==0),
            tested=sum(as.numeric(tested)),remaining=sum(as.numeric(clean))),by=tissue]
  data.table::fwrite(qc,file.path(out,"mask_by_tissue.csv"))
  x <- merge(data.table::as.data.table(rows$sd_sets),d[,.(gene,tissue,locus,tested,clean)],by=key)
  stopifnot(nrow(x)==NROW(rows$sd_sets),!anyDuplicated(x,by=c(key,"model","cs")),
            all(x$purity>.5),all(x$n_dup<=x$n_snps),all(x$n_dup<=x$tested-x$clean),
            all(x$model %in% e18_models))
  counts <- sd_counts(x)
  data.table::fwrite(counts,file.path(out,"cs_counts.csv"))
  by_tissue <- data.table::rbindlist(lapply(split(x,x$tissue),sd_counts,cutoffs=.5),idcol="tissue")
  data.table::fwrite(by_tissue,file.path(out,"cs_counts_by_tissue.csv"))
  data.table::fwrite(x[,.(gene,tissue,locus,model,cs,lead,lead_tied,purity,n_snps,
                lead_dup,n_dup,mass_clean,tested,clean)],file.path(out,"cs_mask.csv"))
  # No dependence on archived bin totals for incomplete loci.
  bins <- merge(data.table::as.data.table(rows$sd_bins),d[,.(gene,tissue,locus)],by=key)
  stopifnot(nrow(bins)==NROW(rows$sd_bins),all(bins$clean<=bins$tested),
            all(bins$clean>=0),all(bins$tested>0))
  fields <- c("tested","clean",sd_tracks,paste0("clean_",sd_tracks))
  agg <- bins[,lapply(.SD,sum),by=.(locus,model,bin),.SDcols=fields]
  for (mask in c(FALSE,TRUE)) {
    path <- file.path(out,if(mask) "no_segdup" else "all")
    dir.create(path,showWarnings=FALSE)
    tracks <- if(mask) sd_tracks else e18_tracks
    expected <- d[,.(n_expected=sum(if (mask) clean else tested)),by=locus]
    z <- sd_pip_long(agg,mask)
    a <- sd_cs_long(x,mask)
    if (!mask && check_archive) sd_audit(run,z,a,matched,out)
    sd_background(z,tracks,expected,path)
    e18_pip_pool(z,tracks,path,sum(expected$n_expected>0))
    e18_cs_pool(a,path)
  }
  e18_mpra_report(rows,matched,out)
  # Reconstructed dosage comparators remain separate from native counts.
  subset <- d[,.(gene,tissue)]
  reduced <- lapply(rows[c("regions","overlaps","members","snps","mix_cs","additive_cs")],
    function(v) if(NROW(v)) as.data.frame(merge(data.table::as.data.table(v),subset,by=key)) else v)
  if (NROW(reduced$mix_cs)) mix18_export(reduced,file.path(out,"mix_vs_additive"))
  print(status)
  print(counts[cutoff==.5 & rule %in% c("original","any_member")])
  invisible(counts)
}
