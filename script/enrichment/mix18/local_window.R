#!/usr/bin/env Rscript
# Sensitivity to excluding broad intervals, using the archived GTEx scan.
# From the project root run Rscript --vanilla script/enrichment/mix18/local_window.R
# This summary does not touch saved fits or reconstruct missing SNP-level PIPs.
suppressPackageStartupMessages(library(data.table))
source("script/enrichment/mix18/analysis.R")

segdup_panel <- function(run) {
  # Keep zero-CS regions in the paired design. All four source rows (each
  # comparison includes additive) must have the same tested SNP denominator.
  s <- e18_support(run)
  keys <- c("gene","tissue","locus","n_common_snps")
  d <- fread(file.path(run,"purity_gt_0.5","regions.csv"),
             select=c(keys,"method","status","n_additive","n_slider"))[status=="comparable"]
  stopifnot(!anyDuplicated(d[,.(gene,tissue,method)]),nrow(d)==2L*nrow(s))
  d <- merge(d[method=="npmle",.(gene,tissue,locus,n_common_snps,
                               additive=n_additive,npmle=n_slider)],
             d[method=="unimodal",.(gene,tissue,locus,n_common_snps,
                                   check=n_additive,unimodal=n_slider)],
             by=keys,all=TRUE)
  d <- merge(s[,..keys],d,by=keys,all=TRUE)
  stopifnot(nrow(d)==nrow(s),!anyNA(d),all(d$additive==d$check),
            all(d$n_common_snps>0),sum(d$additive)==23895L,
            sum(d$npmle)==25875L,sum(d$unimodal)==25865L)
  d[,check:=NULL]

  # For each CS this is the background over *all* tested SNPs, including
  # those outside the set. Each tested denominator is annotation-complete.
  cs <- fread(file.path(run,"purity_gt_0.5","enrichment_signals.csv"),
              select=c("method","model","gene","tissue","locus","annotation","purity",
                       "n_tested","n_annotated","background"))[annotation=="segmental_duplication"]
  cs <- merge(cs,d[,..keys],by=c("gene","tissue","locus"))
  h <- cs$n_tested*cs$background
  stopifnot(all(cs$purity>.5),all(cs$n_tested==cs$n_common_snps),
            all(cs$n_annotated==cs$n_tested),all(is.finite(h)),
            all(abs(h-round(h))<1e-6),all(h>=0 & h<=cs$n_tested))
  cs[,hits:=round(h)]
  check <- cs[,.(hits=min(hits),max_hits=max(hits),
                 add1=sum(model=="additive" & method=="npmle"),
                 add2=sum(model=="additive" & method=="unimodal"),
                 s1=sum(model=="slider" & method=="npmle"),
                 s2=sum(model=="slider" & method=="unimodal")),by=.(gene,tissue,locus)]
  d <- merge(d,check,by=c("gene","tissue","locus"),all.x=TRUE)
  d[,has_cs:=(additive+npmle+unimodal)>0]
  active <- d[has_cs==TRUE]
  stopifnot(nrow(active)==nrow(check),all(active$hits==active$max_hits),
            all(active$additive==active$add1),all(active$add1==active$add2),
            all(active$npmle==active$s1),all(active$unimodal==active$s2))
  d[,c("max_hits","add1","add2","s1","s2"):=NULL]
  d[]
}

segdup_loci <- function(run,d,pip) {
  # Locus is the archived 1 Mb block containing the gene TSS. It is a
  # grouping variable, so tested cis SNPs can lie outside these boundaries.
  a <- pip[annotation=="segmental_duplication",
           .(tested=sum(tested),hits=sum(hits)),by=.(method,model,locus)]
  x <- a[,.(n=.N,common_n=min(tested),max_n=max(tested),
            hits=min(hits),max_hits=max(hits)),by=locus]
  x <- merge(x,d[,.(pairs=.N,observed=sum(as.numeric(n_common_snps)),
                    cs_window_hits=sum(hits,na.rm=TRUE)),by=locus],by="locus",all=TRUE)
  stopifnot(!anyNA(x),all(x$n==4L),all(x$common_n==x$max_n),all(x$hits==x$max_hits),
            all(x$common_n==x$observed),all(x$cs_window_hits<=x$hits),
            all(grepl("^chr[0-9]+_[0-9]+$",x$locus)))
  ann <- fread(file.path(run,"annotations.csv"))
  i <- which(ann$annotation=="segmental_duplication")
  stopifnot(length(i)==1L,ann$format[i]=="bed",ann$build[i]=="GRCh38",
            ann$tissue[i]=="*",ann$missing[i]=="zero")
  x[,chromosome:=sub("_.*","",sub("^chr","",locus))]
  x[,start0:=as.numeric(sub("^chr[0-9]+_","",locus))*1e6]
  x[,end0:=start0+1e6]
  # Overlap for zero-based half-open BED spans, including nested intervals.
  x[,bed_overlap:={
    intervals <- readRDS(file.path(run,"tracks",.BY$chromosome,paste0(i,".rds")))
    stopifnot(length(intervals$start)>0L,!is.unsorted(intervals$start),
              all(intervals$start<intervals$end))
    j <- findInterval(end0-1,intervals$start)
    j>0L & cummax(intervals$end)[pmax(j,1L)]>start0
  },by=chromosome]
  x[,.(locus,chromosome,start0,end0,bed_overlap,pairs,
       tested=common_n,segmental_hits=hits)]
}

segdup_counts <- function(x,rule) {
  out <- x[,.(hp_pairs=sum(has_cs),hp_genes=uniqueN(gene[has_cs]),
              hp_loci=uniqueN(locus[has_cs]),additive=sum(additive),
              npmle=sum(npmle),unimodal=sum(unimodal))]
  out[,filter:=rule]
  # A completely CS-free pair has no archived CS background. Such pairs
  # have zero contribution to every CS count and cannot bias their contrasts.
  if (rule=="no_tested_hit_in_pair") {
    out[,c("all_pairs","all_loci"):=list(NA_integer_,NA_integer_)]
  } else out[,c("all_pairs","all_loci"):=list(nrow(x),uniqueN(x$locus))]
  out[,npmle_net:=npmle-additive]
  out[,unimodal_net:=unimodal-additive]
  out[,npmle_gain_pct:=fifelse(additive>0,100*npmle_net/additive,NA_real_)]
  out[,unimodal_gain_pct:=fifelse(additive>0,100*unimodal_net/additive,NA_real_)]
  setcolorder(out,c("filter","all_pairs","all_loci"))
  out
}

segdup_intervals <- function(x,rule,draws=2000L) {
  counts <- x[,.(additive=sum(additive),npmle=sum(npmle),unimodal=sum(unimodal)),by=locus]
  setorder(counts,locus)
  mat <- as.matrix(counts[,.(additive,npmle,unimodal)])
  # Whole TSS blocks are drawn jointly for all three arms. Blocks that lack
  # CSs contribute 0 to both numerator and denominator in the pair analysis.
  vals <- replicate(draws,{
    n <- nrow(mat)
    y <- colSums(mat[sample.int(n,n,replace=TRUE),,drop=FALSE])
    if(y[1]==0) c(NA_real_,NA_real_) else 100*(y[-1]/y[1]-1)
  })
  rbindlist(lapply(1:2,function(j) {
    z <- vals[j,]
    q <- if (nrow(mat)>=2 && sum(is.finite(z))>=.9*draws)
      quantile(z,c(.025,.975),na.rm=TRUE,names=FALSE) else c(NA_real_,NA_real_)
    data.table(filter=rule,model=c("npmle","unimodal")[j],draws=draws,
               finite=sum(is.finite(z)),lo95_gain_pct=q[1],hi95_gain_pct=q[2])
  }))
}

segdup_window <- function(out="enrichment/comparison/mix18/segdup_window") {
  old <- getDTthreads()
  on.exit(setDTthreads(old))
  setDTthreads(min(4L,old))
  run <- file.path("slider_fit_npmle_unimod/summaries/followup/enrichment",e18_key)
  d <- segdup_panel(run)
  pip <- e18_pip_cache(run)
  loci <- segdup_loci(run,d,pip)
  no_tested <- loci[segmental_hits==0,locus]
  no_bed <- loci[bed_overlap==FALSE,locus]
  filters <- list(all=d,no_tested_hit_in_pair=d[hits==0],
                  no_tested_hit_in_locus=d[locus %in% no_tested],
                  no_bed_overlap_in_tss_bin=d[locus %in% no_bed],
                  neither_locus_hit_nor_bed_overlap=d[locus %in% intersect(no_tested,no_bed)])
  set.seed(1729)
  calls <- function(f) rbindlist(lapply(names(filters),function(k) f(filters[[k]],k)))
  tab <- calls(segdup_counts)
  ci <- calls(segdup_intervals)
  by_tissue <- calls(function(x,rule) x[,segdup_counts(.SD,rule),by=tissue])
  stopifnot(all(tab$additive<=tab$additive[1]),all(tab$npmle<=tab$npmle[1]),
            all(tab$unimodal<=tab$unimodal[1]),
            tab[filter=="no_tested_hit_in_locus",additive]<=tab[filter=="no_tested_hit_in_pair",additive])
  # The all_reported blocks retain complete bins for loci, with no per-SNP
  # linkage across annotations. Restrict whole loci and recompute backgrounds.
  profiles <- rbindlist(lapply(setdiff(names(filters),"no_tested_hit_in_pair"),function(k) {
    ids <- unique(filters[[k]]$locus)
    z <- pip[locus %in% ids & (model=="slider"|method=="npmle")]
    z[model=="slider",model:=method]
    y <- z[,.(tested=sum(tested),hits=sum(hits),selected=sum(tested[bin>=6]),
              selected_hits=sum(hits[bin>=6])),by=.(model,annotation)]
    stopifnot(nrow(y)==9L,all(y$tested==sum(as.numeric(filters[[k]]$n_common_snps))))
    y[,background:=hits/tested]
    y[,fraction:=fifelse(selected>0,selected_hits/selected,NA_real_)]
    y[,fold:=fifelse(background>0,fraction/background,NA_real_)]
    y[,filter:=k]
  }))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  for (name in c("tab","ci","by_tissue","profiles","loci")) {
    target <- switch(name,tab="cs_counts",ci="cs_gain_intervals",by_tissue="cs_by_tissue",
                     profiles="pip_ge_090",loci="locus_audit")
    fwrite(get(name),file.path(out,paste0(target,".csv")))
  }
  writeLines(c(paste("Verified archive",run),
     "Three-model sensitivity. One paired additive comparator, NPMLE and unimodal Slider. MIX is absent.",
     "All high-purity CSs use their archived native minimum absolute correlation > 0.5.",
     "Gain is 100 times (Slider CS count / additive CS count minus one). No refits.",
     "hp_pairs, hp_genes and hp_loci count support with at least one qualifying set in any model.",
     "no_tested_hit_in_pair excludes the entire gene-tissue pair when any tested SNP is duplicated.",
     "This uses the full tested-variant background, including variants outside every credible set.",
     "Pairs with no qualifying set contribute zero CSs in all arms. Their window backgrounds are",
     "unavailable from the high-purity signal table. Therefore all_pairs and all_loci are blank for that row.",
     "no_tested_hit_in_locus excludes a 1 Mb TSS grouping when any tested SNP in any linked window overlaps duplication.",
     "no_bed_overlap_in_tss_bin excludes a TSS bin intersecting any GRCh38 duplication BED interval, tested or otherwise.",
     "Cis windows can extend across a bin edge. These two locus rules therefore differ.",
     "neither_locus_hit_nor_bed_overlap requires both conditions.",
     "Intervals are descriptive paired percentile bootstraps of 1 Mb TSS blocks, 2,000 draws, seed 1729.",
     "Adjacent bins may overlap in tested SNPs. These intervals do not model residual cross-bin dependence.",
     "PIP >= 0.90 fractions recompute measured backgrounds on whole retained loci, including zero-CS pairs.",
     "Blocks contain separate per-track totals. They cannot remove duplicated SNPs individually within mixed bins.",
     "Exact masked per-SNP enrichment needs joint per-SNP data or re-tabulation of archived raw fits."),
     file.path(out,"README.txt"))
  print(tab)
  print(ci)
  invisible(tab)
}
if (sys.nframe()==0L) segdup_window()
