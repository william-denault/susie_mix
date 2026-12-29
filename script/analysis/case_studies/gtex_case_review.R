#!/usr/bin/env Rscript
# Run in susie_mix with a fresh review ID. Only archived summaries are needed.
suppressPackageStartupMessages(library(data.table))
setDTthreads(3L)
case_review <- function(id) {
  stopifnot(length(id)==1L,grepl("^[a-z0-9_]+$",id))
  dest <- file.path("summary/analysis",id)
  if (file.exists(dest)) stop("Choose a fresh review id.")
  files <- character()
  read <- function(p,...) {
    stopifnot(length(p)==1L,file.exists(p))
    files <<- unique(c(files,p))
    fread(p,...)
  }
  key <- "e1997c7d83caa2c6e82a0fcef191cbf6"
  follow <- file.path("enrichment/comparison/mix18_followup",key,"20261225T224609_2437963/tables")
  paired <- read(file.path(follow,"cs/cs_membership.csv"))
  clean <- read(file.path(follow,"recurrence/member_counts.csv"))
  priors <- read("output/figure_manuscript/priors/prior_ranked.csv")
  stopifnot(nrow(priors)==27L,all(priors$cutoff==.3))
  study <- function(pr) {
    src <- file.path("slider_fit_npmle_unimod/summaries",pr,"vs_susie1.0")
    plot <- file.path(src,"plot")
    profile <- file.path(plot,"multi_tissue_slider")
    tail <- priors[,.(tissue,donors,prior_pct=get(paste0(pr,"_pct")))]
    calls <- read(file.path(plot,"slider_case_credible_sets.csv"))
    cases <- read(file.path(plot,"slider_case_index.csv"))
    audit <- read(file.path(plot,"slider_selection_audit.csv"))
    pages <- read(file.path(plot,"slider_page_index.csv"))
    pages <- pages[status=="ok" & folder %chin% c("slider_cs_lfsr_lt_0.05","slider_lead_lfsr_lt_0.05")]
    pages[,pdf:=file.path(plot,pdf)]
    setorder(pages,case_id,folder)
    pages <- unique(pages,by="case_id")[,.(case_id,pdf,page)]
    expr <- read(file.path("output/slider_expression",pr,"gene_tissue.csv"),
                 select=c("gene","tissue","n_hp","zero_fraction","mean_cpm"))
    fit <- cases[n_cs_lfsr05>0 | n_lead_lfsr05>0,
      .(case_id,gene,tissue,additive=n_cs_additive,slider=n_cs_slider,
        cs_calls=n_cs_lfsr05,lead_calls=n_lead_lfsr05)]
    stopifnot(!anyDuplicated(fit,by=c("gene","tissue")),nrow(fit)==nrow(pages),
      all(file.exists(unique(pages$pdf))),all(calls$method==pr),audit$n_delta_errors==0,
      expr[,sum(n_hp)]==if(pr=="npmle") 31895 else 31882)
    fit <- merge(merge(fit,pages,by="case_id"),tail,by="tissue")
    fit <- merge(fit,expr,by=c("gene","tissue"))
    d <- merge(fit,calls[,.(case_id,cs,n_snps,purity,lead_snp,lead_pip,
               lead_n0,lead_n1,lead_n2,lead_delta_mean,lead_delta_forced,lead_lfsr,
               cs_delta_mean,cs_lfsr)],by="case_id")
    stopifnot(nrow(fit)==nrow(pages),all(d$purity>.5),all(d$n_hp==d$slider),
      all(d$lead_n0+d$lead_n1+d$lead_n2==d$donors),
      all(d[,sum(cs_lfsr<.05)==cs_calls[1] && sum(lead_lfsr<.05,na.rm=TRUE)==lead_calls[1] && .N==slider[1],by=case_id]$V1),
      d[cs_lfsr<.05,.N]==audit$n_cs_lfsr05,d[lead_lfsr<.05,.N]==audit$n_lead_lfsr05)
    meta <- paired[method==pr,.(gene,tissue,cs,paper_class,n_dup,lead_tied,additive_lead_tied)]
    d <- merge(d,meta,by=c("gene","tissue","cs"),all.x=TRUE)
    stopifnot(all(is.na(d$additive)==is.na(d$n_dup)))
    # Compare positions only in pairs with exactly one high-purity CS per model.
    a <- read(file.path(src,"agreement_all_cs_tss_leads.csv"))[purity_pass==TRUE]
    pos <- function(x) as.integer(tstrsplit(x,"_",fixed=TRUE)[[2L]])
    one <- fit[additive==1 & slider==1,.(gene,tissue)]
    aa <- merge(one,a[model=="additive",.(gene,tissue,add_snp=lead_snp,add_tss_bp=tss_absolute_bp)])
    ss <- merge(one,a[model=="slider",.(gene,tissue,lead_snp,slider_tss_bp=tss_absolute_bp)])
    one <- merge(aa,ss,by=c("gene","tissue"))
    one[,gap_bp:=abs(pos(lead_snp)-pos(add_snp))]
    d <- merge(d,one,by=c("gene","tissue","lead_snp"),all.x=TRUE)
    stopifnot(d[!is.na(gap_bp),.N]==nrow(one),!anyDuplicated(d,by=c("case_id","cs")))
    d[,method:=pr]
    setorder(d,prior_pct,-donors,gene,cs)
    multi <- d[cs_calls>=2 & cs_lfsr<.05,.(method=pr,gene=gene[1],tissue=tissue[1],
       donors=donors[1],prior_pct=prior_pct[1],additive=additive[1],slider=slider[1],
       called=.N,distinct_leads=uniqueN(lead_snp),positive=sum(cs_delta_mean>0),
       negative=sum(cs_delta_mean<0),min_pip=min(lead_pip),min_class=min(lead_n0,lead_n1,lead_n2),
       zero_fraction=zero_fraction[1],pdf=pdf[1],page=page[1]),by=case_id]
    stopifnot(all(multi$called==2))

    # Group by gene and full SNP ID, including the counted allele.
    # Selection does not use the estimated direction.
    m <- read(file.path(profile,"high_purity_members.csv"),
      select=c("gene","tissue","snp","cs","lead","purity","pip","n0","n1","n2",
               "lfsr","delta_mean","direction","status","qualifies","method"))
    stopifnot(!nrow(read(file.path(profile,"extraction_errors.csv"))),
        all(m$purity>.5),all(m$method==pr),!anyDuplicated(m,by=c("gene","snp","tissue")))
    m <- m[status=="ok"]
    stopifnot(all(is.finite(m$lfsr)),all(m$qualifies==(m$lfsr<.05)),
              all(m[lfsr<.10,direction==ifelse(delta_mean>0,"positive","negative")]))
    summaries <- list()
    for (scope in c("member","lead","lead_pip50")) {
      a <- switch(scope,member=m,lead=m[lead==TRUE],lead_pip50=m[lead==TRUE & pip>=.50])
      eligible <- a[,.N,by=.(gene,snp)][N>=2,.N]
      for (cut in c(.01,.05,.10)) {
        z <- a[lfsr<cut,.(nt=.N,positive=sum(direction=="positive"),
                           negative=sum(direction=="negative")),by=.(gene,snp)][nt>=2]
        stopifnot(all(z$nt==z$positive+z$negative))
        summaries[[length(summaries)+1L]] <- z[,.(method=pr,support=scope,cutoff=cut,
           eligible=eligible,recurrent=.N,genes=uniqueN(gene),snps=uniqueN(snp),
           same=sum(positive*negative==0),all_positive=sum(negative==0),
           all_negative=sum(positive==0),mixed=sum(positive*negative>0),
           comparisons=sum(choose(nt,2)),opposite=sum(positive*negative))]
        if (scope=="member" && cut==.05) hits <- z
      }
    }
    metrics <- rbindlist(summaries)
    rk <- read(file.path(profile,"ranked_candidates.csv"))
    pairs <- merge(hits,rk[,.(gene,snp,n_tissues,n_lead,n_high_pip_lead,n_positive,n_negative,profile_page)],
                   by=c("gene","snp"))
    stopifnot(nrow(hits)==nrow(rk),nrow(pairs)==nrow(rk),
              all(pairs$positive==pairs$n_positive),all(pairs$negative==pairs$n_negative),
              all(pairs$nt==pairs$n_tissues),
              pairs[n_lead>=2,.N]==metrics[support=="lead" & cutoff==.05,recurrent])
    rec <- m[lfsr<.05][pairs,on=.(gene,snp),nomatch=0,.(method,gene,snp,tissue,cs,
      lead,pip,n0,n1,n2,delta_mean,lfsr,direction,profile_page)]
    rec <- merge(rec,tail,by="tissue")
    rec <- merge(rec,meta[,.(gene,tissue,cs,n_dup,lead_tied)],by=c("gene","tissue","cs"),all.x=TRUE)
    rec <- merge(rec,fit[,.(gene,tissue,pdf,page)],by=c("gene","tissue"),all.x=TRUE)
    stopifnot(nrow(rec)==sum(pairs$nt),all(rec[lead==TRUE,!is.na(pdf)]))
    setorder(rec,gene,snp,-lead,prior_pct,-donors)
    pairs[,method:=pr]
    masked <- clean[method==pr & support=="member" & mask=="no_segdup_cs" & cutoff==.05]
    check <- rec[n_dup==0,.(nt=.N,signs=uniqueN(direction)),by=.(gene,snp)]
    check <- check[nt>=2]
    stopifnot(nrow(check)==masked[group=="recurrent",pairs],
      check[signs==1,.N]==masked[group=="concordant",pairs])
    list(sets=d,multiple=multi,concordance=metrics,recurrent=pairs,qualifying_tissues=rec)
  }
  all <- lapply(c("npmle","unimodal"),study)
  dir.create(dest,recursive=TRUE)
  for(nm in names(all[[1]])) {
    tab <- rbindlist(lapply(all,"[[",nm))
    fwrite(tab,file.path(dest,paste0(nm,".csv")))
    if(nm=="concordance") print(tab)
    if(nm=="multiple") print(tab[,.(regions=.N,genes=uniqueN(gene),opposite=sum(positive==1)),by=method])
  }
  fwrite(data.table(file=files,md5=unname(tools::md5sum(files))),file.path(dest,"inputs.csv"))
  message("Tables in ",dest)
}
if(sys.nframe()==0L) case_review(commandArgs(TRUE))
