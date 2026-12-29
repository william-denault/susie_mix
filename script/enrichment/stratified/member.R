# Cross-tissue recurrence among high-purity Slider CS members.
# Source after library(data.table). Use member_report(sets, out), where sets
# contains matched sd_sets from the four-method run. Pass mpra as the closure
# produced by e18_mpra_reader. Never use the pre-ranked candidate subset.
member_files <- function(home="slider_fit_npmle_unimod") {
  methods <- c("npmle","unimodal")
  setNames(file.path(home,"summaries",methods,"vs_susie1.0","plot",
                     "multi_tissue_slider","high_purity_members.csv"), methods)
}

member_tracks <- c("phastcons_100way_element","dnase_cluster_pooled","segmental_duplication")

member_input <- function(path, method_id, sets, bed, mpra) {
  fields <- c("gene","tissue","snp","cs","purity","lead","pip","status",
              "lfsr","direction","method")
  d <- fread(path,select=fields)
  stopifnot(nrow(d)>0L, all(d$method==method_id), !anyDuplicated(d,by=c("gene","snp","tissue")),
            all(d$purity>.5), all(d$pip>=0 & d$pip<=1), !anyNA(d$lead),
            all(d$status %chin% c("ok","zero_mass","forced_delta_zero")),
            all(d[status=="ok",lfsr] %between% c(0,1)),
            all(d[status=="ok",direction] %chin% c("positive","negative","tied")))
  n <- nrow(d)
  full05 <- d[status=="ok" & lfsr<.05,.N,by=.(gene,snp)][N>=2,.N]
  key <- c("gene","tissue","cs")
  fields <- c(key,"purity","n_dup","lead_tied","lead",paste0("bg_",member_tracks),
              paste0("bg_clean_",member_tracks[1:2]))
  s <- sets[model==method_id,..fields]
  stopifnot(!anyDuplicated(s,by=key),all(s$purity>.5),all(s$n_dup>=0))
  z <- merge(d,s,by=key,suffixes=c("","_cs"))
  stopifnot(nrow(z)>0L, all(abs(z$purity-z$purity_cs)<1e-7), !anyNA(z$lead_tied))
  # mt_extract_tissue chose one CS per SNP and tissue by largest alpha
  # before examining lfsr. A contaminated chosen CS is never replaced.
  z[,untied:=lead & !lead_tied]
  z[,id:=match(snp,unique(snp))]
  ids <- unique(z$snp)
  # The SNP ID in the original membership retains the counted allele.
  # Require consistent coding across the cohort when reporting directions.
  canonical <- function(y) sub("_b38_[ACGT]+$","_b38",sub("^chr","",y))
  stopifnot(!anyDuplicated(canonical(ids)),
            all(canonical(z$lead_cs[z$lead])==canonical(z$snp[z$lead])))
  a <- bed(ids)[ids,member_tracks,drop=FALSE]
  stopifnot(!anyNA(a),all(a %in% 0:1))
  z[,dup:=as.logical(a[id,"segmental_duplication"])]
  stopifnot(!any(z$dup & z$n_dup==0))
  q <- data.table(method=method_id,input_rows=n,original_recurrent_005=full05,
       matched_rows=nrow(z),excluded_rows=n-nrow(z),estimable=sum(z$status=="ok"),
       forced_zero=sum(z$status=="forced_delta_zero"),zero_mass=sum(z$status=="zero_mass"),
       duplicated_position=sum(z$dup),cs_touches_duplication=sum(z$n_dup>0),
       tied_leads=sum(z$lead & z$lead_tied))
  assays <- if (!is.null(mpra)) setNames(lapply(c("Blood","Liver"),function(t) {
    v <- mpra(ids,t)
    stopifnot(identical(rownames(v),ids),ncol(v)==2L,all(is.na(v) | v %in% 0:1))
    v
  }),c("Blood","Liver"))
  list(rows=z[status=="ok"],tracks=a,assays=assays,qc=q)
}

# Keep only gene-SNP pairs with at least two opportunities to pass the
# specified lfsr cutoff in distinct tissues. Membership was deduplicated
# within tissue upstream and is checked again on input.
member_pairs <- function(d,tracks,masked) {
  bg <- paste0(if (masked) "bg_clean_" else "bg_",tracks)
  z <- d[,c("gene","id","tissue","lfsr","direction",bg),with=FALSE]
  z[,pair:=.GRP,by=.(gene,id)]
  p <- z[,lapply(.SD,mean),by=.(pair,gene,id),.SDcols=bg]
  setorder(p,pair)
  stopifnot(identical(p$pair,seq_len(nrow(p))))
  p[,eligible:=tabulate(z$pair,nrow(p))]
  p[,blood:=tabulate(z$pair[z$tissue=="Blood"],nrow(p))>0L]
  p[,liver:=tabulate(z$pair[z$tissue=="Liver"],nrow(p))>0L]
  clean <- p$eligible>=2L
  p <- p[clean]
  z <- z[clean[pair]]
  z[,pair:=match(pair,p$pair)]
  list(p=p,z=z,bg=bg)
}

member_classify <- function(x,cut) {
  p <- x$p
  z <- x$z[lfsr<cut]
  h <- tabulate(z$pair,nrow(p))
  plus <- tabulate(z$pair[z$direction=="positive"],nrow(p))
  minus <- tabulate(z$pair[z$direction=="negative"],nrow(p))
  stopifnot(all(plus+minus==h))
  list(h=h,plus=plus,minus=minus,
       group=list(eligible=rep(TRUE,nrow(p)),other=h<2L,no_signal=h==0L,
         one_tissue=h==1L,recurrent=h>=2L,concordant=h>=2L & (plus==0L | minus==0L),
         positive=h>=2L & minus==0L,negative=h>=2L & plus==0L,mixed=plus>0L & minus>0L))
}

member_stats <- function(p,a,bg,group,tag) {
  # Mean of SNP fractions per gene gives each gene the same contribution,
  # even when one broad set contributes hundreds of linked SNPs.
  reports <- lapply(names(group),function(k) {
    take <- group[[k]]
    gene <- p$gene[take]
    snps <- p$id[take]
    n <- length(gene)
    den <- length(take)
    g <- unique(gene)
    size <- tabulate(match(gene,g))
    counts <- data.frame(tag,group=k,pairs=n,unique_snps=uniqueN(snps),genes=length(g),
              eligible_pairs=den,percent_pairs=if(den) 100*n/den else NA_real_,
              largest_gene_pairs=if(n) max(size) else 0L)
    y <- a[snps,,drop=FALSE]
    b <- bg[take,,drop=FALSE]
    rates <- function(w) {
      if (!n) return(rep(NA_real_,ncol(a)))
      colSums(y*w)/sum(w)
    }
    w <- if (n) 1/size[match(gene,g)] else numeric()
    observed <- c(rates(rep(1,n)),rates(w))
    # In an extracted review.zip masked backgrounds are unavailable for
    # discarded CSs. Never silently restrict to just the available subset.
    expected <- if (n) c(colMeans(b),colSums(b*w)/sum(w)) else rep(NA_real_,2L*ncol(a))
    list(n=counts,stats=data.frame(counts,annotation=rep(colnames(a),2L),
         weighting=rep(c("gene_snp","equal_gene"),each=ncol(a)),
         annotated_pairs=rep(colSums(y),2L),fraction=observed,
         background=expected,fold_vs_tested=ifelse(expected>0,observed/expected,NA_real_)))
  })
  totals <- rbindlist(lapply(reports,"[[","n"))
  scores <- rbindlist(lapply(reports,"[[","stats"))
  other <- scores[group=="other",.(annotation,weighting,other_fraction=fraction)]
  scores <- merge(scores,other,by=c("annotation","weighting"))
  scores[,diff_vs_other_pp:=100*(fraction-other_fraction)]
  scores[,fold_vs_other:=ifelse(other_fraction>0,fraction/other_fraction,NA_real_)]
  list(n=totals,stats=scores)
}

member_assays <- function(p,groups,assays,tag) {
  # Restrict each cell line to pairs also eligible in the corresponding
  # tissue. Use one vote per unique SNP. If multiple genes classify that
  # SNP differently, any recurrent pairing takes precedence.
  rbindlist(lapply(names(assays),function(tissue) {
    available <- p[[tolower(tissue)]]
    eligible <- unique(p$id[available])
    repeated <- unique(p$id[available & groups$recurrent])
    remaining <- setdiff(eligible,repeated)
    a <- assays[[tissue]]
    sets <- list(eligible=eligible,recurrent=repeated,other=remaining)
    # Classify a measured SNP once even when it recurs at several genes.
    # Any conflicting qualifying sign puts the SNP in the mixed group.
    plus <- unique(p$id[available & (groups$positive | groups$mixed)])
    minus <- unique(p$id[available & (groups$negative | groups$mixed)])
    sets$positive <- setdiff(plus,minus)
    sets$negative <- setdiff(minus,plus)
    sets$mixed <- intersect(plus,minus)
    stopifnot(setequal(repeated,union(plus,minus)))
    rbindlist(lapply(names(sets),function(k) {
      ids <- sets[[k]]
      y <- a[ids,,drop=FALSE]
      denom <- colSums(!is.na(y))
      hits <- colSums(y,na.rm=TRUE)
      other <- a[remaining,,drop=FALSE]
      fraction <- ifelse(denom>0,hits/denom,NA_real_)
      bg <- colMeans(other,na.rm=TRUE)
      bg[!is.finite(bg)] <- NA_real_
      data.frame(tag,tissue=tissue,annotation=colnames(a),group=k,unique_snps=length(ids),
                 assayed=denom,hits=hits,fraction=fraction,other_fraction=bg,
                 fold_vs_other=ifelse(bg>0,fraction/bg,NA_real_),row.names=NULL)
    }))
  }))
}

member_report <- function(sets,out,paths=member_files(),
                          bed=mix18_bed_reader(mix18_bed_spec()),mpra=NULL,cuts=c(.01,.05,.10)) {
  stopifnot(length(paths)>0L,!is.null(names(paths)),!anyDuplicated(names(paths)),
            all(names(paths) %chin% c("npmle","unimodal")),all(file.exists(paths)),
            all(cuts>0 & cuts<.5),length(cuts)>0,!anyDuplicated(cuts))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  sets <- as.data.table(sets)
  qc <- reports <- list()
  for (m in names(paths)) {
    input <- member_input(paths[[m]],m,sets,bed,mpra)
    qc[[m]] <- input$qc
    for (mask in c("all","no_segdup_snp","no_segdup_cs")) {
      d <- switch(mask,all=input$rows,no_segdup_snp=input$rows[dup==FALSE],
                  no_segdup_cs=input$rows[n_dup==0])
      tracks <- if (mask=="all") member_tracks else member_tracks[1:2]
      a <- input$tracks[,tracks,drop=FALSE]
      support <- list(member=rep(TRUE,nrow(d)),untied_lead=d$untied,pip_ge_050=d$pip>=.50,
                      untied_lead_pip_ge_050=d$untied & d$pip>=.50,pip_ge_090=d$pip>=.90)
      for (mode in names(support)) {
        x <- member_pairs(d[support[[mode]]],tracks,mask!="all")
        p <- x$p
        bg <- as.matrix(p[,x$bg,with=FALSE])
        for (threshold in cuts) {
          h <- member_classify(x,threshold)
          tag <- data.frame(method=m,mask=mask,support=mode,cutoff=threshold)
          tab <- member_stats(p,a,bg,h$group,tag)
          if (!is.null(input$assays)) tab$mpra <- member_assays(p,h$group,input$assays,tag)
          take <- h$group$recurrent
          tab$candidates <- data.frame(tag[rep(1L,sum(take)),,drop=FALSE],gene=p$gene[take],
              snp=rownames(a)[p$id[take]],eligible_tissues=p$eligible[take],
              significant_tissues=h$h[take],positive=h$plus[take],negative=h$minus[take],
              stringsAsFactors=FALSE,row.names=NULL)
          reports[[length(reports)+1L]] <- tab
        }
      }
    }
    message("Member screen for ",m,": ",input$qc$matched_rows," matching gene-SNP-tissue records.")
  }
  write <- function(d,name) fwrite(d,file.path(out,paste0("member_",name,".csv")))
  write(rbindlist(qc),"qc")
  collect <- function(k) rbindlist(lapply(reports,"[[",k))
  counts <- collect("n")
  write(counts,"counts")
  write(collect("stats"),"enrichment")
  write(collect("candidates"),"candidates")
  if (!is.null(mpra)) write(collect("mpra"),"mpra")
  writeLines(c(
    "Each prior uses its full high_purity_members.csv on the common four-model support.",
    "The original screen contains only gene-SNP pairs repeated in high-purity CSs.",
    "original_recurrent_005 counts the original unpaired multi-tissue candidates at lfsr < 0.05.",
    "An eligible gene-SNP pair has an estimable delta in a CS of purity > 0.50 in at least two distinct tissues.",
    "Support restrictions on PIP and untied lead status apply in each tissue before eligibility and recurrence.",
    "Recurrent means conditional SNP delta lfsr strictly below cutoff in at least two eligible tissues.",
    "Other includes zero or one qualifying tissue. Concordant, positive, negative and mixed refer to qualifying tissues only.",
    "Signs use the saved counted allele. Opposite encoding reverses the sign. Donors can be shared across tissues.",
    "no_segdup_snp excludes overlapping SNP positions. no_segdup_cs excludes entire chosen CSs with any overlap.",
    "The original CS assignment by maximum alpha is fixed. Masks apply before counting eligible and significant tissues.",
    "gene_snp gives one vote to each gene-SNP pair. equal_gene averages the per-gene fractions within each group.",
    "Other fractions use other eligible pairs from the same method, mask, support and cutoff. Gene sets can differ.",
    "The local background for each pair is the mean of tested-window fractions over its eligible tissues.",
    "Masked windows exclude duplicated SNPs. Missing component backgrounds propagate to missing fold estimates.",
    "MPRA uses assayed unique SNPs with eligible Blood or Liver membership. Recurrence need not include that tissue among hits.",
    "A SNP with any recurrent pairing in the assay-eligible sample counts as recurrent. Unassayed SNPs are unknown.",
    "Conflicting recurrent signs at different genes put an assayed SNP in the mixed stratum.",
    "Counts and contrasts are descriptive. Linked variants in large shared sets can dominate pair-weighted estimates."
  ),file.path(out,"member_README.txt"))
  invisible(counts)
}

# Complementary CS-level screen. The SNP has to lead an untied CS in
# multiple tissues. A CS can be called even if its lead SNP is uncertain.
member_cs_leads <- function(sets,delta,out,mpra,bed=mix18_bed_reader(mix18_bed_spec())) {
  reports <- list()
  for (prior in c("npmle","unimodal")) {
    s <- sets[model==prior & lead_tied==FALSE]
    d <- delta[method==prior][s[,.(gene,tissue,cs)],on=.(gene,tissue,cs)]
    stopifnot(nrow(s)==nrow(d),!anyNA(d$cs_lfsr),all(is.finite(d$lead_pip)),
              all(cs_match_ids(d$lead_snp)==cs_match_ids(s$lead)))
    ids <- unique(d$lead_snp)
    a <- bed(ids)[,member_tracks,drop=FALSE]
    stopifnot(!anyNA(a),identical(rownames(a),ids))
    assays <- setNames(lapply(c("Blood","Liver"),function(t) mpra(ids,t)),c("Blood","Liver"))
    s[,':='(id=match(d$lead_snp,ids),lfsr=d$cs_lfsr,pip=d$lead_pip,
           direction=ifelse(d$cs_p_dominant_like>d$cs_p_recessive_like,"positive","negative"))]
    # Avoid counting multiple components with the same tissue lead twice.
    # Exclude that ambiguous tissue from this sensitivity, before masking.
    s[,unique_assignment:=.N==1L,by=.(gene,tissue,id)]
    s <- s[unique_assignment==TRUE]
    for (masked in c(FALSE,TRUE)) for (min_pip in c(0,.5,.9)) {
      keep <- s[pip>=min_pip & (!masked | n_dup==0)]
      tracks <- if (masked) member_tracks[1:2] else member_tracks
      xx <- member_pairs(keep,tracks,masked)
      p <- xx$p
      bg <- as.matrix(p[,xx$bg,with=FALSE])
      for (cut in c(.01,.05,.10)) {
        h <- member_classify(xx,cut)
        tag <- data.frame(method=prior,mask=if(masked) "no_segdup_cs" else "all",
                          min_pip=min_pip,cutoff=cut)
        r <- member_stats(p,a[,tracks,drop=FALSE],bg,h$group,tag)
        r$mpra <- member_assays(p,h$group,assays,tag)
        pick <- which(h$group$recurrent)
        r$candidates <- data.frame(tag[rep(1L,length(pick)),,drop=FALSE],
            gene=p$gene[pick],lead_snp=ids[p$id[pick]],eligible_tissues=p$eligible[pick],
            significant_tissues=h$h[pick],positive=h$plus[pick],negative=h$minus[pick],
            row.names=NULL)
        reports[[length(reports)+1L]] <- r
      }
    }
  }
  for (v in c("stats","mpra","candidates"))
    fwrite(rbindlist(lapply(reports,"[[",v)),file.path(out,paste0("cs_lead_",v,".csv")))
}
