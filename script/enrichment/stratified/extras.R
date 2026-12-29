# Match Slider and collapsed MIX separately for each prior and region.
sx_ids <- c("gene","tissue","cs")
sx_members <- function(meta, paths) {
  stopifnot(setequal(names(paths),unique(meta$method)),!anyDuplicated(names(paths)),
            !anyDuplicated(meta,by=c("method",sx_ids)))
  rbindlist(lapply(names(paths),function(m) {
    raw <- fread(paths[[m]],select=c("gene","tissue","model","cs","n_snps","members","purity"))
    raw <- raw[model=="slider" & purity>.5]
    ids <- which(meta$method==m)
    r <- raw[meta[ids,..sx_ids],on=sx_ids]
    jj <- strsplit(r$members,";",fixed=TRUE)
    stopifnot(nrow(r)==length(ids),all(r$n_snps==meta$n_snps[ids]),all(lengths(jj)==r$n_snps))
    if ("purity" %in% names(meta)) stopifnot(all(abs(r$purity-meta$purity[ids])<1e-8))
    d <- data.table(i=rep(ids,lengths(jj)),snp=cs_match_ids(unlist(jj,use.names=FALSE)))
    stopifnot(!anyDuplicated(d,by=c("i","snp")))
    d[,':='(gene=meta$gene[i],tissue=meta$tissue[i],method=m)]
    d
  }))
}

sx_pick <- function(i,j,score) {
  # Maximize cardinality and then total Jaccard. Disjoint sets have no edge.
  a <- sort(unique(i)); b <- sort(unique(j))
  w <- matrix(0,length(a),length(b))
  where <- cbind(match(i,a),match(j,b))
  w[where] <- 1+min(length(a),length(b))+score
  selected <- sem_maximum_assignment(w)
  flag <- w*0
  flag[selected] <- 1
  as.logical(flag[where])
}

sx_match <- function(meta, sets, members, mix_members, mix_cs) {
  idx <- which(sets$model=="mix")
  shares <- c("additive_share","dominant_share","recessive_share","nonadditive_share")
  stopifnot(!anyDuplicated(mix_cs,by=sx_ids),all(shares %in% names(mix_cs)))
  q <- mix_cs[sets[idx,..sx_ids],on=sx_ids]
  stopifnot(nrow(q)==length(idx),all(q$retained),all(q$n_snps==sets$n_snps[idx]),
            all(abs(q$purity-sets$purity[idx])<1e-8),
            all(as.matrix(q[,..shares]) %between% c(0,1+1e-8)),
            all(abs(q$additive_share+q$nonadditive_share-1)<1e-8),
            all(abs(q$dominant_share+q$recessive_share-q$nonadditive_share)<1e-8))
  q[,j:=idx]
  mm <- merge(mix_members,q[,.(gene,tissue,cs,j)],by=sx_ids)
  mm[,snp:=cs_match_ids(snp)]
  stopifnot(!anyNA(mm$j),!anyDuplicated(mm,by=c("j","snp")),
            all(tabulate(mm$j,nbins=nrow(sets))[idx]==q$n_snps))
  edges <- merge(members,mm[,.(gene,tissue,snp,j)],
                 by=c("gene","tissue","snp"),allow.cartesian=TRUE)
  if (!nrow(edges)) stop("No Slider / MIX overlaps. Verify identifier harmonization.")
  e <- edges[,.(overlap=.N),by=.(gene,tissue,method,i,j)]
  e[,jaccard:=overlap/(meta$n_snps[i]+sets$n_snps[j]-overlap)]
  stopifnot(all(e$jaccard>0 & e$jaccard<=1))
  e[,chosen:=if (.N==1L) TRUE else sx_pick(i,j,jaccard),by=.(method,gene,tissue)]
  e <- e[chosen==TRUE]
  stopifnot(!anyDuplicated(e$i),!anyDuplicated(e,by=c("method","j")))
  e[,':='(slider_cs=meta$cs[i],mix_cs=sets$cs[j],locus=meta$locus[i],
           cs_lfsr=meta$cs_lfsr[i],direction=meta$direction[i],paper_class=meta$paper_class[i],
           size_slider=meta$n_snps[i],size_mix=sets$n_snps[j],
           changed_lead=ifelse(meta$lead_tied[i]|sets$lead_tied[j],NA,
             meta$lead_snp[i]!=cs_match_ids(sets$lead[j])),
           both_clean=meta$n_dup[i]==0 & sets$n_dup[j]==0)]
  for (col in shares)
    set(e,j=col,value=q[[col]][match(e$j,idx)])
  e[]
}

sx_strata <- function(d) {
  rbindlist(lapply(cs_thresholds,function(cut) {
    a <- copy(d)
    a[,':='(cutoff=cut,group=ifelse(cs_lfsr<cut,direction,"other"))]
    b <- a[cs_lfsr<cut]
    b[,group:="called"]
    rbind(a,b)
  }))
}

sx_interval <- function(x,block) {
  stopifnot(all(is.finite(x)),!anyNA(block))
  avg <- mean(x)
  g <- rowsum(x-avg,block)
  b <- nrow(g)
  se <- if (b>=2) sqrt(b/(b-1)*sum(g^2))/length(x) else NA_real_
  list(sets=length(x),blocks=b,estimate_pp=100*avg,
       low_pp=100*(avg-1.96*se),high_pp=100*(avg+1.96*se))
}

sx_compare <- function(edges, sets, meta) {
  s <- sets[meta[,.(gene,tissue,cs,model=method)],on=.(gene,tissue,cs,model),which=TRUE]
  stopifnot(!anyNA(s),length(s)==nrow(meta))
  d <- rbindlist(lapply(c(FALSE,TRUE),function(clean) {
    e <- edges[!clean | both_clean]
    rbindlist(lapply(cs_tracks[1:2],function(annotation) {
      rbindlist(lapply(c("full","lead"),function(score) {
        v <- sets[[paste0(if (score=="lead") "lead_" else if (clean) "clean_" else "",annotation)]]
        z <- e[,.(method,locus,cs_lfsr,direction,paper_class,changed_lead,
                  slider=v[s[i]],mix=v[j],jaccard,nonadditive_share)]
        # Ties are ineligible for the lead comparison. A missing annotation
        # in any other pair must not silently alter its denominator.
        if (score=="lead") z <- z[!is.na(changed_lead)]
        stopifnot(all(is.finite(z$slider)),all(is.finite(z$mix)))
        z[,':='(mask=if(clean) "no_segdup" else "all",track=annotation,estimand=score)]
        z
      }))
    }))
  }))
  d <- sx_strata(d)
  out <- function(x) x[,c(list(slider=mean(slider),mix=mean(mix),
           mean_jaccard=mean(jaccard),mean_mix_nonadditive_share=mean(nonadditive_share)),
           sx_interval(slider-mix,locus)),by=.(method,mask,track,estimand,cutoff,group,stratum)]
  rbind(out(d[,stratum:="all"]),out(d[,stratum:=paper_class]),
        out(d[,stratum:=ifelse(is.na(changed_lead),"tie",ifelse(changed_lead,"changed_lead","same_lead"))]))
}

sx_report <- function(meta, sets, paths, tab, mixdir, mpra, out) {
  members <- sx_members(meta,paths)
  e <- sx_match(meta,sets,members,
        fread(file.path(mixdir,"members.csv"),select=c(sx_ids,"snp")),
        fread(file.path(mixdir,"mix_cs.csv")))
  fwrite(e[,!c("i","j"),with=FALSE],file.path(out,"slider_mix_pairs.csv"),na="NA")
  fwrite(sx_compare(e,sets,meta),file.path(out,"slider_minus_mix.csv"),na="NA")
  fwrite(sx_mpra(meta,members,mpra,fread(file.path(tab,"mpra_background.csv"))),
         file.path(out,"mpra_by_cs.csv"),na="NA")
}
