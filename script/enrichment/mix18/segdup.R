# Re-score the same SNPs before and after excluding genomicSuperDups.
# No refitting, PIP renormalization, CS trimming, or re-selection by purity.
sd_tracks <- c("phastcons_100way_element","dnase_cluster_pooled")
sd_dup <- "segmental_duplication"

# Preserve the manuscript's saved additive CSs. mix18_pair separately
# reconstructs additive dosage sets as the comparator for MIX overlap.
sd_reference <- function(fit,snps) {
  z <- e18_slider_reduce(fit,snps,NULL,"ok")
  a <- fit$alpha
  colnames(a) <- snps
  list(pip=setNames(z$pip,snps),alpha=a,sets=list(cs=z$cs),cs_summary=z$cs_summary)
}

# One vectorized pass per tissue, including regions with zero sets. The
# clean counts are intersections, not differences of annotation marginals.
sd_bins <- function(fits,a,keep) {
  stopifnot(identical(names(fits),e18_models),
            all(vapply(fits,function(f) identical(names(f$pip),rownames(a)),TRUE)))
  p <- unlist(lapply(fits,"[[","pip"),use.names=FALSE)
  stopifnot(all(is.finite(p)),all(p>=0 & p<=1+1e-8))
  b <- length(e18_bins)
  index <- findInterval(p,c(0,.001,.01,.1,.5,.9,1)) +
           rep(b*(seq_along(fits)-1L),each=nrow(a))
  count <- function(mask) tabulate(index[rep(mask,length(fits))],b*length(fits))
  z <- data.frame(model=rep(e18_models,each=b),bin=seq_len(b),
                  tested=tabulate(index,b*length(fits)),clean=count(keep))
  for (k in sd_tracks) {
    z[[k]] <- count(a[,k])
    z[[paste0("clean_",k)]] <- count(a[,k] & keep)
  }
  z[z$tested>0,,drop=FALSE]
}

sd_sets <- function(f,model,a,keep) {
  sets <- f$sets$cs
  if (!length(sets)) return(NULL)
  x <- f$cs_summary
  x <- x[x$retained,,drop=FALSE]
  idx <- if (model %in% c("mix","additive")) x$component else seq_len(nrow(x))
  q <- f$alpha[idx,,drop=FALSE]
  lead <- match(x$lead,rownames(a))
  stopifnot(identical(x$cs,names(sets)),all(x$purity>.5),all(lengths(sets)==x$n_snps),
            !anyNA(lead),identical(colnames(q),rownames(a)),all(abs(rowSums(q)-1)<1e-6))
  tied <- rowSums(q==q[cbind(seq_len(nrow(q)),lead)])>1L
  n_dup <- vapply(sets,function(j) sum(!keep[j]),integer(1))
  mass <- rowSums(q[,keep,drop=FALSE])
  stopifnot(all(mass[n_dup==0]>0),all(keep[lead[n_dup==0]]))
  z <- data.frame(model,cs=x$cs,purity=x$purity,n_snps=x$n_snps,
                  lead=x$lead,lead_tied=tied,lead_dup=!keep[lead],n_dup=n_dup,
                  mass_clean=mass,row.names=NULL)
  for (k in e18_tracks) {
    y <- a[,k]
    z[[k]] <- as.vector(q %*% y)
    z[[paste0("lead_",k)]] <- ifelse(tied,NA_real_,as.numeric(y[lead]))
    z[[paste0("bg_",k)]] <- mean(y)
    if (k==sd_dup) next
    # Condition the component on retained SNPs even if the removed mass
    # was entirely outside the CS. Suppress scores for discarded sets.
    z[[paste0("clean_",k)]] <- ifelse(n_dup==0,as.vector(q %*% (keep & y))/mass,NA_real_)
    z[[paste0("bg_clean_",k)]] <- if (any(keep)) mean(y[keep]) else NA_real_
  }
  z
}

sd_pair <- function(fits,annotation,tissue,mpra=NULL) {
  snps <- names(fits$additive$pip)
  a <- annotation[snps,e18_tracks,drop=FALSE]
  stopifnot(nrow(a)>0,!anyNA(a),is.logical(a))
  keep <- !a[,sd_dup]
  out <- list(sd_regions=data.frame(tested=length(keep),clean=sum(keep)),
              sd_bins=sd_bins(fits,a,keep))
  out$sd_sets <- do.call(rbind,lapply(e18_models,function(k) sd_sets(fits[[k]],k,a,keep)))
  if (!is.null(mpra)) {
    v <- mpra(snps,tissue)
    if (!is.null(v)) out <- c(out,e18_mpra_pair(fits,v,keep))
  }
  out
}

sd_gene <- function(id,inputs,context,datadir,ann,slider,support,mpra) {
  d <- support[.(id),nomatch=0L]
  cache <- new.env(parent=emptyenv())
  extra <- function(mix,ref,annotation,gene,tissue,x) {
    i <- match(tissue,d$tissue)
    snps <- names(ref$pip)
    if (is.na(i) || x$n_ind!=d$n_samples_additive[i] ||
        length(snps)!=d$n_common_snps[i]) return(list())
    if (is.null(cache$npmle)) {
      for (m in c("npmle","unimodal")) cache[[m]] <- e18_slider_gene(slider,gene,m)
    }
    fits <- list(additive=sd_reference(x$susie_add,snps),mix=mix)
    for (m in c("npmle","unimodal")) {
      record <- cache[[m]][[tissue]]
      f <- e18_slider_pair(record,snps,x$n_ind)
      if (!identical(f$status,"ok"))
        stop("Failed support audit for ",gene," / ",tissue," / ",m," / ",f$status)
      fits[[m]] <- f
    }
    stopifnot(identical(cache$npmle[[tissue]]$sample_ids,cache$unimodal[[tissue]]$sample_ids))
    sd_pair(fits,annotation,tissue,mpra)
  }
  mix18_gene(id,inputs,context,datadir,ann,extra=extra)
}

sd_base <- function(rows) rows[!grepl("^(sd|mpra)_",names(rows))]
