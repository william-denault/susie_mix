# Rebuild the same SNP-first CSs used by mix_snp_fit() without rereading PLINK.
# The source release computed dosage LD. Check every component against that
# release before importing its purity. Early rejection can leave purity NA.
mx_cached <- function(x, saved) {
  f <- x$weighted_fit_mix
  a <- f$alpha
  snps <- as.character(x$add_predictor_map$snp)
  m <- x$mix_predictor_map
  stopifnot(is.matrix(a),nrow(a)==length(f$V),all(is.finite(f$V)),ncol(a)==nrow(m),
            !anyDuplicated(snps),all(is.finite(a)),all(a>=0),all(abs(rowSums(a)-1)<1e-7))
  alpha <- matrix(0,nrow(a),length(snps),dimnames=list(NULL,snps))
  for (type in c("additive","recessive","dominant")) {
    j <- which(m$coding==type)
    s <- match(m$snp[j],snps)
    stopifnot(!anyNA(s),!anyDuplicated(s),type!="additive" || length(j)==length(snps))
    alpha[,s] <- alpha[,s,drop=FALSE]+a[,j,drop=FALSE]
  }
  stopifnot(all(abs(rowSums(alpha)-1)<1e-7))
  active <- which(f$V>1e-9)
  sets <- list()
  for (ell in active) {
    q <- alpha[ell,]
    ord <- order(-q,seq_along(q))
    j <- sort(ord[seq_len(match(TRUE,cumsum(q[ord])>=.95,nomatch=sum(q>0)))])
    if (!any(vapply(sets,identical,logical(1),j))) sets[[paste0("L",ell)]] <- j
  }
  stopifnot(length(sets)==nrow(saved),!anyDuplicated(saved$cs))
  if (!length(sets)) return(NULL)
  i <- match(names(sets),saved$cs)
  stopifnot(!anyNA(i))
  d <- as.data.frame(saved)[i,,drop=FALSE]
  pip <- setNames(-expm1(colSums(log1p(-pmin(alpha[active,,drop=FALSE],1)))),snps)
  stopifnot(identical(as.character(d$cs),names(sets)),all(paste0("L",d$component)==d$cs),
            all(lengths(sets)==d$n_snps),all(d$retained==(is.finite(d$purity) & d$purity>.5)))
  for (k in seq_along(sets)) {
    ids <- sets[[k]]
    prob <- alpha[d$component[k],ids]
    lead <- snps[ids[which.max(prob)]]
    stopifnot(lead==d$lead[k],abs(pip[lead]-d$lead_pip[k])<1e-7,abs(sum(prob)-d$alpha[k])<1e-7)
  }
  list(alpha=alpha,all_cs=sets,cs_summary=d,pip=pip)
}

mx_gwas <- function(archive) {
  g <- fread(file.path(archive,"gwas.csv"),colClasses="character")
  s <- fread(file.path(archive,"inputs.csv"),select=c("path","bytes","md5"))
  stopifnot(nrow(g)>0L,!anyDuplicated(g,by=c("gene","trait")),all(g$build=="GRCh38"),
            all(g$format=="susie_rss"),!anyDuplicated(g$path))
  idx <- match(g$path,s$path)
  stopifnot(!anyNA(idx),!anyNA(s$md5[idx]))
  g[,':='(checksum=s$md5[idx],size=s$bytes[idx])]
  g
}

mx_gene <- function(id, meta, cfg) {
  g <- meta$gwas[.(id),nomatch=0L]
  d <- meta$regions[.(id),nomatch=0L]
  sc <- meta$mix[.(id),nomatch=0L]
  stopifnot(nrow(g)>0,nrow(d)>0,all(d$gene==id),uniqueN(d$locus)==1L,
            all(file.size(g$path)==g$size),all(unname(tools::md5sum(g$path))==g$checksum))
  evidence <- fu_gwas(as.data.frame(g),as.character(d$chromosome[1]))
  masked <- mx_mask_gwas(evidence,cfg$annotate)
  same <- identical(masked,evidence)
  joined <- em_join_gene(file.path(cfg$iteration_dir,"results",paste0(id,".rds")),cfg)
  stopifnot(is.null(joined[["error"]]),all(d$tissue %in% names(joined)))
  rows <- lapply(seq_len(nrow(d)),function(i) {
    t <- d$tissue[i]
    x <- joined[[t]]
    stopifnot(isTRUE(x$n_ind==d$n_ind[i]),nrow(x$add_predictor_map)==d$n_snps[i])
    cache <- mx_cached(x,sc[tissue==t])
    mix <- mc18_fit(x,collapsed=cache)
    lapply(list(NULL,.5),function(cut) {
      compare <- function(ev) mc18_analyze(id,t,x,mix,d$locus[i],ev,
                                           min_purity=cut,config=meta$settings)
      a <- compare(evidence)
      b <- if (same) a else compare(masked)
      a$masked_pairs <- b$coloc_pairs
      a$masked_changes <- b$coloc_changes
      a
    })
  })
  result <- mx_bind(do.call(c,rows))
  result$masked_slider <- mx_mask_slider(result,cfg$slider,id,joined,evidence,masked,meta$settings)
  result
}

mx_bind <- function(xs) {
  keys <- c("regions","coloc_pairs","coloc_changes","masked_pairs","masked_changes","masked_slider")
  setNames(lapply(keys,function(k)
    rbindlist(lapply(xs,"[[",k),use.names=TRUE,fill=TRUE)),keys)
}

mx_index <- function(meta) {
  setkey(meta$mix,gene)
  setkey(meta$regions,gene)
  setkey(meta$gwas,gene)
  meta
}

mx_analyze <- function(meta, ids, context) {
  meta <- mx_index(meta)
  context$annotate <- mix18_bed_reader(mix18_bed_spec())
  context$slider <- e18_slider_context()
  rows <- vector("list",length(ids))
  for (i in seq_along(ids)) {
    if (i%%10L==1L) message("Gene ",i," of ",length(ids),"  ",ids[i])
    rows[[i]] <- tryCatch(mx_gene(ids[i],meta,context),
      error=function(e) stop("MIX coloc failed for ",ids[i],"  ",conditionMessage(e),call.=FALSE))
  }
  mx_bind(rows)
}
