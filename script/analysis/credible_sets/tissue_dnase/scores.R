# The same gene, tissue, SNPs and covariate adjustments are used on both sides.
read_pairs <- function(root) {
  p <- read.csv(file.path(root,"changed.csv"),na.strings=c("","NA"),stringsAsFactors=FALSE)
  p$id <- seq_len(nrow(p))
  stopifnot(all(p$matched & p$untied & !p$same_lead),all(p$n_intersection>0),
    all(p$slider_purity>.5 & p$additive_purity>.5),
    !anyNA(p$cs_lfsr), all(p$cs_lfsr>=0 & p$cs_lfsr<=1),
    !anyDuplicated(p[c("method","gene","tissue","slider_cs")]),
    !anyDuplicated(p[c("method","gene","tissue","additive_cs")]),
    all(p$clean==(p$slider_n_dup==0 & p$additive_n_dup==0)),
    nrow(p)==1740L,sum(p$method=="npmle")==875L,sum(p$method=="unimodal")==865L,
    length(unique(p$gene))==691L)
  p
}

read_peaks <- function(root) {
  d <- file.path(root,"tracks")
  m <- read.csv(file.path(d,"manifest.csv"),stringsAsFactors=FALSE)
  stopifnot(nrow(m)==27,!anyDuplicated(m$tissue),sum(m$status=="ok")==22L)
  ok <- which(m$status=="ok")
  setNames(lapply(ok,function(i) {
    stopifnot(grepl("^[a-z_]+[.]bed[.]gz$",m$path[i]))
    con <- gzfile(file.path(d,m$path[i]),open="rt")
    on.exit(close(con))
    x <- read.table(con,sep="\t",header=FALSE,comment.char="",quote="",
          colClasses=c("character","integer","integer"),col.names=c("chr","start","end"))
    stopifnot(nrow(x)==m$intervals[i],!anyNA(x),all(x$start>=0 & x$end>x$start),
              sum(x$end-x$start)==m$covered_bp[i])
    lapply(split(seq_len(nrow(x)),x$chr),function(j) {
      stopifnot(all(diff(x$start[j])>0),all(head(x$end[j],-1)<=tail(x$start[j],-1)))
      list(start=x$start[j],end=x$end[j])
    })
  }),m$tissue[ok])
}

# Primary adjustment: compare each SNP to all tested SNPs in the same
# gene-tissue window, absolute TSS distance band and MAF band. Subtract the
# background once per SNP before weighting by each component. Each pair
# retains weight 1. Re-estimate the background after masking.
cells <- function(dist,maf) {
  d <- findInterval(dist,c(1000,5000,10000,25000,50000,100000,250000))
  f <- findInterval(maf,c(.05,.10,.20,.30,.40))
  1L+d+8L*f
}
adjust_scores <- function(Y,dist,maf) {
  stopifnot(all(is.finite(dist)),all(is.finite(maf)),all(dist>=0),all(maf>0 & maf<=.5))
  bin <- cells(dist,maf)
  i <- match(bin,unique(bin))
  count <- tabulate(i)
  expectation <- rowsum(Y,i,reorder=FALSE)/count
  # Alternate continuous, additive linear projection local to this window.
  # Fixed spline knots avoid data-driven cutoffs. QR handles dependent columns.
  D <- splines::ns(log1p(dist),knots=log1p(c(1000,10000,100000)),
                   Boundary.knots=log1p(c(0,max(500000,dist))))
  F <- splines::ns(maf,knots=c(.1,.25,.4),Boundary.knots=c(0,.5))
  q <- qr(cbind(1,D,F))
  list(stratified=Y-expectation[i,,drop=FALSE],spline=qr.resid(q,Y),
       support=count[i])
}

# A component may place substantial probability outside the reported set.
# Each side always sums to one, separately after excluding duplicated SNPs.
score_window <- function(x,row,tracks) {
  stopifnot(length(unique(x$chr))==1L,all(is.finite(x$maf)),
    !anyNA(x$pooled), !anyNA(x$dup),sum(x$additive_lead)==1L,sum(x$slider_lead)==1L)
  available <- row$tissue %in% names(tracks)
  Y <- cbind(pooled=as.numeric(x$pooled))
  if(available) {
    T <- vapply(tracks,td_contains,logical(nrow(x)),chr=x$chr[1],bp=x$bp)
    selected <- T[,row$tissue]
    # Extra sensitivity to distinguish tissue-matched from tissue-exclusive peaks.
    Y <- cbind(Y,matched=as.numeric(selected),exclusive=as.numeric(selected & rowSums(T)==1L))
  }
  pieces <- list()
  for(mask in if(row$clean) c("all","no_segdup") else "all") {
    take <- if(mask=="all") rep(TRUE,nrow(x)) else !x$dup
    z <- x[take,,drop=FALSE]
    h <- Y[take,,drop=FALSE]
    stopifnot(sum(z$additive_lead)==1L,sum(z$slider_lead)==1L)
    W <- cbind(z$additive,z$slider,as.numeric(z$additive_lead),as.numeric(z$slider_lead))
    mass <- colSums(W)
    stopifnot(all(mass>.94 & mass<1+1e-6))
    W <- sweep(W,2,mass,"/")
    matrices <- list(raw=h)
    support <- rep(NA_integer_,nrow(z))
    if(!anyNA(z$dist)) {
      adj <- adjust_scores(h,z$dist,z$maf)
      support <- adj$support
      matrices$stratified <- adj$stratified
      matrices$spline <- adj$spline
    }
    stopifnot(!anyNA(z$dist) || all(is.na(z$dist)))
    weak <- as.numeric(crossprod(W,as.numeric(support<5L)))
    singleton <- as.numeric(crossprod(W,as.numeric(support==1L)))
    pieces[[mask]] <- do.call(rbind,lapply(names(matrices),function(k) {
      s <- crossprod(W,matrices[[k]])
      idx <- rep(c(1L,3L),times=ncol(s))
      j <- rep(seq_len(ncol(s)),each=2L)
      data.frame(id=row$id,mask=mask,annotation=colnames(h)[j],
        endpoint=rep(c("posterior","lead"),ncol(s)),adjustment=k,
        a=s[cbind(idx,j)],b=s[cbind(idx+1L,j)],
        a_sparse=weak[idx],b_sparse=weak[idx+1L],
        a_singleton=singleton[idx],b_singleton=singleton[idx+1L],
        retained_a=mass[1],retained_b=mass[2],
        additive_lead_maf=z$maf[z$additive_lead],slider_lead_maf=z$maf[z$slider_lead],
        tss=z$tss[1],scan_tss=z$scan_tss[1],n_snps=nrow(z),row.names=NULL)
    }))
  }
  out <- do.call(rbind,pieces)
  stopifnot(all(is.finite(out$a)),all(is.finite(out$b)))
  rownames(out) <- NULL
  out
}

# Can be run locally with only the public tracks and the paired lead table.
lead_preview <- function(p,tracks) {
  test <- function(snp,t) {
    parts <- strsplit(snp,"_",fixed=TRUE)
    chr <- vapply(parts,"[","",1L)
    bp <- as.integer(vapply(parts,"[","",2L))
    out <- rep(NA,length(bp))
    for (tissue in names(tracks)) for (c in unique(chr[t==tissue])) {
      j <- which(t==tissue & chr==c)
      out[j] <- td_contains(tracks[[tissue]],c,bp[j])
    }
    out
  }
  a <- test(p$additive_lead,p$tissue)
  b <- test(p$slider_lead,p$tissue)
  stopifnot(all(is.na(a)==is.na(b)),all(!is.na(a)==(p$tissue %in% names(tracks))))
  data.frame(p[c("id","gene","tissue","method","cs_lfsr","locus","clean","additive_lead","slider_lead")],
             a=as.numeric(a),b=as.numeric(b))
}
preview_summary <- function(preview) {
  z <- list()
  for(m in c("npmle","unimodal")) for(mask in c("all","no_segdup")) {
    x <- preview[preview$method==m & !is.na(preview$a) & (preview$clean | mask=="all"),]
    ss <- strata(x)
    z[[paste(m,mask)]] <- data.frame(method=m,mask=mask,summary_rows(x),
      additive_n=sapply(ss,function(k)sum(x$a[k])),slider_n=sapply(ss,function(k)sum(x$b[k])),
      gains=sapply(ss,function(k)sum(x$b[k]>x$a[k])),losses=sapply(ss,function(k)sum(x$b[k]<x$a[k])),
      row.names=NULL)
  }
  do.call(rbind,z)
}