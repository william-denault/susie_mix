# Historical purity throughout. "all" refers to no LD screen on active 95% sets.
source("script/simulation_slider_small_delta/summaries.R")
hp_root <- "output/slider_small_delta/paired_snp_full/summary"
hp_files <- file.path(hp_root,c("replicates.rds","mix_comparison.rds","purity_pooled.csv",
    "mix_native.csv","npmle/by_causal_count_and_pve.csv","uniform/by_causal_count_and_pve.csv",
    "npmle/pooled.csv","uniform/pooled.csv"))
hp_cut <- c("none","50","60","70","80","90","95","99")

hp_inputs <- function() {
  r <- readRDS(hp_files[1])
  mix <- readRDS(hp_files[2])$coding_first
  arm <- split(r$performance,r$performance$method)
  # The ordinary 'mix' performance in this rerun is SNP-first. Replace it.
  arm$mix <- mix
  names(arm)[names(arm)=="slider"] <- "npmle"
  arm <- arm[c("additive","npmle","uniform","mix")]
  audit <- split(r$purity,r$purity$method)
  names(audit)[names(audit)=="slider"] <- "npmle"
  a <- arm$additive
  id <- function(x) (x$rep_id-1L)*140L+x$cell
  stopifnot(nrow(a)==56000,!anyDuplicated(id(a)),all(a$k==a$n_truth),
    sum(a$scenario=="0.00")==6400, all((a$cell>124)==(a$scenario=="0.00")),
    all(a$block==ceiling(a$rep_id/2)),all(table(a$rep_id)==140))
  for(x in c(arm,audit)) for(n in c("rep_id","cell","k","n_truth","pve","scenario","block"))
    stopifnot(nrow(x)==nrow(a),all(x[[n]]==a[[n]]))
  truth <- subset(r$effects,method=="additive")
  j <- match(id(truth),id(a))
  stopifnot(!anyNA(j),all(tabulate(j,nrow(a))==a$k),
            !anyDuplicated(truth[c("rep_id","cell","causal")]),
            all((truth$delta==0)==(truth$scenario=="0.00")))
  for (m in names(arm)) {
    x <- arm[[m]]
    if (m!="mix") {
      p <- audit[[m]]
      for (n in c("n_cs","covered","recovered")) {
        stopifnot(all(p[[paste0("native_",n)]]==x[[n]]))
        x[[paste0(n,"none")]] <- p[[paste0("all_",n)]]
      }
      x$size_none <- p$all_size_sum
    }
    if (m %in% c("npmle","uniform")) {
      f <- r$effects[r$effects$method==if(m=="npmle")"slider" else "uniform",]
      for(n in c("rep_id","cell","causal","delta","beta_sign","maf"))
        stopifnot(all(f[[n]]==truth[[n]]))
      x$gained <- tabulate(j[f$recovered & !truth$recovered],nrow(a))
      x$lost <- tabulate(j[!f$recovered & truth$recovered],nrow(a))
      stopifnot(all(x$gained-x$lost==x$recovered-a$recovered))
    }
    for(n in c("n_cs","covered","recovered")) x[[paste0(n,50)]] <- x[[n]]
    for(n in c("n_cs","covered","recovered")) {
      cuts <- if(m=="mix") hp_cut[-1] else hp_cut
      y <- as.matrix(x[paste0(n,cuts)])
      stopifnot(all(y>=0),all(y[,-1]<=y[,-ncol(y)]))
    }
    arm[[m]] <- x
  }
  list(arm=arm,audit=audit)
}

hp_groups <- function(a) {
  all <- list()
  for (s in c(sort(unique(a$scenario)),"nonzero","full")) {
    base <- switch(s,nonzero=which(a$scenario!="0.00"),full=seq_len(nrow(a)),which(a$scenario==s))
    for(k in c("all",1:4)) for(p in c("all",10,20,30,40)) {
      i <- base[(k=="all"|a$k[base]==k)&(p=="all"|round(a$pve[base]*100)==p)]
      if(length(i)) all[[paste(s,k,p,sep="/")]] <- i
    }
  }
  all
}

# All contrasts pair the same simulated phenotypes and keep signs in blocks.
hp_summary <- function(dat) {
  a <- dat$arm$additive
  groups <- hp_groups(a)
  chunks <- lapply(names(groups),function(tag) {
    parts <- strsplit(tag,"/",fixed=TRUE)[[1]]
    i <- groups[[tag]]
    k <- a$k[i]
    B <- a$block[i]
    R <- function(x,den) sd_ratio(x,den,B)
    ci <- function(x,y,scale=100) unname(scale*sd_interval(x,y)[c(1,3,4)])
    rates <- function(x,t) {
      n <- x[[paste0("n_cs",t)]][i]
      h <- x[[paste0("covered",t)]][i]
      r <- x[[paste0("recovered",t)]][i]
      stopifnot(length(n)==length(i),all(h<=n),all(r<=k))
      v <- list(n=n,h=h,r=r,power=R(r,k),coverage=R(h,n),total=R(n,rep(1,length(k))))
      if(!is.null(x$n_csnone)) {
        v$share <- R(n,x$n_csnone[i])
        v$keep <- R(r,x$recoverednone[i])
        v$change <- R(r-x$recoverednone[i],k)
      }
      v
    }
    bycut <- lapply(hp_cut,function(t) {
      ref <- rates(a,t)
      methods <- if(t=="none")names(dat$arm)[1:3] else names(dat$arm)
      rows <- lapply(methods,function(m) {
        x <- dat$arm[[m]]
        y <- if(m=="additive") ref else rates(x,t)
        dg <- ci(y$power,ref$power)
        dc <- ci(y$coverage,ref$coverage)
        dn <- ci(y$total,ref$total,length(i))
        na <- rep(NA_real_,3)
        share <- retention <- size <- purity <- NA_real_
        ds <- dr <- dd <- na
        if (m!="mix") {
          share <- y$share$value*100
          retention <- y$keep$value*100
          ds <- ci(y$share,ref$share)
          dr <- ci(y$keep,ref$keep)
          dd <- ci(y$change,ref$change)
          if (t=="none") size <- sum(x$size_none[i])/sum(y$n)
        }
        if(t=="50") {
          size <- sum(x$size_sum[i])/sum(y$n)
          purity <- sum(x$purity_sum[i])/sum(y$n)
        }
        gains <- losses <- low <- low_hit <- smaller <- strict <- NA_real_
        if(t=="50" && m %in% c("npmle","uniform")) {
          gains <- sum(x$gained[i])
          losses <- sum(x$lost[i])
          p <- dat$audit[[m]]
          low <- sum(p$overlap_low_only[i])
          low_hit <- sum(p$low_covered[i])
          smaller <- sum(p$low_smaller[i])
          strict <- sum(p$low_subset[i])
        }
        c(sets=sum(y$n),covered=sum(y$h),uncovered=sum(y$n-y$h),recovered=sum(y$r),
          power=y$power$value*100,coverage=y$coverage$value*100,share=share,retention=retention,
          gain=dg[1],gain_lo=dg[2],gain_hi=dg[3],coverage_diff=dc[1],coverage_lo=dc[2],coverage_hi=dc[3],
          set_diff=sum(y$n-ref$n),set_lo=dn[2],set_hi=dn[3],covered_diff=sum(y$h-ref$h),
          uncovered_diff=sum(y$n-y$h-ref$n+ref$h),recovered_diff=sum(y$r-ref$r),
          share_diff=ds[1],share_lo=ds[2],share_hi=ds[3],retention_diff=dr[1],retention_lo=dr[2],
          retention_hi=dr[3],change=dd[1],change_lo=dd[2],change_hi=dd[3],
          more=sum(y$n>ref$n),fewer=sum(y$n<ref$n),mean_size=size,mean_purity=purity,
          gained=gains,lost=losses,low_overlap=low,low_cover=low_hit,low_smaller=smaller,low_subset=strict)
      })
      data.frame(method=methods,cut=t,do.call(rbind,rows))
    })
    data.frame(scenario=parts[1],k=parts[2],pve=parts[3],datasets=length(i),causal=sum(k),
               blocks=length(unique(B)),do.call(rbind,bycut),row.names=NULL)
  })
  do.call(rbind,chunks)
}
