# Matched summaries. No additional fit or RNG draw. All methods use the
# additive dosage matrix of the same donors for the common-LD comparison.
sd_mix_compare <- function(f,X,truth) {
  old <- f$mix$legacy
  legacy <- sd_score(old,"mix",truth)
  sets <- list(additive=sd_unfiltered_sets(f$additive,FALSE),
               slider=sd_unfiltered_sets(f$slider,TRUE),
               uniform=sd_unfiltered_sets(f$uniform,TRUE),
               mix=f$mix$all_cs, mix_coding_first=old$all_cs[!duplicated(old$all_cs)])
  ld <- lapply(names(sets), function(m) {
    if (m=="mix") return(f$mix$cs_summary$purity)
    # A discordant pair in this subset certifies rejection at every cutoff.
    # Avoid computing a large first block for diffuse, unfiltered sets.
    vapply(sets[[m]],function(j) {
      if (length(j)>32L && mix_min_ld(X,j[1:16]) <= .5) return(NA_real_)
      mix_min_ld(X,j,reject_at=.5)
    },numeric(1))
  })
  names(ld) <- names(sets)
  # NA is used only after observing a failing pair in a large CS.
  cuts <- c(-1,.5,.6,.7,.8,.9,.95,.99)
  j <- truth$truth
  measure <- function(m) {
    cs <- sets[[m]]
    p <- ld[[m]]
    stopifnot(length(p)==length(cs))
    covered <- vapply(cs,function(x) any(j %in% x),TRUE)
    recover <- lapply(j,function(y) vapply(cs,function(x) y %in% x,TRUE))
    keep <- function(t) if(t<0) rep(TRUE,length(cs)) else is.finite(p) & p>t
    tab <- vapply(cuts,function(t) {
      k <- keep(t)
      c(n_cs=sum(k),covered=sum(covered[k]),
        recovered=sum(vapply(recover,function(a) any(a[k]),TRUE)),size=sum(lengths(cs)[k]))
    },numeric(4))
    stopifnot(all(apply(tab,1,function(v) all(diff(v)<=0))))
    if (m %in% c("mix","additive")) {
      score <- sd_score(f[[m]],m,truth)$performance
      stopifnot(all(tab[,2]==unlist(score[c("n_cs","covered","recovered","size_sum")])))
    }
    colnames(tab) <- c("all",paste0("gt",100*cuts[-1]))
    v <- as.vector(tab)
    names(v) <- as.vector(outer(rownames(tab),colnames(tab),paste,sep="_"))
    data.frame(method=m,n_truth=length(j),as.list(v),row.names=NULL)
  }
  dosage <- sd_bind(lapply(names(sets),measure))
  coding <- f$mix$cs_summary
  x <- sets$mix
  coding$covered <- vapply(x,function(z) any(j %in% z),TRUE)
  for (m in setdiff(names(sets),"mix")) {
    y <- sets[[m]]
    p <- ld[[m]]
    best <- function(z,refs) max(c(0,vapply(refs,function(a) {
      n <- sum(z %in% a)
      n/(length(z)+length(a)-n)
    },numeric(1))))
    coding[[paste0(m,"_best_all")]] <- vapply(x,best,numeric(1),refs=y)
    coding[[paste0(m,"_best_gt50")]] <- vapply(x,best,numeric(1),refs=y[which(p>.5)])
  }
  list(dosage=dosage,coding=coding,legacy_p=legacy$performance,legacy_e=legacy$effects)
}

# Causal-SNP power and CS coverage use separate denominators. Decompose the
# difference between the original and revised MIX results on the same draws.
# This is separate from the per-scenario tables so the historical simulations
# can be compared directly without adding the 16 new zero-effect cells.
sd_mix_contrasts <- function(a,old) {
  ref <- a$additive
  stopifnot(!anyDuplicated(ref[c("rep_id","cell")]),
            all(c("additive","slider","uniform","mix","mix_coding_first") %in% names(a)))
  for (x in c(a,list(old))) for (v in c("rep_id","cell","block","k","pve","scenario","n_truth"))
    stopifnot(identical(x[[v]],ref[[v]]))
  stopifnot(all(ref$k==ref$n_truth),all(ref$block==ceiling(ref$rep_id/2)),
            all((ref$cell<=124)==(ref$scenario!="0.00")))
  pools <- list(all_cells=seq_len(nrow(ref)),original_cells=which(ref$cell<=124),
                additive_cells=which(ref$scenario=="0.00"))
  pools <- pools[lengths(pools)>0L]
  one <- function(pool,rule) {
    i <- pools[[pool]]
    rate <- function(x,legacy=FALSE) {
      suffix <- if (!legacy) paste0("_",rule) else if(rule=="gt50") "" else sub("^gt","",rule)
      count <- function(v) x[[paste0(v,suffix)]][i]
      n <- count("n_cs")
      rec <- count("recovered")
      cov <- count("covered")
      stopifnot(length(n)==length(i),length(rec)==length(i),length(cov)==length(i),
                all(rec>=0 & rec<=x$n_truth[i]),all(cov>=0 & cov<=n))
      list(power=sd_ratio(rec,x$n_truth[i],x$block[i]),
           coverage=sd_ratio(cov,n,x$block[i]))
    }
    r <- lapply(a,rate)
    if (rule!="all") r$mix_coding_native <- rate(old,TRUE)
    contrast <- function(left,right) {
      sd_bind(lapply(c("power","coverage"),function(metric) {
        l <- r[[left]][[metric]]
        b <- r[[right]][[metric]]
        stopifnot(identical(rownames(l$z),rownames(b$z)))
        ci <- 100*sd_interval(l,b)
        data.frame(pool,rule,metric,left,right,datasets=length(i),blocks=l$blocks,
                   left_num=l$a,left_den=l$b,right_num=b$a,right_den=b$b,
                   left_pct=100*l$value,right_pct=100*b$value,
                   gain_pp=ci[1],lo95_pp=ci[3],hi95_pp=ci[4],row.names=NULL)
      }))
    }
    out <- sd_bind(lapply(setdiff(names(r),"additive"),contrast,right="additive"))
    ordering <- contrast("mix","mix_coding_first")
    out <- rbind(out,ordering)
    if (rule!="all") {
      ld <- contrast("mix_coding_first","mix_coding_native")
      total <- contrast("mix","mix_coding_native")
      delta <- ordering$gain_pp + ld$gain_pp - total$gain_pp
      stopifnot(all(is.na(delta) | abs(delta)<1e-9))
      out <- rbind(out,ld,total)
    }
    out
  }
  rules <- c("all","gt50","gt60","gt70","gt80","gt90","gt95","gt99")
  sd_bind(lapply(names(pools),function(pool) sd_bind(lapply(rules,one,pool=pool))))
}

sd_mix_report <- function(d,cs,p,old,output) {
  save_atomic(list(dosage=d,cs=cs,coding_first=old),file.path(output,"mix_comparison.rds"))
  ids <- function(x) paste(x$rep_id,x$cell)
  a <- split(d,d$method)
  ref <- a$additive
  stopifnot(!anyDuplicated(ids(ref)),length(a)==5L,
            identical(ids(ref),ids(old)),all(vapply(a,function(x)
              identical(ids(x),ids(ref)) && all(x$n_truth==ref$n_truth),TRUE)))
  main <- p[p$method=="mix",]
  stopifnot(identical(ids(main),ids(ref)),all(main$n_cs==a$mix$n_cs_gt50),
            sum(main$n_cs)==sum(cs$retained),nrow(cs)==sum(a$mix$n_cs_all))
  write.csv(sd_mix_contrasts(a,old),file.path(output,"mix_purity_contrasts.csv"),row.names=FALSE)
  # Compare old native purity to the new summary. These two rules also
  # differ in LD coding. The five-arm table below holds LD coding fixed.
  old$method <- "mix_coding_native"
  native <- rbind(p[p$method %in% c("additive","mix"),],old)
  write.csv(sd_performance(native,TRUE),file.path(output,"mix_native.csv"),row.names=FALSE)
  ratio <- function(x,y) ifelse(y>0,x/y,NA_real_)
  keys <- c("scenario","k","pve")
  summarize <- function(i) {
    suffix <- c("all","gt50","gt60","gt70","gt80","gt90","gt95","gt99")
    one <- function(s) {
      col <- function(x,w) x[[paste0(w,"_",s)]][i]
      stat <- function(x) list(power=sd_ratio(col(x,"recovered"),x$n_truth[i],x$block[i]),
                               coverage=sd_ratio(col(x,"covered"),col(x,"n_cs"),x$block[i]))
      rates <- lapply(a,stat)
      part <- lapply(c("power","coverage"),function(metric) {
        r <- lapply(rates,"[[",metric)
        ci <- t(vapply(r,sd_interval,numeric(4),y=r$additive))
        data.frame(method=names(r),rule=s,metric=metric,
          cs=vapply(a,function(x) sum(col(x,"n_cs")),0),
          mean_size=vapply(a,function(x) ratio(sum(col(x,"size")),sum(col(x,"n_cs"))),0),
          numerator=vapply(r,"[[",0,"a"),denominator=vapply(r,"[[",0,"b"),
          pct=100*vapply(r,"[[",0,"value"),gain_pp=100*ci[,1],
          lo95_pp=100*ci[,3],hi95_pp=100*ci[,4],row.names=NULL)
      })
      sd_bind(part)
    }
    sd_bind(lapply(suffix,one))
  }
  for (by in list(keys[1],keys)) {
    groups <- split(seq_len(nrow(ref)),interaction(ref[by],drop=TRUE))
    table <- sd_bind(lapply(groups,function(i) {
      v <- summarize(i)
      cbind(ref[rep(i[1],nrow(v)),by,drop=FALSE],datasets=length(i),v)
    }))
    write.csv(table,file.path(output,if(length(by)==1) "mix_dosage_pooled.csv" else
                                 "mix_dosage_by_k_pve.csv"),row.names=FALSE)
  }
  # Each SNP-first MIX set counts once for each reference. Match by largest
  # Jaccard overlap. Different MIX sets may share a best reference set.
  if(nrow(cs)) {
    rows <- lapply(grep("_best_",names(cs),value=TRUE),function(field) {
      x <- if (grepl("_gt50$",field)) cs[cs$retained,] else cs
      if (!nrow(x)) return(NULL)
      sd_bind(lapply(split(x,x$scenario),function(y) {
        j <- y[[field]]
        data.frame(reference=sub("_best_.*","",field),scenario=y$scenario[1],
                   rule=sub("^.*_best_","",field),mix_sets=nrow(y),
                   overlapping=sum(j>0),pct_overlap=100*mean(j>0),
                   median_jaccard_among_overlaps=median(j[j>0]),
                   mean_additive_share=mean(y$additive_share),
                   mean_recessive_share=mean(y$recessive_share),
                   mean_dominant_share=mean(y$dominant_share))
      }))
    })
    write.csv(sd_bind(rows),file.path(output,"mix_overlap.csv"),row.names=FALSE)
  }
}
