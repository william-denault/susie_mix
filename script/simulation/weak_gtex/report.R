# Ratios of pooled totals. Cluster by sign-balanced replicate pairs, including
# zero contributions when conditioning on a subset of the paired outcomes.
wg_ci <- function(num,den,block,ref=NULL,refden=NULL) {
  missing <- c(NA_real_,NA_real_,NA_real_)
  if(sum(den)<=0) return(missing)
  value <- sum(num)/sum(den)
  influence <- (num-value*den)/sum(den)
  if(!is.null(ref)) {
    if(sum(refden)<=0) return(missing)
    v <- sum(ref)/sum(refden)
    value <- value-v
    influence <- influence-(ref-v*refden)/sum(refden)
  }
  v <- rowsum(influence,block,reorder=FALSE)[,1L]
  B <- length(v)
  se <- if(B>1L) sqrt(B/(B-1)*sum(v*v)) else NA_real_
  100*c(value,value-1.96*se,value+1.96*se)
}
wg_pct <- function(x,y) if(y>0) 100*x/y else NA_real_
wg_groups <- function(d) {
  # Keep nulls separate. Include both a full grid and marginal curves.
  template <- list()
  for(cols in list(character(),"n","k","pve",c("n","k","pve"))) {
    for(with_delta in c(TRUE,FALSE)) {
      fields <- c(cols,if(with_delta) "scenario")
      if(!length(fields)) groups <- list(seq_len(nrow(d))) else
        groups <- split(seq_len(nrow(d)),d[fields],drop=TRUE)
      for(i in groups) {
        i <- i[d$k[i]>0]
        if(!length(i)) next
        values <- vapply(c("n","k","pve","scenario"),function(k)
          if(k %in% fields) as.character(d[[k]][i[1]]) else "all","")
        template[[paste(values,collapse="/")]] <- i
      }
    }
  }
  null <- which(d$k==0)
  for(n in c("all",unique(as.character(d$n[null])))) {
    i <- null[n=="all" | d$n[null]==n]
    if(length(i)) template[[paste(n,0,0,"null",sep="/")]] <- i
  }
  template
}

wg_aggregate <- function(tab,plan) {
  key <- function(x) (x$rep_id-1L)*max(plan$design$cell)+x$cell
  grid <- wg_score_grid()
  N <- nrow(grid)
  stopifnot(nrow(tab)%%(3L*N)==0)
  start <- seq.int(1L,nrow(tab),by=3L*N)
  stopifnot(identical(as.character(tab$method),rep(rep(c("additive","zero","npmle"),each=N),length(start))),
    all(tab$rule==rep(grid$rule,3L*length(start))),all(tab$cut==rep(grid$cut,3L*length(start))),
    !anyDuplicated(key(tab)[start]),all(key(tab)==rep(key(tab)[start],each=3L*N)))
  d <- plan$design[match(tab$cell[start],plan$design$cell),]
  d$rep_id <- tab$rep_id[start]
  d$block <- ceiling(d$rep_id/2)
  stopifnot(!anyNA(d$cell))
  groups <- wg_groups(d)
  # Effect size and LD rule do not affect the matching key.
  pair <- function(z) paste(z$rep_id,z$n,z$k,z$pve)
  zero_id <- which(d$scenario=="0.00")
  stopifnot(!anyDuplicated(pair(d)[zero_id]))
  ctrl <- zero_id[match(pair(d),pair(d)[zero_id])]
  stats <- transitions <- matched <- list()
  rows <- function(m,q) tab[start+(m-1L)*N+q-1L,,drop=FALSE]
  a0 <- rows(1L,1L)
  keys <- do.call(rbind,strsplit(names(groups),"/",fixed=TRUE))
  for(q in seq_len(N)) {
    members <- lapply(1:3,rows,q=q)
    a <- members[[1]]
    for(m in 1:3) {
      x <- members[[m]]
      method <- x$method[1]
      stopifnot(all(a$n_cs<=a0$n_cs),all(x$recovered<=d$k),all(x$covered<=x$n_cs),
        all(x$recovered-a$recovered==x$gained-x$lost))
      for(u in seq_along(groups)) {
        i <- groups[[u]]
        b <- d$block[i]
        k <- d$k[i]
        hit <- x$recovered[i]
        net <- hit-a$recovered[i]
        n <- x$n_cs[i]
        ref <- a$n_cs[i]
        none <- x$called05[i]==0L
        z <- as.list(keys[u,])
        dims <- list(n=z[[1]],k=z[[2]],pve=z[[3]],scenario=z[[4]],
          method=method,rule=grid$rule[q],cut=grid$cut[q])
        ci <- function(name,v) setNames(as.list(v),paste0(name,c("","_lo","_hi")))
        counts <- list(datasets=length(i),causal=sum(k),recovered=sum(hit),
          sets=sum(n),covered=sum(x$covered[i]),mean_size=if(sum(n)) sum(x$size_sum[i])/sum(n) else NA_real_,
          any_cs_pct=100*mean(n>0),net_cs=sum(n-ref),gained=sum(x$gained[i]),lost=sum(x$lost[i]),
          called05=if(m==3) sum(x$called05[i]) else NA_real_,called10=if(m==3) sum(x$called10[i]) else NA_real_,
          uncalled_gain=if(m==3) sum(x$gained_no_call05[i]) else NA_real_,
          no_call_net_cs=if(m==3) sum((n-ref)*none) else NA_real_,
          no_call_power_contribution_pp=if(m==3) wg_pct(sum(net*none),sum(k)) else NA_real_)
        stats[[length(stats)+1L]] <- c(dims,counts,
          ci("power",wg_ci(hit,k,b)),ci("gain_pp",wg_ci(net,k,b)),
          ci("coverage",wg_ci(x$covered[i],n,b)),
          ci("coverage_gap_pp",wg_ci(x$covered[i],n,b,a$covered[i],ref)),
          ci("cs_gain_pct",wg_ci(n-ref,ref,b)),
          ci("vs_zero_pp",wg_ci(hit-members[[2]]$recovered[i],k,b)))
        if(grid$cut[q]!=.50 || m==1L) next
        # The high-positive stratum can have both gains and losses.
        origin <- ifelse(ref>0,"at_least_one_high",ifelse(a0$n_cs[i]>0,"only_low","none"))
        for(label in c("at_least_one_high","only_low","none")) {
          j <- which(origin==label)
          t <- i[j]
          delta <- n[j]-ref[j]
          low <- x$overlap_low_only[t]
          transitions[[length(transitions)+1L]] <- c(dims,list(baseline=label,
            pairs=length(t),baseline_sets=sum(ref[j]),slider_sets=sum(n[j]),net=sum(delta),
            gross_gain=sum(pmax(delta,0)),gross_loss=sum(pmax(-delta,0)),net_recovered=sum(net[j]),
            net_per_100_baseline_cs=wg_pct(sum(delta),sum(ref)),
            without_call=if(m==3) sum(delta*none[j]) else NA_real_,
            overlap_low_only=sum(low),low_covered=sum(x$low_covered[t]),
            low_coverage_pct=wg_pct(sum(x$low_covered[t]),sum(low)),
            low_smaller=sum(x$low_smaller[t]),low_subset=sum(x$low_subset[t]),low_pass_raw=sum(x$low_pass_raw[t]),
            low_no_call=if(m==3) sum(low*none[j]) else NA_real_,
            low_no_call_covered=if(m==3) sum(x$low_covered[t]*none[j]) else NA_real_,
            low_called05=if(m==3) sum(x$low_called05[t]) else NA_real_,
            low_uncalled05_covered=if(m==3) sum(x$low_uncalled05_covered[t]) else NA_real_,
            disjoint=sum(x$disjoint[t])))
        }
        if(m==3 && !any(k==0)) {
          j <- ctrl[i]
          keep <- !is.na(j) & none & x$called05[j]==0
          ctrl_diff <- ifelse(keep,x$recovered[j]-a$recovered[j],0)
          matched[[length(matched)+1L]] <- c(dims,list(paired=sum(keep),causal=sum(k*keep),
            unmatched=sum(is.na(j)),net=sum(net*keep),net_on_additive_control=sum(ctrl_diff)),
            ci("gain_pp",wg_ci(net*keep,k*keep,b)),
            ci("change_pp",wg_ci(net*keep-ctrl_diff,k*keep,b)))
        }
      }
    }
  }
  bind <- function(x) as.data.frame(data.table::rbindlist(x))
  list(metrics=bind(stats),cs_transitions=bind(transitions),paired_no_call=bind(matched))
}

wg_budget <- function(time,plan,loading) {
  t <- merge(time,plan$design,by="cell")
  t$cap <- plan$loci$fit_max_iter[match(t$rep_id,plan$loci$rep_id)]
  t$null <- t$k==0
  costs <- aggregate(elapsed~cap+n+null,t,mean)
  costs$target_loci <- as.integer(table(plan$full_loci$fit_max_iter)[as.character(costs$cap)])
  full <- wg_design()
  costs$target_cells <- vapply(seq_len(nrow(costs)),function(i)
    sum(full$n==costs$n[i] & (full$k==0)==costs$null[i]),integer(1))
  costs$projected_hours <- costs$elapsed*costs$target_cells*costs$target_loci/3600
  hours <- sum(costs$projected_hours)+mean(loading)*nrow(plan$full_loci)/3600
  list(costs=costs,hours=hours)
}

wg_collect <- function(plan,out,dest) {
  paths <- wg_paths(plan,out)
  if(any(!file.exists(paths))) stop("Missing replicate IDs ",
    paste(plan$loci$rep_id[!file.exists(paths)],collapse=", "),". Inspect logs and resume.")
  if(file.exists(file.path(dest,"COMPLETE"))) {
    message("Report complete at ",dest)
    return(invisible(NULL))
  }
  records <- lapply(paths,readRDS)
  stopifnot(all(vapply(records,function(x) x$rep_id,numeric(1))==plan$loci$rep_id))
  join <- function(name) data.table::rbindlist(lapply(records,"[[",name))
  time <- as.data.frame(join("timing"))
  tab <- as.data.frame(join("score"))
  load <- vapply(records,function(x) x$load_time,numeric(1))
  stopifnot(nrow(time)==nrow(plan$loci)*nrow(plan$design),all(table(time$rep_id,time$cell)==1),
     all(time$status %in% c("ok","zero_signal_variance")),nrow(tab)==30L*sum(time$status=="ok"),
     all(tab$cell==rep(time$cell[time$status=="ok"],each=30)),
     all(tab$rep_id==rep(time$rep_id[time$status=="ok"],each=30)))
  dir.create(dest,showWarnings=FALSE,recursive=TRUE)
  write <- function(x,name) data.table::fwrite(x,file.path(dest,paste0(name,".csv")),na="NA")
  write(time,"timing")
  write(join("qc"),"loci_qc")
  write(join("truth"),"truth")
  budget <- wg_budget(time,plan,load)
  write(budget$costs,"cost")
  message(sum(time$status=="ok")*3L," fits, ",sum(time$status!="ok")," paired omissions. ",
    "Estimated full worker hours ",round(budget$hours,1),", ideal days at 16 slots ",
    round(budget$hours/384,2),".")
  saveRDS(list(plan=plan,performance=tab,timing=time),file.path(dest,"replicates.rds"))
  rm(records)
  ans <- wg_aggregate(tab,plan)
  for(n in names(ans)) write(ans[[n]],n)
  wg_plot(ans$metrics,file.path(dest,"purity.html"),
    paste("GTEx LD",plan$mode,plan$scale,paste("PVE",paste0(100*wg_pve,"%",collapse=", ")),sep=" / "))
  writeLines(c(paste("mode",plan$mode),paste("scale",plan$scale),
    paste("completed_fits",3L*sum(time$status=="ok")),paste("planned_fits",3L*nrow(time)),
    paste("observed_worker_hours",round((sum(time$elapsed)+sum(load))/3600,2)),
    paste("projected_full_worker_hours",round(budget$hours,2))),
    file.path(dest,"COMPLETE"))
  message("Summary ready in ",dest)
}
