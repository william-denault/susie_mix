# Pooled estimates are ratios of totals. Keep both complementary sign seeds
# in one block for paired Monte Carlo standard errors.
sd_ratio <- function(a,b,block) {
  m <- rowsum(cbind(a,b),block,reorder=FALSE)
  denom <- sum(b)
  value <- if (denom>0) sum(a)/denom else NA_real_
  z <- (m[,1]-value*m[,2])/denom
  list(value=value, z=z, b=denom, a=sum(a), blocks=nrow(m))
}

sd_interval <- function(x,y=NULL) {
  z <- x$z
  v <- x$value
  if (!is.null(y)) {
    z <- z-y$z
    v <- v-y$value
  }
  B <- x$blocks
  se <- if (B>=2) sqrt(B/(B-1)*sum(z^2)) else NA_real_
  c(estimate=v, se=se, lo=v-1.96*se, hi=v+1.96*se)
}

sd_performance <- function(perf, pooled=FALSE) {
  groups <- if (pooled) "scenario" else c("scenario","k","pve")
  keys <- interaction(perf[groups],drop=TRUE)
  pieces <- lapply(split(seq_len(nrow(perf)),keys),function(i) {
    a <- perf[i,]
    paired <- split(a,a$method)
    ids <- function(d) paste(d$rep_id,d$cell)
    base <- ids(paired$additive)
    stopifnot(!anyDuplicated(base),all(vapply(paired,function(d) identical(ids(d),base),TRUE)))
    rows <- list()
    for (suffix in c("","60","70","80","90","95","99")) {
      ref <- NULL
      for (method in c("additive",setdiff(names(paired),"additive"))) {
        d <- paired[[method]]
        r <- function(num,den) sd_ratio(num,den,d$block)
        n <- d[[paste0("n_cs",suffix)]]
        ans <- list(power=r(d[[paste0("recovered",suffix)]],d$n_truth),
                    coverage=r(d[[paste0("covered",suffix)]],n))
        if (suffix=="") ans <- c(ans,list(mean_size=r(d$size_sum,n),
          mean_purity=r(d$purity_sum,n),pip80_power=r(d$tp80,d$n_truth),
          pip80_fdp=r(d$pip80-d$tp80,d$pip80)))
        if (method=="additive") ref <- ans
        est <- t(vapply(ans,sd_interval,numeric(4)))
        diff <- t(vapply(names(ans),function(key) sd_interval(ans[[key]],ref[[key]]),numeric(4)))
        if (method=="additive") diff[] <- NA_real_
        colnames(diff) <- paste0("diff_",colnames(diff))
        rows[[length(rows)+1L]] <- data.frame(d[rep(1,length(ans)),groups,drop=FALSE],method,
          purity_gt=if(suffix=="") .5 else as.numeric(suffix)/100,
          metric=names(ans),datasets=nrow(d),blocks=ans[[1]]$blocks,
          numerator=vapply(ans,"[[",numeric(1),"a"),denominator=vapply(ans,"[[",numeric(1),"b"),
          est,diff,row.names=NULL)
      }
    }
    sd_bind(rows)
  })
  sd_bind(pieces)
}

sd_effect_table <- function(effects) {
  z <- effects[effects$method=="slider",]
  a <- effects[effects$method=="additive",]
  stopifnot(identical(a[c("cell","rep_id","causal","delta")],z[c("cell","rep_id","causal","delta")]) ||
            isTRUE(all.equal(a[c("cell","rep_id","causal","delta")],
                             z[c("cell","rep_id","causal","delta")],check.attributes=FALSE)),
            !anyNA(z$snp_lfsr[z$recovered]), !anyNA(z$cs_lfsr[z$recovered]))
  z$additive <- a$recovered
  z$magnitude <- abs(z$delta)
  z$architecture <- ifelse(z$scenario=="mixed","mixed","common")
  z$direction <- ifelse(z$delta>0,"positive","negative")
  z
}

sd_detection <- function(z, extra=character()) {
  fields <- c("architecture","magnitude",extra)
  groups <- split(seq_len(nrow(z)),interaction(z[fields],drop=TRUE))
  pieces <- lapply(groups,function(i) {
    d <- z[i,]
    get <- function(t) {
      hit <- d$recovered
      call <- hit & d$cs_lfsr<t
      site <- hit & d$snp_lfsr<t
      correct <- site & d$snp_sign==sign(d$delta)
      gained <- hit & !d$additive
      lost <- d$additive & !hit
      n <- nrow(d)
      no_call_gain <- gained & !call
      # Count all losses against uncalled gains, leaving the denominator fixed.
      net <- sd_interval(sd_ratio(as.numeric(no_call_gain)-as.numeric(lost),rep(1,n),d$block))
      data.frame(d[1,fields,drop=FALSE],lfsr_lt=t,n_true=n,cs_recovered=sum(hit),
        cs_called=sum(call),cs_called_single_truth=sum(call & d$cs_n_truth==1),
        snp_called=sum(site),snp_correct=sum(correct),snp_wrong=sum(site & !correct),
        power_pct=100*mean(hit),cs_detected_pct=100*mean(call),
        snp_detected_pct=100*mean(site),snp_correct_pct=100*mean(correct),
        cs_detected_given_recovery_pct=if(any(hit))100*sum(call)/sum(hit) else NA_real_,
        snp_sign_accuracy_pct=if(any(site))100*sum(correct)/sum(site) else NA_real_,
        gained=sum(gained),lost=sum(lost),gained_without_cs_call=sum(no_call_gain),
        net_gain_pp=100*(sum(gained)-sum(lost))/n,
        uncalled_gain_minus_all_loss_pp=100*net[1],lo_pp=100*net[3],hi_pp=100*net[4],
        row.names=NULL)
    }
    rbind(get(.05),get(.10))
  })
  sd_bind(pieces)
}

sd_report <- function(perf,effects,out) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write <- function(d,name) write.csv(d,file.path(out,paste0(name,".csv")),row.names=FALSE)
  stopifnot(all(perf$n_truth==perf$k),all(perf$recovered<=perf$k),
            all(perf$covered<=perf$n_cs),sum(perf$k)==nrow(effects),
            sum(perf$recovered)==sum(effects$recovered),all(abs(effects$delta)>0))
  pooled <- sd_performance(perf,TRUE)
  write(pooled,"pooled")
  write(sd_performance(perf),"by_causal_count_and_pve")
  d <- sd_effect_table(effects)
  detection <- sd_detection(d)
  write(detection,"delta_detection")
  write(sd_detection(d,"direction"),"delta_by_sign")
  write(sd_detection(d,c("k","pve")),"delta_by_causal_count_and_pve")
  print(subset(pooled,purity_gt==.5 & metric %in% c("power","coverage") & method=="slider",
               select=c(scenario,metric,estimate,diff_estimate,diff_lo,diff_hi)),row.names=FALSE,digits=4)
  sd_plot(pooled,detection,file.path(out,"power_coverage.pdf"))
  invisible(list(pooled=pooled,detection=detection))
}
