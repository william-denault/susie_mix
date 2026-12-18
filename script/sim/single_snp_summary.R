# Paired summaries for a single grid returned by single_snp_direction().
# Example: single_snp_summary(read.csv(file.path(out,"trials.csv")), out)
single_snp_summary <- function(x, out=NULL) {
  stopifnot(!anyNA(x$call), !anyNA(x$cs), !anyDuplicated(x[c("rep","prior","arm","cell")]),
            length(unique(x$tissue))==1L, length(unique(x$q))==1L,
            length(unique(x$cutoff))==1L, length(unique(x$variance_method))==1L)
  pct <- function(n,d) if (d==0) NA_real_ else 100*n/d
  mean_ok <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  mcse <- function(v) if (length(v)>1L) sd(v)/sqrt(length(v)) else NA_real_
  groups <- function(dat, by, fun) {
    parts <- split(dat,dat[by],drop=TRUE)
    ans <- do.call(rbind,lapply(parts,function(d) cbind(d[1,by,drop=FALSE],fun(d))))
    rownames(ans) <- NULL
    ans
  }
  # 'truth' is NA for the one null cell. Group by cell index so the null stays.
  x$true_same <- with(x, ifelse(a==0 | truth==0, NA, sign*truth>0))
  x$signed <- with(x,cs & is.finite(bhat) & bhat!=0 & is.finite(dhat) & dhat!=0)
  x$estimated_same <- with(x,signed & bhat*dhat>0)
  x$beta_right <- with(x,ifelse(a==0,NA,sign*bhat>0))
  x$delta_right <- with(x,ifelse(is.na(true_same),NA,truth*dhat>0))
  by_truth <- groups(x,c("prior","arm","cell"),function(d) {
    b <- d$bhat[d$call]
    nc <- sum(d$call)
    nb <- sum(d$cs & is.finite(d$bhat) & d$bhat!=0)
    k <- d$call & d$signed
    data.frame(d[1,c("tissue","q","a","sign","truth","beta","mu0","mu1","mu2")],
      trials=nrow(d), no_variation=sum(is.na(d$V)),
      V_zero=sum(d$V==0,na.rm=TRUE), V_median=if(any(is.finite(d$V))) median(d$V,na.rm=TRUE) else NA_real_,
      no_cs=sum(!d$cs), n_cs=sum(d$cs), cs_pct=100*mean(d$cs),
      calls=nc, call_pct=100*mean(d$call), call_pct_of_cs=pct(nc,sum(d$cs)),
      beta_positive=sum(b>0), beta_negative=sum(b<0), beta_zero=sum(b==0),
      beta_correct_pct_cs=if (d$a[1]==0) NA_real_ else pct(sum(d$cs & d$beta_right,na.rm=TRUE),nb),
      beta_correct_pct_calls=100*mean_ok(d$beta_right[d$call]),
      delta_correct_pct_calls=100*mean_ok(d$delta_right[d$call]),
      signed_calls=sum(k), same_sign_calls=sum(k & d$estimated_same),
      same_sign_pct_calls=pct(sum(k & d$estimated_same),sum(k)),
      avg_beta_sd=mean_ok(d$bhat/d$sd_y), avg_delta=mean_ok(d$dhat), avg_D=mean_ok(d$D))
  })
  # Paired binary outcomes isolate changes in the threshold crossing for a
  # specified true model, beta direction and effect size.
  a <- x[x$arm=="raw",]
  b <- x[x$arm=="gtex",]
  key <- function(d) paste(d$prior,d$rep,d$cell,sep="/")
  stopifnot(setequal(key(a),key(b)))
  b <- b[match(key(a),key(b)),]
  stopifnot(identical(a$zeros,b$zeros))
  a$after <- b$call
  a$gain <- as.integer(a$after)-as.integer(a$call)
  a$change_D <- b$D-a$D
  switches <- groups(a,c("prior","cell"),function(d)
    data.frame(d[1,c("a","sign","truth","beta")], trials=nrow(d),
      neither=sum(!d$call & !d$after), both=sum(d$call & d$after),
      raw_only=sum(d$call & !d$after), gtex_only=sum(!d$call & d$after),
      change_pp=100*mean(d$gain), mcse_pp=100*mcse(d$gain),
      mean_change_D=mean_ok(d$change_D)))

  # The four endpoint cells have equal weight. Pooling is over the design,
  # not intended as the natural frequency of any model in GTEx.
  four <- x[which(abs(x$truth)==1),]
  additive <- groups(x[which(x$truth==0),],c("prior","arm"),function(d) {
    k <- d$call & d$signed
    high <- max(d$a)
    data.frame(trials=nrow(d), calls=sum(d$call), call_pct=100*mean(d$call),
      signed_calls=sum(k), estimated_same_calls=sum(k & d$estimated_same),
      estimated_same_pct_calls=pct(sum(k & d$estimated_same),sum(k)),
      beta_positive=sum(d$call & d$bhat>0), beta_negative=sum(d$call & d$bhat<0),
      largest_a=high, calls_largest_a=sum(d$call & d$a==high),
      mean_D_largest_a=mean_ok(d$D[d$a==high]))
  })
  nonadditive <- groups(four,c("prior","arm"),function(d) {
    nc <- sum(d$call)
    k <- d$call & d$signed
    data.frame(trials=nrow(d), calls=nc, true_same_before_pct=100*mean(d$true_same),
      true_same_calls=sum(d$call & d$true_same),
      true_same_pct_calls=pct(sum(d$call & d$true_same),nc),
      estimated_same_pct_cs=pct(sum(d$estimated_same),sum(d$signed)),
      signed_calls=sum(k), estimated_same_calls=sum(k & d$estimated_same),
      estimated_same_pct_calls=pct(sum(k & d$estimated_same),sum(k)),
      beta_wrong=sum(d$call & !d$beta_right,na.rm=TRUE),
      delta_wrong=sum(d$call & !d$delta_right,na.rm=TRUE))
  })
  # For each replicate compare mean detection in D+,R- vs D-,R+.
  # The change in that gap is paired across the two analysis scales.
  # Grouping by replicate also keeps the dependence across effect sizes.
  e <- a[which(abs(a$truth)==1),]
  compare <- function(d) {
    above <- d$true_same
    stopifnot(sum(above)==sum(!above),!anyNA(above))
    rep_mean <- function(y,keep) tapply(y[keep],d$rep[keep],mean)
    u <- rep_mean(d$call,above)
    v <- rep_mean(d$call,!above)
    w <- rep_mean(d$after,above)
    z <- rep_mean(d$after,!above)
    change <- 100*((w-z)-(u-v))
    data.frame(replicates=length(change), raw_same_pct=100*mean(u), raw_opposite_pct=100*mean(v),
               gtex_same_pct=100*mean(w), gtex_opposite_pct=100*mean(z),
               raw_gap_pp=100*mean(u-v), gtex_gap_pp=100*mean(w-z),
               change_pp=mean(change), mcse_pp=mcse(as.numeric(change)))
  }
  paired <- groups(e,c("prior","a"), compare)
  pool <- groups(e,"prior",compare)
  pool$a <- NA_real_
  paired <- rbind(paired,pool[names(paired)])
  ans <- list(by_truth=by_truth, switches=switches, nonadditive=nonadditive,
              additive=additive, paired=paired)
  if (!is.null(out)) {
    dir.create(out,recursive=TRUE,showWarnings=FALSE)
    for (name in names(ans)) write.csv(ans[[name]],file.path(out,paste0(name,".csv")),row.names=FALSE)
  }
  ans
}
