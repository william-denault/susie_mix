# Sign agreement by the true absolute slider and absolute effect (counts).
# Input is one matched single_snp_direction() design, including both arms.
# For each nonzero |delta| the four sign combinations start equally frequent.
# Each arm selects its own calls. The beta-zero control has no identifiable sign.
partial_sign_summary <- function(x, out=NULL) {
  stopifnot(all(c("rep","prior","arm","beta","truth","cs","call","bhat","dhat") %in% names(x)),
            !anyNA(x[c("prior","arm","rep","beta","call","cs")]),
            setequal(x$arm,c("raw","gtex")), all(is.finite(x$beta)), all(!x$call | x$cs))
  for (v in intersect(c("tissue","q","n","phi","maf","cutoff","variance_method"),names(x)))
    if (length(unique(x[[v]]))!=1L) stop("Use one value of ",v," per analysis.")
  x <- x[x$beta!=0,,drop=FALSE]
  x$abs_beta <- abs(x$beta)
  x$abs_delta <- abs(x$truth)
  stopifnot(nrow(x)>0,all(is.finite(x$truth)),all(x$abs_delta<=1),
            !anyDuplicated(x[c("prior","arm","rep","beta","truth")]))
  x$signed <- with(x, cs & is.finite(bhat) & bhat!=0 & is.finite(dhat) & dhat!=0)
  x$same <- with(x, signed & sign(bhat)==sign(dhat))
  x$truth_same <- with(x, truth!=0 & sign(beta)==sign(truth))
  x$signed_call <- x$call & x$signed
  x$same_call <- x$call & x$same
  reps <- length(unique(x$rep))
  pct <- function(k,n) if (n>0) 100*k/n else NA_real_
  by_group <- function(d,cols,fun) {
    parts <- split(seq_len(nrow(d)),d[cols],drop=TRUE)
    ans <- do.call(rbind,lapply(parts,function(i)
      cbind(d[i[1],cols,drop=FALSE],fun(d[i,,drop=FALSE]))))
    ans <- ans[do.call(order,ans[cols]),,drop=FALSE]
    rownames(ans) <- NULL
    ans
  }

  # All trials enter call rates. Only signed CSs enter sign percentages.
  # Errors are estimated signs opposite to the original count-scale truth.
  describe <- function(d) {
    additive <- d$abs_delta[1]==0
    n <- nrow(d)
    nc <- sum(d$call)
    same <- sum(d$call & d$truth_same)
    k <- d$signed_call
    expected <- reps*length(unique(d$abs_beta))*if (additive) 2L else 4L
    if (n!=expected) stop("Incomplete +/- beta and delta design within replicates.")
    data.frame(n_trials=n, n_calls=nc, n_signed_calls=sum(k), n_same_calls=sum(d$same_call),
      pct_same_calls=pct(sum(d$same_call),sum(k)), n_signed_all=sum(d$signed),
      n_same_all=sum(d$same), pct_same_all=pct(sum(d$same),sum(d$signed)),
      call_pct=pct(nc,n), pct_true_same_calls=if (additive) NA_real_ else pct(same,nc),
      n_beta_errors=sum(sign(d$bhat[k])!=sign(d$beta[k])),
      n_delta_errors=if (additive) NA_integer_ else sum(sign(d$dhat[k])!=sign(d$truth[k])),
      n_true_same_calls=if (additive) NA_integer_ else same,
      n_true_opposite_calls=if (additive) NA_integer_ else nc-same,
      call_pct_true_same=if (additive) NA_real_ else pct(same,n/2),
      call_pct_true_opposite=if (additive) NA_real_ else pct(nc-same,n/2))
  }

  # Pair by the actual simulated values, independently of row and cell order.
  raw <- x[x$arm=="raw",]
  gt <- x[x$arm=="gtex",]
  key <- function(d) paste(d$prior,d$rep,d$beta,d$truth,sep="/")
  stopifnot(setequal(key(raw),key(gt)))
  gt <- gt[match(key(raw),key(gt)),]
  for (v in intersect(c("n0","n1","n2","zeros"),names(x)))
    if (!all(raw[[v]]==gt[[v]])) stop("Arm mismatch in ",v)
  raw$after <- gt$call
  raw$signed_after <- gt$signed_call
  raw$same_after <- gt$same_call

  # Ratios of totals, not an average of replicate percentages. Linearize
  # each ratio using its own denominator, then difference within replicate.
  # This keeps zero-call replicates and the pairing over signs and magnitudes.
  compare <- function(d) {
    block <- rowsum(with(d,cbind(before=1*signed_call, after=1*signed_after,
                                same_before=1*same_call, same_after=1*same_after)),d$rep)
    ratio <- function(u,v) {
      p <- pct(sum(u),sum(v))
      # Boundary estimates and single contributing replicates give no
      # reliable empirical measure of uncertainty for this ratio.
      infl <- if (sum(v>0)>=2L && p>0 && p<100) (100*u-p*v)/mean(v) else NA_real_
      list(pct=p,infl=infl)
    }
    a <- ratio(block[,"same_before"],block[,"before"])
    b <- ratio(block[,"same_after"],block[,"after"])
    both <- d$signed_call & d$signed_after
    data.frame(n_reps=nrow(block), n_raw_signed_calls=sum(d$signed_call),
      n_gtex_signed_calls=sum(d$signed_after), raw_pct=a$pct, gtex_pct=b$pct,
      change_pp=b$pct-a$pct, mcse_pp=sd(b$infl-a$infl)/sqrt(nrow(block)),
      n_raw_only=sum(d$call & !d$after), n_gtex_only=sum(!d$call & d$after),
      n_both=sum(d$call & d$after), n_neither=sum(!d$call & !d$after),
      n_both_signed=sum(both), n_same_to_opposite=sum(both & d$same_call & !d$same_after),
      n_opposite_to_same=sum(both & !d$same_call & d$same_after))
  }
  # The fitted-effect view is descriptive. A trial can move between bins
  # after transformation, so these are not matched groups. Use identical
  # cutpoints, in phenotype SDs, in the two arms.
  fitted <- function(data) {
    r <- abs(data$bhat)/data$sd_y
    bin <- findInterval(r,c(0,.25,.5,.75,1))
    labels <- c("<0.25","0.25-0.5","0.5-0.75","0.75-1",">=1")
    do.call(rbind,lapply(seq_along(labels),function(i) {
      v <- data[which(bin==i & data$signed),]
      nc <- sum(v$call)
      ns <- sum(v$same_call)
      data.frame(bin=i,range=labels[i],n_signed_calls=nc,n_same_calls=ns,
        pct_same_calls=pct(ns,nc),n_signed_all=nrow(v),n_same_all=sum(v$same),
        pct_same_all=pct(sum(v$same),nrow(v)))
    }))
  }
  pooled <- c("prior","abs_delta")
  by_beta <- c(pooled,"abs_beta")
  ans <- list(by_beta=by_group(x,c(by_beta,"arm"),describe),
              pooled=by_group(x,c(pooled,"arm"),describe),
              paired=by_group(raw,by_beta,compare),
              paired_pooled=by_group(raw,pooled,compare))
  if ("sd_y" %in% names(x)) {
    stopifnot(all(is.finite(x$sd_y[x$signed]) & x$sd_y[x$signed]>0))
    parts <- split(x,x[c(pooled,"arm")],drop=TRUE)
    ans$by_fitted_beta <- do.call(rbind,lapply(parts,function(d)
      data.frame(prior=d$prior[1],abs_delta=d$abs_delta[1],arm=d$arm[1],fitted(d))))
    rownames(ans$by_fitted_beta) <- NULL
  }
  if (!is.null(out)) {
    dir.create(out,recursive=TRUE,showWarnings=FALSE)
    for (v in names(ans))
      write.csv(ans[[v]],file.path(out,paste0("sign_",v,".csv")),row.names=FALSE)
  }
  ans
}
