# Base R. A single observation is a matched pair of components.
stat_ci <- function(d, block, group=NULL) {
  stopifnot(length(d)==length(block),!anyNA(block),all(is.finite(d)))
  if(!length(d)) return(rep(NA_real_,3))
  if(is.null(group)) {
    estimate <- mean(d)
    infl <- (d-estimate)/length(d)
  } else {
    stopifnot(length(d)==length(group),is.logical(group),!anyNA(group))
    if(!any(group) || all(group)) return(rep(NA_real_,3))
    a <- mean(d[group]); b <- mean(d[!group])
    estimate <- a-b
    infl <- ifelse(group,(d-a)/sum(group),-(d-b)/sum(!group))
  }
  u <- rowsum(infl,block,reorder=FALSE)
  G <- nrow(u)
  se <- if(G>1L) sqrt(G/(G-1)*sum(u^2)) else NA_real_
  100*c(estimate,estimate-1.96*se,estimate+1.96*se)
}
strata <- function(x) list(all=rep(TRUE,nrow(x)),lfsr01=x$cs_lfsr<.01,
  lfsr05=x$cs_lfsr<.05,lfsr10=x$cs_lfsr<.10,remainder=x$cs_lfsr>=.05)
summary_rows <- function(x) {
  stopifnot(!anyDuplicated(x$id),all(is.finite(x$a)),all(is.finite(x$b)))
  s <- strata(x)
  v <- lapply(names(s),function(k) {
    y <- x[s[[k]],,drop=FALSE]
    if (!nrow(y)) return(NULL)
    ci <- stat_ci(y$b-y$a,y$locus)
    data.frame(stratum=k,pairs=nrow(y),genes=length(unique(y$gene)),
        blocks=length(unique(y$locus)),tissues=length(unique(y$tissue)),
        additive_pct=100*mean(y$a),slider_pct=100*mean(y$b),
        delta_pp=ci[1],lo=ci[2],hi=ci[3])
  })
  do.call(rbind,v)
}
contrast_rows <- function(x) {
  g <- x$cs_lfsr<.05
  ci <- stat_ci(x$b-x$a,x$locus,g)
  data.frame(low=sum(g),other=sum(!g),blocks=length(unique(x$locus)),
    low_minus_other_pp=ci[1],lo=ci[2],hi=ci[3])
}
