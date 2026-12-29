# Rscript --vanilla weak_gtex/tests/test_score.R
# Add --fit to exercise installed SuSiE and Slider engines on simulated data.
f <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE), value=TRUE))
root <- dirname(dirname(normalizePath(f)))
source(file.path(root,"score.R"))

fixture <- function(sets,keep,r,p,delta=NULL,probs=NULL) {
  L <- length(sets)
  alpha <- matrix(0,L,p)
  for (i in seq_len(L)) alpha[i,sets[[i]]] <- 1/length(sets[[i]])
  pu <- data.frame(min.abs.corr=r,row.names=paste0("L",keep))
  names(sets) <- paste0("L",seq_len(L))
  x <- list(V=rep(1,L),alpha=alpha,sets=list(cs=sets[keep],cs_index=keep,
    purity=pu[rev(seq_along(keep)),,drop=FALSE]))
  if (!is.null(delta)) {
    x$delta <- delta
    x$delta_grid <- -1:1
    x$alpha_delta <- array(0,c(L,p,3))
    for (j in 1:3) x$alpha_delta[,,j] <- alpha*probs[,j]
  }
  x
}

test_score <- function() {
  set.seed(454)
  X <- cbind(rep(c(0,1,2,1,2),30), rep(c(0,2,1,2,1),30),
             matrix(rbinom(150*5,2,.32),150))
  X[,7] <- X[,3]
  p <- ncol(X)
  a <- fixture(list(1:2,3:4,5L),3L,1,p)
  delta <- matrix(0,5,p)
  delta[1,1:2] <- 1
  probs <- rbind(c(0,0,1),c(.93,.07,0),c(0,1,0),c(0,1,0),c(0,1,0))
  s <- fixture(list(1:2,3L,6L,c(3L,7L),5L),1:5,c(1,1,1,1,.5),p,delta,probs)
  # Emulate an exact threshold tie on the fifth reported set. The exact
  # sensitivity recomputes from X and sees a singleton instead.
  models <- list(additive=a,zero=a,npmle=s)
  before <- .Random.seed
  d <- wg_score(models,X,c(1,3,5))
  stopifnot(identical(before,.Random.seed),nrow(d)==30,
            all(table(d$method)==10L),!anyDuplicated(d[c("method","rule","cut")]))
  x <- subset(d,method=="npmle" & rule=="native" & cut==.5)
  stopifnot(with(x,n_cs==4 && covered==3 && recovered==2 && gained==2 && lost==1 &&
                   overlap_low_only==3 && low_covered==3 && low_subset==1 &&
                   low_smaller==1 && disjoint==1 && low_called05==1 &&
                   low_uncalled05_covered==2 && low_pass_raw==2 &&
                   called05==1 && called10==2 && gained_no_call05==1))
  native <- subset(d,method=="npmle" & rule=="exact_native")
  raw <- subset(d,method=="npmle" & rule=="dosage")
  stopifnot(native$recovered==3,native$n_cs==5,native$overlap_high==1,
            raw$recovered==2,raw$n_cs==4,raw$overlap_high==1,raw$called05==0)
  # Duplicated membership with a later passing coding must remain available.
  alt <- delta
  alt[1,] <- 0
  alt[2,1:2] <- 1
  models$npmle <- fixture(list(1:2,1:2,3L,4L,5L),2:5,rep(1,4),p,alt,probs)
  z <- wg_score(models,X,integer())
  stopifnot(all(z$covered==0 & z$recovered==0 & z$gained==0 & z$lost==0),
    all(z$n_cs[z$method=="npmle" & z$rule!="dosage"]==4L),
    all(z$n_cs[z$method=="npmle" & z$rule=="dosage"]==3L))
  # Inactive components contribute no sets or calls.
  empty <- lapply(models,function(a) {a$V[] <- 0; a$sets <- list(); a})
  z <- wg_score(empty,X,1L)
  stopifnot(all(z$n_cs==0 & z$recovered==0 & z$called05==0))
  # Passing any initial sample cannot certify a large set.
  G <- matrix(X[,1],nrow(X),300L)
  stopifnot(wg_pass_ld(G,1:300))
  G[,300] <- X[,2]
  stopifnot(!wg_pass_ld(G,1:300),wg_pass_ld(G,1:300,rep(1,300)))
}

test_engines <- function() {
  if (nzchar(Sys.getenv("SUSIER_LIBRARY")))
    .libPaths(c(Sys.getenv("SUSIER_LIBRARY"),.libPaths()))
  set.seed(39)
  X <- matrix(as.numeric(rbinom(150*220,2,.36)),150)
  colnames(X) <- paste0("s",seq_len(ncol(X)))
  X[,2:115] <- X[,1]
  for (signal in c(FALSE,TRUE)) {
    y <- rnorm(nrow(X))+signal*(X[,1]+X[,116])
    args <- list(X=X,y=y,L=4,standardize=FALSE,estimate_prior_method="EM",
                 max_iter=12,tol=1e-4,min_abs_corr=.5)
    slider <- function(w) do.call(susieRSlidePrior::susie,c(args,list(delta_prior=w)))
    models <- suppressMessages(suppressWarnings(list(additive=do.call(susieR::susie,args),
                zero=slider(as.numeric((-8:8)==0)),npmle=slider(rep(1/17,17)))))
    truth <- if (signal) c(1L,116L) else integer()
    z <- wg_score(models,X,truth)
    for (m in names(models)) {
      fit <- models[[m]]
      reported <- fit$sets
      for (i in which(z$rule=="native" & z$cut>0 & z$method==m)) {
        cs <- reported$cs
        if (length(cs)) cs <- cs[reported$purity[names(cs),"min.abs.corr"]>z$cut[i]]
        stopifnot(length(cs)==z$n_cs[i],sum(lengths(cs))==z$size_sum[i],
                  sum(truth %in% unlist(cs))==z$recovered[i])
      }
      if (m=="additive") {
        chk <- suppressWarnings(susieR::susie_get_cs(fit,coverage=.95)$cs)
        stopifnot(length(chk)==z$n_cs[1],sum(lengths(chk))==z$size_sum[1])
      }
    }
  }
}
test_score()
if ("--fit" %in% commandArgs(TRUE)) test_engines()
message("CS purity, null and recovery checks passed.")
