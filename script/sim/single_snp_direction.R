#!/usr/bin/env Rscript
# Run from the susie_mix root. One SNP, one effect. No tag SNPs or lead selection.
# source("script/sim/single_snp_direction.R")
# x <- single_snp_direction()
# x$by_truth
# x$paired
source("script/sim/slider_direction_stress.R")

# q is the midpoint of the two homozygote means at average depth.
# The per-allele effect b is half their difference, in count units.
one_snp_grid <- function(q, effects, deltas) {
  stopifnot(length(q)==1L, is.finite(q), q>0, length(effects)>0,
            all(effects>0 & effects<1), !anyDuplicated(effects),
            !anyDuplicated(deltas), all(abs(deltas)<=1), all(-1:1 %in% deltas))
  g <- expand.grid(a=effects, sign=c(-1L,1L), truth=deltas, KEEP.OUT.ATTRS=FALSE)
  # A single null, since delta is undefined when beta is zero.
  g <- rbind(data.frame(a=0, sign=0L, truth=NA_real_), g)
  g$q <- q
  g$beta <- g$sign*g$a*q
  g$mu0 <- q-g$beta
  g$mu1 <- ifelse(g$a==0, q, q+g$beta*g$truth)
  g$mu2 <- q+g$beta
  stopifnot(all(g$mu0>0 & g$mu1>0 & g$mu2>0))
  g
}

# Each replicate uses one genotype vector, sex covariate, depth vector and
# set of independent uniform random quantiles for ALL truth cells.
one_snp_draw <- function(n, maf, engine, s) {
  for (attempt in seq_len(200L)) {
    X <- matrix(as.numeric(rbinom(866,2,maf)), ncol=1L,
                dimnames=list(paste0("D",seq_len(866)), "causal"))
    X <- engine$ia_qc(X,s$min_maf,s$hwe_thresh)$X[seq_len(n),,drop=FALSE]
    if (ncol(X)==1L && min(tabulate(X[,1]+1L,3L))>=s$min_obs) return(X)
  }
  stop("Unable to simulate all three genotype classes with at least five donors.")
}

one_snp_outcomes <- function(X, sex, depth, u, means, phi, engine, s) {
  g <- X[,1]
  rel <- depth/mean(depth)
  mu <- rel*means[g+1L]
  counts <- if (phi==0) qpois(u,mu) else qnbinom(u,size=1/phi,mu=mu)
  dat <- data.frame(SUBJID=rownames(X), SEX=sex, count=counts, total_read_count=depth)
  # Same donors, counts and sex adjustment. Only the ranked arm uses the
  # production log1p and two inverse-normal transformations.
  y <- as.numeric(resid(lm(I(counts/rel)~SEX, data=dat)))
  raw <- if (var(y)>1e-12) y/sd(y) else NULL
  p <- engine$ia_pheno(dat,rownames(X),s$min_samples)
  stopifnot(p$status %in% c("ok","zero_phenotype_variance"))
  if (p$status=="ok") stopifnot(identical(p$ids,rownames(X)))
  list(raw=raw, gtex=if (p$status=="ok") as.numeric(p$y) else NULL, zeros=mean(counts==0))
}

one_snp_fit <- function(X,y,w,s,engine) {
  empty <- c(V=NA_real_, pip=NA_real_, cs=0, bhat=NA_real_, dhat=NA_real_,
             lfsr=NA_real_, sd_y=NA_real_, D=NA_real_)
  if (is.null(y)) return(empty)
  f <- stress_fit(X,y,w,s,engine)
  stopifnot(length(f$V)==1L, is.finite(f$V), f$V>=0, !f$delta_forced[1],
            ncol(f$alpha)==1L, nrow(f$alpha)==1L)
  z <- engine$sem_delta(f$alpha_delta[1,1,],f$delta_grid)
  # Keep actual estimates and V for diagnostics even if the CS is absent.
  # At V=0 the slider is unidentified. Its prior mean has no fitted sign.
  c(V=unname(f$V), pip=unname(f$pip[1]), cs=as.numeric(length(f$sets$cs)>0),
    bhat=unname(f$mu[1,1]/f$X_column_scale_factors[1]),
    dhat=if (f$V>0) z$delta_mean else NA_real_,
    lfsr=if (f$V>0) z$lfsr else NA_real_, sd_y=sd(y), D=stress_D(y,X[,1]))
}

one_snp_replicate <- function(i, tissue, n, maf, phi, grid, priors, engine, s, seed) {
  set.seed(seed+i)
  X <- one_snp_draw(n,maf,engine,s)
  sex <- switch(tissue, Uterus=rep(0,n), Ovary=rep(0,n), Vagina=rep(0,n),
                Prostate=rep(1,n), Testis=rep(1,n), rbinom(n,1,.5))
  depth <- round(3e7*exp(rnorm(n,0,.35)))
  u <- runif(n)
  # Arm and prior order match the loops below.
  idx <- expand.grid(prior=names(priors), arm=c("raw","gtex"), cell=seq_len(nrow(grid)),
                     KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  estimates <- vector("list",nrow(idx))
  k <- 0L
  for (j in seq_len(nrow(grid))) {
    m <- c(grid$mu0[j],grid$mu1[j],grid$mu2[j])
    y <- one_snp_outcomes(X,sex,depth,u,m,phi,engine,s)
    for (arm in c("raw","gtex")) for (p in names(priors)) {
      k <- k+1L
      estimates[[k]] <- c(zeros=y$zeros, one_snp_fit(X,y[[arm]],priors[[p]],s,engine))
    }
  }
  counts <- tabulate(X[,1]+1L,3L)
  data.frame(rep=i,tissue=tissue,n=n,n0=counts[1],n1=counts[2],n2=counts[3],
             maf=maf,phi=phi,idx,grid[idx$cell,],do.call(rbind,estimates),row.names=NULL)
}

single_snp_direction <- function(tissue="Blood Vessel", q=10, effects=c(.025,.10,.20,.40,.60),
    deltas=c(-1,0,1), maf=.32, phi=.15, reps=100L, seed=12031L,
    priors=c("unimodal","npmle"), cutoff=.05, out="output/single_snp_direction",
    weights_file="script/sim/data/direction_priors.csv", plot=TRUE,
    variance_method=c("EM","optim")) {
  grid <- one_snp_grid(q,effects,deltas)
  stopifnot(length(tissue)==1L,length(maf)==1L,maf>.05,maf<=.5,
            length(phi)==1L,phi>=0,is.finite(phi),reps>0,reps==as.integer(reps),
            length(priors)>0,!anyDuplicated(priors),all(priors %in% c("unimodal","npmle")),
            cutoff>0,cutoff<.5,seed>=0,seed+reps<.Machine$integer.max)
  engine <- stress_engine()
  s <- engine$spe_settings()
  s$estimate_prior_method <- match.arg(variance_method)
  s$L <- 1L
  s$max_iter <- 100L
  s$tol <- 1e-4
  tab <- read.csv(weights_file)
  n <- unique(tab$donors[tab$tissue==tissue])
  stopifnot(length(n)==1L,n>=s$min_samples,n<=866L)
  w <- setNames(lapply(priors,function(p) {
    t <- tab[tab$method==p,]
    engine$spe_validate_priors(t)
    engine$spe_prior(t,tissue)
  }),priors)
  message(tissue,", n=",n,", ",nrow(grid)," truth cells, ",reps," matched replicates, ",
          nrow(grid)*reps*2L*length(w)," single-SNP fits")
  x <- do.call(rbind,lapply(seq_len(reps),function(i) {
    if (i==1L || i%%10L==0L) message("Replicate ",i," / ",reps)
    one_snp_replicate(i,tissue,n,maf,phi,grid,w,engine,s,seed)
  }))
  x$cs <- as.logical(x$cs)
  x$call <- x$cs & is.finite(x$lfsr) & x$V>0 & x$lfsr<cutoff
  x$cutoff <- cutoff
  x$variance_method <- s$estimate_prior_method
  stopifnot(nrow(x)==nrow(grid)*reps*2L*length(w),!anyNA(x$call),
            !anyDuplicated(x[c("rep","cell","prior","arm")]))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write.csv(x,file.path(out,"trials.csv"),row.names=FALSE)
  write.csv(data.frame(delta=s$delta_grid,as.data.frame(w)),file.path(out,"priors.csv"),row.names=FALSE)
  writeLines(c(paste("seed",seed),capture.output(str(s)),capture.output(sessionInfo())),file.path(out,"run.txt"))
  source("script/sim/single_snp_summary.R",local=TRUE)
  ans <- single_snp_summary(x,out)
  if (plot && capabilities("cairo") && capabilities("png")) {
    source("script/figure_manuscript/10_single_snp_direction.R",local=TRUE)
    plot_single_snp(x,out)
  }
  message("Results in ",out)
  invisible(c(list(trials=x),ans))
}

if (sys.nframe()==0L) single_snp_direction()
