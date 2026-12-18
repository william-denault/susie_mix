#!/usr/bin/env Rscript
# From the susie_mix root, using the same helpers and priors as the GTEx analysis.
#   source("script/sim/slider_direction_stress.R")
#   ans <- slider_direction_stress("pilot")
#   ans$pooled
#   ans$paired
# CLI: Rscript --vanilla script/sim/slider_direction_stress.R pilot
# See README_direction_stress.md for designs, resumption and Slurm arrays.

stress_engine <- function() {
  runtime <- "slider_fit_npmle_unimod/runtime"
  if (!file.exists(file.path(runtime,"scan/scan_core.R"))) stop("Run this script from the susie_mix root.")
  libfile <- "results_slide_prior_smooth_em_2026-11-19/environment/library.path"
  extra <- c(Sys.getenv("SLIDER_R_LIBRARY"), if (file.exists(libfile)) readLines(libfile,warn=FALSE),
             path.expand("~/R/frozen_slider_001_R42"))
  .libPaths(c(extra[dir.exists(extra)],.libPaths()))
  if (!requireNamespace("susieRSlidePrior",quietly=TRUE))
    stop("Set SLIDER_R_LIBRARY to the R library containing susieRSlidePrior.")
  if (as.character(getNamespaceVersion("susieRSlidePrior"))!="0.3.0")
    stop("The GTEx scan used susieRSlidePrior 0.3.0. Check SLIDER_R_LIBRARY and restart R.")
  env <- new.env(parent=environment(stress_engine))
  files <- file.path(runtime,c("scan/scan_core.R","scan/slide_prior_em_utils.R",
                               "scan/fit_helpers.R","slider_em_utils.R"))
  for (f in files) sys.source(f,envir=env)
  env$functions_md5 <- unname(tools::md5sum(files))
  env
}

# A small design deliberately spanning sparse and abundant transcripts,
# two single-sex settings and two mixed-sex settings. Supply a custom grid
# to vary additional parameters. Each row is run for both signs of beta.
direction_design <- function(tissues=c("Uterus","Testis","Brain","Blood Vessel"),
                             reads=c(.05,2,40), effects=c(.4,.8), phi=.15, maf=.32) {
  d <- expand.grid(tissue=tissues,reads=reads,effect=effects,phi=phi,maf=maf,
                   KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  d$scenario <- with(d,paste0(tissue," / q=",reads," / a=",effect," / phi=",phi," / p=",maf))
  d
}

# Generate diploid hard calls in a synthetic 866-donor reference cohort.
# Nearby markers copy part of the causal haplotype, the rest are independent.
# The global and within-tissue QC rules are the original rules. We condition
# the injected SNP on at least five donors in each class, so delta is free.
stress_genotypes <- function(n,p,maf,engine,settings) {
  for (attempt in seq_len(200L)) {
    N <- 866L
    h <- rbinom(2L*N,1L,maf)
    copy <- c(seq(.95,.4,length.out=ceiling((p-1)/2)),rep(0,floor((p-1)/2)))
    X <- matrix(rbinom(2L*N*(p-1L),1L,maf),nrow=2L*N)
    inherited <- matrix(runif(length(X)),nrow=2L*N)<rep(copy,each=2L*N)
    X[inherited] <- h[row(X)[inherited]]
    X <- cbind(h,X)
    X <- X[seq_len(N),,drop=FALSE]+X[N+seq_len(N),,drop=FALSE]
    storage.mode(X) <- "double"
    dimnames(X) <- list(paste0("D",seq_len(N)),c("causal",paste0("tag",seq_len(p-1L))))
    X <- engine$ia_qc(X,settings$min_maf,settings$hwe_thresh)$X
    X <- X[seq_len(n),,drop=FALSE]
    keep <- colSums(X)>=settings$min_n_rec & colSums(X*X)-colSums(X)^2/n>0
    X <- X[,keep,drop=FALSE]
    if (ncol(X)<settings$L || !"causal" %in% colnames(X)) next
    if (min(tabulate(X[,"causal"]+1L,3L))>=settings$min_obs) return(X)
  }
  stop("No eligible genotype draw. Check MAF and donor count.")
}

stress_draw <- function(row,n,p,engine,settings) {
  X <- stress_genotypes(n,p,row$maf,engine,settings)
  sex <- switch(row$tissue, Uterus=rep(0,n), Ovary=rep(0,n), Vagina=rep(0,n),
                Prostate=rep(1,n), Testis=rep(1,n), rbinom(n,1,.5))
  depth <- round(3e7*exp(rnorm(n,0,.35)))
  list(X=X,sex=sex,depth=depth,u=runif(n))
}

# Strict additivity on the original, depth-adjusted expectation scale.
# For fixed depth, E[C|G=1] is exactly halfway between G=0 and G=2.
# Dispersion = phi in Var(C) = mu + phi*mu^2. Coupled quantiles give
# paired noise for the two slopes. No clipping, rounding or log link on q.
stress_responses <- function(draw,row,sgn,engine) {
  x <- draw$X[,"causal"]
  g <- 0:2
  q <- row$reads*(1+sgn*row$effect*(g-1))
  stopifnot(all(q>0),isTRUE(all.equal(q[2],mean(q[c(1,3)]),tolerance=1e-12)))
  sf <- draw$depth/mean(draw$depth)
  mu <- sf*q[1L+x]
  y <- if (row$phi==0) qpois(draw$u,mu) else qnbinom(draw$u,size=1/row$phi,mu=mu)
  ph <- data.frame(SUBJID=rownames(draw$X),SEX=as.numeric(draw$sex),
                   count=y,total_read_count=draw$depth)
  fit_ph <- engine$ia_pheno(ph,rownames(draw$X),50L)
  if (fit_ph$status=="ok") stopifnot(identical(fit_ph$ids,rownames(draw$X)))
  adjust <- function(v) as.numeric(resid(lm(v~SEX,data=ph)))
  normal <- engine$ia_ranknorm
  z <- normal(log1p(y/sf))
  first <- adjust(z)
  # This sensitivity preserves exact ties among identical counts within sex.
  safe <- normal(z-ave(z,ph$SEX,FUN=mean))
  prod <- if (fit_ph$status=="ok") as.numeric(fit_ph$y) else NULL
  if (!is.null(prod)) stopifnot(identical(prod,as.numeric(normal(first))))
  split_zero <- any(vapply(split(first[y==0],ph$SEX[y==0]),
                            function(v) length(unique(v))>1L,logical(1)))
  # Gaussian benchmark has additive conditional means and constant variance.
  gauss <- q[1L+x]+sqrt(row$reads+row$phi*row$reads^2)*qnorm(draw$u)
  scale_sd <- function(v) if (sd(v)>0) v/sd(v) else v
  ys <- list(raw=scale_sd(adjust(y/sf)),rank1=first,gtex=prod,tie_safe=safe,
             gaussian=scale_sd(adjust(gauss)))
  list(y=ys,zero=mean(y==0),split_zero=split_zero,
       n_zero=sum(y==0),pre_rank_sd=sd(first),mu0=q[1],mu1=q[2],mu2=q[3])
}

stress_D <- function(y,g) {
  m <- vapply(0:2,function(k) mean(y[g==k]),numeric(1))
  (m[2]-(m[1]+m[3])/2)/sd(y)
}

stress_leads <- function(f,engine) {
  cs <- engine$sem_cs(f)
  if (!nrow(cs)) return(NULL)
  rows <- lapply(seq_len(nrow(cs)),function(i) {
    j <- cs$lead_index[i]
    if (f$delta_forced[j]) return(NULL)
    e <- cs$component[i]
    sc <- f$X_column_scale_factors[j]
    z <- engine$sem_delta(f$alpha_delta[e,j,],f$delta_grid)
    stopifnot(is.finite(sc),sc>0,is.finite(z$lfsr),is.finite(f$mu[e,j]),is.finite(f$mu_delta[e,j]))
    data.frame(cs=cs$cs[i],lead=colnames(f$alpha)[j],
               causal_lead=colnames(f$alpha)[j]=="causal",pip=unname(f$pip[j]),
               purity=cs$purity[i],beta=unname(f$mu[e,j]/sc),delta=z$delta_mean,
               lfsr=z$lfsr,joint=unname(f$mu_delta[e,j]/sc))
  })
  do.call(rbind,rows)
}

stress_fit <- function(X,y,w,s,engine) {
  # Fix any internal random subsampling in the same way across arms.
  set.seed(s$seed)
  suppressMessages(engine$em_fit(X,y,w,s,warm=NULL))
}

# These tests are not included in the simulation rates.
direction_checks <- function(engine,s,w) {
  set.seed(429L)
  X <- stress_genotypes(400L,24L,.38,engine,s)
  g <- X[,"causal"]
  y <- g+.65*(g==1)+rnorm(length(g),sd=.28)
  f <- stress_fit(X,y,w,s,engine)
  reversed <- stress_fit(X,-y,w,s,engine)
  a <- stress_leads(f,engine)
  b <- stress_leads(reversed,engine)
  stopifnot(nrow(a)>0,any(a$causal_lead & a$delta>0 & a$lfsr<.05),
            identical(a$lead,b$lead),max(abs(f$pip-reversed$pip))<1e-7,
            max(abs(a$delta-b$delta),abs(a$lfsr-b$lfsr),abs(a$beta+b$beta),
                abs(a$joint+b$joint))<1e-7)
  TRUE
}

stress_block <- function(block,design,weights,arms,priors,p,s,engine,seed) {
  fits <- leads <- list()
  k <- 0L
  for (i in seq_len(nrow(design))) {
    row <- design[i,,drop=FALSE]
    # Each block and scenario is reproducible independently of worker order.
    set.seed(seed+10000L*block+i)
    t <- weights[weights$tissue==row$tissue,]
    n <- unique(t$donors)
    stopifnot(length(n)==1L,n>=50,n<=866)
    draw <- stress_draw(row,n,p,engine,s)
    g <- draw$X[,"causal"]
    for (sgn in c(-1,1)) {
      r <- stress_responses(draw,row,sgn,engine)
      id <- paste(block,i,sgn,sep="_")
      for (arm in arms) for (prior in priors) {
        k <- k+1L
        y <- r$y[[arm]]
        ok <- length(y)==n && all(is.finite(y)) && var(y)>1e-12
        meta <- data.frame(block,id,scenario=row$scenario,tissue=row$tissue,
          effect_sign=sgn,arm,prior,zero_fraction=r$zero,n=n,p=ncol(draw$X),
          n2=sum(g==2),mu0=r$mu0,mu1=r$mu1,mu2=r$mu2,phi=row$phi)
        fit <- NULL
        if (ok) {
          w <- engine$spe_prior(t[t$method==prior,],row$tissue)
          fit <- tryCatch(stress_fit(draw$X,y,w,s,engine),error=function(e)
            stop("Fit failed for ",id," / ",arm," / ",prior,": ",conditionMessage(e)))
          a <- stress_leads(fit,engine)
          if (NROW(a)>0) leads[[length(leads)+1L]] <- cbind(meta[rep(1,nrow(a)),],a)
        }
        fits[[k]] <- data.frame(meta,status=if(ok)"ok" else "zero_phenotype_variance",
          D=if(ok)stress_D(y,g) else NA_real_, split_zero=r$split_zero,
          pre_rank_sd=r$pre_rank_sd,n_cs=if(ok)length(fit$sets$cs) else 0L)
      }
    }
  }
  all_fits <- do.call(rbind,fits)
  all_leads <- if (length(leads)) do.call(rbind,leads) else
    data.frame(meta[FALSE,],cs=character(),lead=character(),causal_lead=logical(),
               pip=numeric(),purity=numeric(),beta=numeric(),delta=numeric(),
               lfsr=numeric(),joint=numeric())
  stopifnot(nrow(all_fits)==nrow(design)*2L*length(arms)*length(priors),
            !anyDuplicated(all_fits[c("id","arm","prior")]))
  list(fits=all_fits,leads=all_leads)
}

slider_direction_stress <- function(mode=c("pilot","regional","full"), blocks=NULL,
    design=NULL, priors=c("unimodal","npmle"), arms=c("raw","rank1","gtex","tie_safe","gaussian"),
    p=24L, L=NULL, seed=241201L, out=NULL, task=NULL, tasks=NULL, collect=FALSE,
    weights_file="script/sim/data/direction_priors.csv") {
  mode <- match.arg(mode)
  if (is.null(L)) L <- if(mode=="pilot") 1L else 10L
  if (is.null(blocks)) blocks <- switch(mode,pilot=25L,regional=1L,full=50L)
  if (is.null(out)) out <- file.path("output/slider_direction_stress",mode)
  if (!file.exists(weights_file)) stop("Missing ",weights_file,". See README_direction_stress.md.")
  weights <- read.csv(weights_file,check.names=FALSE)
  if (is.null(design)) design <- if (mode=="full") direction_design(unique(weights$tissue)) else direction_design()
  stopifnot(nrow(design)>0L,nrow(design)<10000L,!anyDuplicated(design$scenario),
    all(design$reads>0),all(design$effect>=0 & design$effect<1),all(design$phi>=0),
    all(design$maf>.05 & design$maf<=.5),all(design$tissue %in% weights$tissue),
    length(priors)>0L,all(priors %in% c("unimodal","npmle")), !anyDuplicated(priors),
    length(arms)>0L,all(arms %in% c("raw","rank1","gtex","tie_safe","gaussian")),!anyDuplicated(arms),
    blocks>=1,blocks==as.integer(blocks),p>=max(2L,L),p==as.integer(p),L>=1L,L==as.integer(L),
    seed+1e4*blocks+1e4<.Machine$integer.max)
  if (is.null(task)) task <- 1L
  if (is.null(tasks)) tasks <- 1L
  stopifnot(task>=1L,task<=tasks,tasks<=blocks)
  engine <- stress_engine()
  s <- engine$spe_settings()
  s$L <- as.integer(L)
  s$max_iter <- 100L
  s$tol <- 1e-4
  for (prior in priors) {
    t <- weights[weights$method==prior,]
    engine$spe_validate_priors(t)
    stopifnot(all(design$tissue %in% t$tissue))
  }
  config <- list(design=design,priors=priors,arms=arms,p=p,s=s,seed=seed,
     weights=unname(tools::md5sum(weights_file)),engine=engine$functions_md5,
     script=unname(tools::md5sum("script/sim/slider_direction_stress.R")),
     R=R.version.string,version=as.character(getNamespaceVersion("susieRSlidePrior")))
  cache <- file.path(out,"blocks")
  dir.create(cache,recursive=TRUE,showWarnings=FALSE)
  paths <- file.path(cache,sprintf("block_%05d.rds",seq_len(blocks)))
  read_block <- function(f) {
    if (!file.exists(f)) stop("Missing ",f,". Finish all tasks first.")
    obj <- readRDS(f)
    if (!identical(config,obj$config)) stop("Different settings or code in ",f,". Choose a new out directory.")
    obj
  }
  if (!collect) {
    direction_checks(engine,s,engine$spe_prior(weights[weights$method==priors[1],],design$tissue[1]))
    for (i in seq.int(task,blocks,by=tasks)) {
      if (file.exists(paths[i])) {invisible(read_block(paths[i]));next}
      message("Running block ",i," / ",blocks,", L=",L)
      elapsed <- system.time(obj <- stress_block(i,design,weights,arms,priors,p,s,engine,seed))
      obj$config <- config
      obj$elapsed <- unname(elapsed["elapsed"])
      engine$em_atomic_rds(obj,paths[i])
      message("Saved ",nrow(obj$fits)," attempts in ",round(obj$elapsed,1)," seconds")
    }
    if (tasks>1L) return(invisible(paths[seq.int(task,blocks,by=tasks)]))
  }
  chunks <- lapply(paths,read_block)
  fits <- do.call(rbind,lapply(chunks,"[[","fits"))
  leads <- do.call(rbind,lapply(chunks,"[[","leads"))
  stopifnot(!anyDuplicated(fits[c("id","arm","prior")]),length(unique(fits$block))==blocks)
  write.csv(fits,file.path(out,"fits.csv"),row.names=FALSE)
  write.csv(leads,file.path(out,"leads.csv"),row.names=FALSE)
  write.csv(design,file.path(out,"design.csv"),row.names=FALSE)
  writeLines(c(capture.output(str(config)),capture.output(sessionInfo())),file.path(out,"run.txt"))
  source("script/sim/slider_direction_summary.R",local=TRUE)
  ans <- direction_summary(fits,leads,out)
  print(ans$pooled[c("prior","arm","n_ok","n_leads","n_calls","call_pct","called_same_pct","mean_D")],
        digits=4,row.names=FALSE)
  message("Results in ",out)
  invisible(ans)
}

if (sys.nframe()==0L) {
  a <- commandArgs(trailingOnly=TRUE)
  mode <- if(length(a)) a[1] else "pilot"
  collect <- "--collect" %in% a
  job <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID","1"))
  jobs <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_COUNT","1"))
  slider_direction_stress(mode,task=job,tasks=jobs,collect=collect)
}
