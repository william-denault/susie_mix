#!/usr/bin/env Rscript
# From the susie_mix root, Rscript --vanilla script/sim/run_single_snp_partial.R
# Same random numbers and prior settings as the original single-SNP pilot.
source("script/sim/single_snp_direction.R")

run_single_snp_partial <- function(out="output/single_snp_partial",
    controls="output/single_snp_direction", reuse=TRUE, reps=100L, render=TRUE) {
  deltas <- c(-1,0,1,-.25,.25,-.5,.5)
  tissue <- "Blood Vessel"
  effects <- c(.025,.10,.20,.40,.60)
  seed <- 12031L
  priors <- c("unimodal","npmle")
  grid <- one_snp_grid(10,effects,deltas)
  if (!reuse || !file.exists(file.path(controls,"trials.csv"))) {
    result <- single_snp_direction(deltas=deltas,reps=reps,out=out,plot=FALSE)
    x <- result$trials
  } else {
    # The first 31 cells are exactly those in the previous pilot. Check
    # matching genotype counts and an independently regenerated control
    # phenotype before accepting each replicate of the existing data.
    tab <- read.csv("script/sim/data/direction_priors.csv")
    n <- unique(tab$donors[tab$tissue==tissue])
    eng <- stress_engine()
    s <- eng$spe_settings()
    s$L <- 1L
    s$max_iter <- 100L
    s$tol <- 1e-4
    w <- setNames(lapply(priors,function(p)
      eng$spe_prior(tab[tab$method==p,],tissue)),priors)
    old <- read.csv(file.path(controls,"trials.csv"))
    old <- old[old$rep<=reps,]
    oldw <- read.csv(file.path(controls,"priors.csv"))
    sel <- which(abs(grid$truth) %in% c(.25,.5))
    anchor <- which(grid$truth==0 & grid$beta==6)
    stopifnot(n==450, length(anchor)==1L, nrow(old)==124L*reps,
      all(old$tissue==tissue & old$n==n & old$maf==.32 & old$phi==.15 &
          old$variance_method=="EM" & old$cutoff==.05 & old$q==10),
      identical(sort(unique(old$prior)),sort(priors)),
      all(oldw$delta==s$delta_grid),all(vapply(priors,function(p)
        max(abs(oldw[[p]]-w[[p]]))<1e-12,logical(1))),
      all(old$beta==grid$beta[old$cell]),all(old$mu1==grid$mu1[old$cell]),
      all(old$truth==grid$truth[old$cell] | old$a==0))
    dir.create(out,recursive=TRUE,showWarnings=FALSE)
    message("Extending ",reps," replicates with ",length(sel)," truth cells, two priors and two arms")
    add <- lapply(seq_len(reps),function(i) {
      # Refit one additive cell to verify the original inputs and software.
      ix <- c(anchor,sel)
      d <- one_snp_replicate(i,tissue,n,.32,.15,grid[ix,],w,eng,s,seed)
      d$cell <- ix[d$cell]
      a <- d[d$cell==anchor,]
      b <- old[old$rep==i & old$cell==anchor,]
      cols <- c("n0","n1","n2","zeros","D","bhat","dhat","lfsr")
      stopifnot(identical(a$prior,b$prior),identical(a$arm,b$arm),
        max(abs(as.matrix(a[cols])-as.matrix(b[cols])))<1e-8)
      d <- d[d$cell!=anchor,]
      d$cs <- as.logical(d$cs)
      d$call <- d$cs & is.finite(d$lfsr) & d$V>0 & d$lfsr<.05
      d$cutoff <- .05
      d$variance_method <- s$estimate_prior_method
      if (i==1L || i%%10L==0L) message("Verified and fitted replicate ",i," / ",reps)
      d
    })
    x <- rbind(old,do.call(rbind,add))
    x <- x[order(x$rep,x$cell,x$arm,x$prior),]
    stopifnot(nrow(x)==reps*nrow(grid)*4L,!anyNA(x$call),
      !anyDuplicated(x[c("rep","prior","arm","cell")]))
    write.csv(x,file.path(out,"trials.csv"),row.names=FALSE)
    write.csv(oldw,file.path(out,"priors.csv"),row.names=FALSE)
    writeLines(c(paste("seed",seed),paste("controls",controls),capture.output(str(s)),
                 capture.output(sessionInfo())),file.path(out,"run.txt"))
  }
  if (render) return(invisible(render_single_snp_partial(x,out)))
  invisible(x)
}

render_single_snp_partial <- function(x,out) {
  source("script/sim/single_snp_summary.R",local=TRUE)
  source("script/sim/partial_sign_summary.R",local=TRUE)
  source("script/figure_manuscript/10_single_snp_direction.R",local=TRUE)
  source("script/figure_manuscript/11_sign_concordance.R",local=TRUE)
  single_snp_summary(x,out)
  ans <- partial_sign_summary(x,file.path(out,"concordance"))
  plot_single_snp(x,out)
  plot_sign_concordance(ans,out)
  if (requireNamespace("base64enc",quietly=TRUE)) {
    source("script/figure_manuscript/12_partial_report.R",local=TRUE)
    write_partial_report(ans,out)
  } else message("Install base64enc to create the optional offline HTML report.")
  ans
}

if (sys.nframe()==0L) run_single_snp_partial()
