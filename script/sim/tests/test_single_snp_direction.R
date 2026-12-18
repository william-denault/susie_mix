# Run with Rscript --vanilla script/sim/tests/test_single_snp_direction.R
source("script/sim/single_snp_direction.R")
source("script/sim/single_snp_summary.R")
g <- one_snp_grid(10,.4,-1:1)
stopifnot(all(g$mu0==c(10,14,6,14,6,14,6)), all(g$mu1==c(10,14,6,10,10,6,14)),
          all(g$mu2==c(10,6,14,6,14,6,14)), is.na(g$truth[1]),
          all((g$mu1[-1]-10)==g$beta[-1]*g$truth[-1]))
# Both arms use exactly the same depth-adjusted simulated counts.
e <- stress_engine()
s <- e$spe_settings()
s$L <- 1L
s$max_iter <- 100L
s$tol <- 1e-4
set.seed(101)
n <- 180L
X <- one_snp_draw(n,.32,e,s)
stopifnot(identical(dim(X),c(n,1L)),all(tabulate(X[,1]+1,3)>=5))
sex <- rbinom(n,1,.5)
depth <- round(3e7*exp(rnorm(n,0,.35)))
u <- runif(n)
r <- one_snp_outcomes(X,sex,depth,u,c(6,6,14),.15,e,s)
sf <- depth/mean(depth)
counts <- qnbinom(u,size=1/.15,mu=sf*(6+8*(X[,1]==2)))
z <- as.numeric(resid(lm(I(counts/sf)~sex)))
ranknorm <- function(v) qnorm((rank(v,ties.method="average")-.5)/length(v))
first <- ranknorm(log1p(counts/sf))
stopifnot(isTRUE(all.equal(r$raw,z/sd(z))),
          isTRUE(all.equal(r$gtex,unname(ranknorm(resid(lm(first~sex)))))))
# Changing the sign of a phenotype should change only the effect sign.
w <- read.csv("script/sim/data/direction_priors.csv")
prior <- e$spe_prior(subset(w,method=="unimodal"),"Blood Vessel")
y <- 1.5*(X[,1]>0) + .1*rnorm(n)
a <- one_snp_fit(X,y,prior,s,e)
b <- one_snp_fit(X,-y,prior,s,e)
stopifnot(a["bhat"]>0,a["dhat"]>0,a["lfsr"]<.05,abs(a["bhat"]+b["bhat"])<1e-8,
          abs(a["dhat"]-b["dhat"])<1e-8,abs(a["lfsr"]-b["lfsr"])<1e-8)
# A constant phenotype, a zero variance component and a small positive V
# are distinct cases. A zero V must not count as a detected delta.
empty <- one_snp_outcomes(X,sex,depth,rep(1e-15,n),c(.05,.05,.05),.15,e,s)
stopifnot(is.null(empty$raw),is.null(empty$gtex))
s$estimate_prior_method <- "optim"
zero <- one_snp_fit(X,as.numeric(resid(lm(y~factor(X[,1])))),prior,s,e)
stopifnot(zero["V"]==0,zero["cs"]==0,is.na(zero["dhat"]))
# Exercise both priors, the null, weak and strong effects, plus the paired
# summaries. Simulate a known selection gap without introducing sign errors.
tmp <- tempfile()
x <- single_snp_direction(effects=c(.025,.4),reps=2L,out=tmp,plot=FALSE)
d <- x$trials
stopifnot(nrow(d)==104L,nrow(x$by_truth)==52L,all(x$by_truth$trials==2L),
          all(x$nonadditive$true_same_before_pct==50),all(x$nonadditive$trials==16L),
          all(x$switches$neither+x$switches$raw_only+x$switches$gtex_only+x$switches$both==2),
          !any(d$call & (!d$cs | d$V==0)))
d$bhat <- d$beta
d$dhat <- d$truth
d$cs <- TRUE
d$call <- d$a>0 & (d$arm=="raw" | d$truth*d$sign>0)
check <- single_snp_summary(d)
stopifnot(all(check$paired$change_pp==100),all(check$paired$mcse_pp==0),
          all(check$nonadditive$estimated_same_pct_calls==ifelse(check$nonadditive$arm=="raw",50,100)))
cat("All single-SNP checks passed.\n")
