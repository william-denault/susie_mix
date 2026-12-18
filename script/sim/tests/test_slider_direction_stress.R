# Run from the project root with Rscript --vanilla.
source("script/sim/slider_direction_stress.R")
engine <- stress_engine()
settings <- engine$spe_settings()
settings$L <- 1L
settings$max_iter <- 100L
settings$tol <- 1e-4
weights <- read.csv("script/sim/data/direction_priors.csv")
w <- engine$spe_prior(subset(weights,method=="unimodal"),"Brain")
stopifnot(direction_checks(engine,settings,w))
design <- direction_design(c("Uterus","Brain"),c(.05,20),.6)
set.seed(19)
for (i in seq_len(nrow(design))) {
  row <- design[i,]
  n <- unique(weights$donors[weights$tissue==row$tissue])
  draw <- stress_draw(row,n,24,engine,settings)
  stopifnot(nrow(draw$X)==n,min(table(draw$X[,"causal"]))>=5)
  for (sgn in c(1,-1)) {
    r <- stress_responses(draw,row,sgn,engine)
    stopifnot(isTRUE(all.equal(r$mu0+r$mu2,2*r$mu1)),sign(r$mu2-r$mu0)==sgn)
    # Independent implementation of the order of operations in the scan.
    depth <- draw$depth/mean(draw$depth)
    mu <- depth*row$reads*(1+sgn*row$effect*(draw$X[,"causal"]-1))
    y <- qnbinom(draw$u,size=1/row$phi,mu=mu)
    ranknorm <- function(x) qnorm((rank(x,ties.method="average")-.5)/length(x))
    sex <- draw$sex
    v <- ranknorm(log1p(y/depth))
    target <- ranknorm(resid(lm(v~sex)))
    if (var(target)>1e-12) stopifnot(isTRUE(all.equal(unname(target),r$y$gtex)))
    for (t in unique(sex)) stopifnot(length(unique(r$y$tie_safe[sex==t & y==0]))<=1L)
  }
}
# All-zero counts yield no valid production phenotype.
draw$u[] <- 1e-12
r <- stress_responses(draw,design[2,],1,engine)
stopifnot(r$zero==1,is.null(r$y$gtex))
# Task order must not change the simulated inputs or summaries.
out <- tempfile()
tiny <- direction_design("Brain",c(1,40),.65)
run <- function(...) slider_direction_stress("pilot",blocks=2,design=tiny,
    priors="unimodal",arms=c("raw","gtex","tie_safe"),out=out,...)
run(task=2,tasks=2)
run(task=1,tasks=2)
a <- run(collect=TRUE)
b <- run()
stopifnot(identical(a,b),all(a$pooled$n_fits==8),
          all(a$pooled$n_calls<=a$pooled$n_leads),
          all(a$paired$n_pairs==8),file.exists(file.path(out,"fits.csv")))
cat("All direction stress checks passed.\n")
