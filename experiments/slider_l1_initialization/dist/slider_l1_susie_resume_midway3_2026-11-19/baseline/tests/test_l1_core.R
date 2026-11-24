args <- commandArgs(TRUE)
bundle <- if(length(args))args[1]else"experiments/slider_l1_initialization/dist/slider_l1_initialization_midway3_2026-11-19"
source(file.path(bundle,"l1_core.R"));source(file.path(bundle,"scan_core.R"))
set.seed(119);n <- 65L;p <- 7L
X <- matrix(rbinom(n*p,2,.32),n,p);colnames(X) <- paste0("snp",1:p)
y <- 1.3*(X[,2]+.25*(X[,2]==1))+rnorm(n,sd=.6);y <- y-mean(y)
s <- l1_statistics(X,y);V <- .8;sigma2 <- .9
ev <- l1_evaluate(s,sigma2,V,TRUE)
explicit <- matrix(NA_real_,p,17)
for(j in 1:p)for(k in 1:17) {
  z <- X[,j]+l1_grid()[k]*(X[,j]==1);z <- z-mean(z)
  R <- chol(sigma2*diag(n)+V*tcrossprod(z))
  v <- forwardsolve(t(R),y)
  explicit[j,k] <- -.5*n*log(2*pi)-sum(log(diag(R)))-.5*sum(v^2)
}
stopifnot(max(abs(ev$logBF+ev$log_null-explicit))<1e-9)
stopifnot(abs(ev$loglik-(l1_lse(explicit)-log(length(explicit))))<1e-9)
par <- log(c(V,sigma2));h <- 1e-5
numeric_gradient <- vapply(1:2,function(i) {
  a <- b <- par;a[i] <- a[i]+h;b[i] <- b[i]-h
  (l1_evaluate(s,exp(a[2]),exp(a[1]))$loglik-l1_evaluate(s,exp(b[2]),exp(b[1]))$loglik)/(2*h)
},numeric(1))
stopifnot(max(abs(ev$gradient-numeric_gradient))<1e-6)
fit <- l1_scan(X,y)
stopifnot(fit$row$V>0,fit$row$variance_status=="interior_ML",fit$row$nuisance_max_gradient<1e-5)
stopifnot(abs(sum(fit$row[l1_columns("delta_prob_")])-1)<1e-9)
frozen <- l1_evaluate(s,fit$row$sigma2,fit$row$V)
expected <- apply(frozen$logBF,2,l1_lse)-log(p)
stopifnot(max(abs(as.numeric(fit$row[l1_columns("log_BF_")])-expected))<1e-9)
# Duplicating every candidate model leaves a uniform-SNP averaged likelihood unchanged.
XX <- cbind(X,X);colnames(XX) <- paste0("copy",1:ncol(XX))
dup <- l1_evaluate(l1_statistics(XX,y),sigma2,V)
stopifnot(max(abs(apply(dup$logBF,2,l1_lse)-log(2*p)-(apply(ev$logBF,2,l1_lse)-log(p))))<1e-10)
# An orthogonal phenotype has no association with any slider-coded genotype.
Z <- cbind(1,X,1*(X==1));null_y <- qr.resid(qr(Z),rnorm(n))
null <- l1_scan(X,null_y)
stopifnot(null$row$V==0,all(unlist(null$row[l1_columns("log_BF_")])==0),
          max(abs(unlist(null$row[l1_columns("delta_prob_")])-1/17))<1e-12)
# Fixed-variance Bayes factors agree with the original scientific scan.
old <- ia_scan(X,y,scaled_beta_variance=.2)
old_ev <- l1_evaluate(s,var(y),.2*var(y))
recovered <- log(as.matrix(old[ia_weights()]))+old$log_bf_slider+log(17)
stopifnot(max(abs(recovered-old_ev$logBF))<1e-9)
# A strong-signal solution cannot be exported when the optimizer reports failure.
bad <- new.env(parent=globalenv())
sys.source(file.path(bundle,"l1_core.R"),bad)
bad$optim <- function(...) {z <- stats::optim(...);z$convergence <- 1L;z}
rejected <- tryCatch({bad$l1_scan(X,y);FALSE},error=function(e)
  grepl("did not validate",conditionMessage(e),fixed=TRUE))
stopifnot(rejected)
# A nominally successful optimizer must also pass the independent gradient check.
bad$optim <- function(...) {z <- stats::optim(...);z$par <- z$par+c(.1,.1);z$convergence <- 0L;z}
rejected <- tryCatch({bad$l1_scan(X,y);FALSE},error=function(e)
  grepl("did not validate",conditionMessage(e),fixed=TRUE))
stopifnot(rejected)
# Check several null/weak/strong cases for variance convergence and null protection.
for(seed in 1:12) {
  set.seed(seed);XX <- matrix(rbinom(120*35,2,.2),120,35);colnames(XX) <- paste0("s",1:35)
  yy <- (seed%%4)*.6*(XX[,1]+(.125*(seed%%5-2))*(XX[,1]==1))+rnorm(120)
  rr <- l1_scan(XX,yy)
  stopifnot(rr$row$nuisance_gain>=-1e-8,rr$row$sigma2>0,rr$row$V>=0)
}
cat("PASS: explicit Gaussian integration; analytic nuisance gradient; all-SNP likelihood average; duplicate-model invariance; V=0 boundary; original fixed-variance equivalence; convergence-failure rejection; independent gradient rejection; 12 nuisance-fit cases.\n")
