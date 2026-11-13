args<-commandArgs(TRUE);project<-normalizePath(args[1],winslash="/")
source(file.path(project,"code/fitter.R"))
dir.create(file.path(project,"lib"),showWarnings=FALSE)
dll<-file.path(project,"lib",paste0("two_prior",.Platform$dynlib.ext))
if(!file.exists(dll)||!file.exists(file.path(project,"lib/kernel_verified_md5.txt"))) {
  unlink(c(dll,file.path(project,"lib/two_prior.o")))
  cpp<-file.path(project,"lib/two_prior.cpp")
  stopifnot(file.copy(file.path(project,"code/two_prior.cpp"),cpp,overwrite=TRUE))
  old<-setwd(dirname(cpp))
  rc<-system2(file.path(R.home("bin"),"R"),c("CMD","SHLIB","two_prior.cpp","-o",basename(dll)))
  setwd(old)
  if(rc!=0L||!file.exists(dll))stop("Native experiment kernel build failed; installed package is unchanged")
}
library(susieRSlidePrior)
set.seed(12026)
X<-matrix(rbinom(200*8,2,.35),200,8);X[,8]<-0;X[1:4,8]<-1
colnames(X)<-paste0("snp",1:8)
y<-1.2*(X[,1]+.5*(X[,1]==1))+.4*X[,2]+rnorm(200,sd=.7)
a<-list(X=X,y=y,L=2L,standardize=FALSE,estimate_prior_method="EM",min_obs=5L,
        max_iter=5000L,tol=1e-7,delta_grid=seq(-1,1,.125),delta_prior=rep(1/17,17))
old<-do.call(susieRSlidePrior::susie,a)
two_load_fitter(project)
a$cache_heterozygotes<-TRUE
new<-do.call(susieRSlidePrior::susie,a)
for(n in c("alpha","mu","mu2","alpha_delta","delta_prior_counts","elbo"))
  if(!isTRUE(all.equal(old[[n]],new[[n]],tolerance=1e-9)))stop("Original-grid regression failed: ",n)
two_counts(new,a$delta_grid,a$delta_prior)
wide<-two_initial(TRUE,NULL)
stopifnot(length(wide$grid)==25L,abs(sum(wide$weights)-1)<1e-12,
  abs(sum(wide$weights[wide$grid<=-.5])-.25)<1e-12,
  abs(sum(wide$weights[abs(wide$grid)<.5])-.5)<1e-12,
  abs(sum(wide$weights[wide$grid>=.5])-.25)<1e-12)
a$delta_grid<-wide$grid;a$delta_prior<-wide$weights
extended<-do.call(susieRSlidePrior::susie,a)
two_counts(extended,wide$grid,wide$weights)
a$model_init<-extended;a$delta_prior<-rep(1/25,25)
warmed<-do.call(susieRSlidePrior::susie,a)
two_counts(warmed,a$delta_grid,a$delta_prior)
# Independent L=1, fixed-variance Gaussian integration across SNP x grid.
for(delta in c(-1.5,1.5)) {
  set.seed(12027)
  Z<-matrix(rbinom(250*3,2,.4),250,3);colnames(Z)<-paste0("z",1:3)
  yy<-2*(Z[,1]+delta*(Z[,1]==1))+rnorm(250,sd=.35)
  V<-.4*var(yy);sigma2<-.35^2
  fit<-susieRSlidePrior::susie(Z,yy,L=1,standardize=FALSE,scaled_prior_variance=.4,
    residual_variance=sigma2,estimate_prior_variance=FALSE,estimate_residual_variance=FALSE,
    delta_grid=wide$grid,delta_prior=wide$weights,max_iter=1000,tol=1e-9,min_obs=0)
  logw<-matrix(0,3,25)
  for(k in seq_along(wide$grid)) {
    D<-scale(Z+wide$grid[k]*(Z==1),center=TRUE,scale=FALSE)
    ss<-colSums(D^2);xy<-drop(crossprod(D,yy-mean(yy)))
    logw[,k]<-log(wide$weights[k])+(-log1p(V*ss/sigma2)+V*xy^2/(sigma2*(sigma2+V*ss)))/2
  }
  posterior<-exp(logw-max(logw));posterior<-posterior/sum(posterior)
  if(max(abs(fit$alpha_delta[1,,]-posterior))>1e-7)stop("Extended-grid exact posterior check failed")
}
cat("PASS: original-grid numerical equivalence, 25-point mass split, wide warm starts and exact Gaussian integration.\n")
writeLines(capture.output(sessionInfo()),file.path(project,"R_sessionInfo.txt"))
writeLines(unname(tools::md5sum(dll)),file.path(project,"lib/kernel_verified_md5.txt"))
