.libPaths(c("tmp/slider_prior_impl/library",.libPaths()))
project<-normalizePath(Sys.getenv("TWO_TEST_PROJECT","tmp/two_tissue_validation_v2"),winslash="/")
source(file.path(project,"code/fitter.R"));two_load_fitter(project)
set.seed(62026);fits<-0L
for(n in c(70L,150L))for(wide in c(FALSE,TRUE)) {
  X<-matrix(rbinom(n*15,2,.35),n,15);colnames(X)<-paste0("v",1:15)
  X[,15]<-0;X[1:4,15]<-1
  y<-2*(X[,1]+1.25*(X[,1]==1))+rnorm(n,sd=.6)
  thyroid<-exp(-2*seq(-1,1,.125)^2);thyroid<-thyroid/sum(thyroid)
  init<-two_initial(wide,thyroid);warm<-NULL;bound<- -Inf
  for(i in 1:5) {
    a<-list(X=X,y=y,L=10,standardize=FALSE,estimate_prior_method="EM",
      delta_grid=init$grid,delta_prior=init$weights,min_obs=5,max_iter=5000,tol=1e-5)
    if(!is.null(warm))a$model_init<-warm
    fit<-do.call(susieRSlidePrior::susie,a);fits<-fits+1L
    cat("Bound case: n=",n," wide=",wide," map=",i," converged=",fit$converged,
      " iterations=",fit$niter," last ELBO change=",tail(diff(fit$elbo),1),"\n")
    if(!isTRUE(fit$converged))saveRDS(fit,file.path(project,"bound_unconverged.rds"))
    c<-two_counts(fit,init$grid,init$weights)$counts
    value<-tail(fit$elbo,1)
    stopifnot(value>=bound-1e-8)
    w<-if(sum(c)>0)unname(c/sum(c))else init$weights
    bound<-value+two_qgain(c,init$weights,w)
    warm<-fit;warm$call<-NULL;init$weights<-w
  }
}
cat("PASS:",fits,"L=10 fits confirm the exact M-step variational-bound increment and warm refit safeguard on both grids/sample sizes.\n")
