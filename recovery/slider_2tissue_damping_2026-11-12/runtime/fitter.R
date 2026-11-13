# The package installation is never modified. These two bindings are replaced
# only in this experiment's R process, after the native kernel is verified.
two_load_fitter <- function(project) {
  ns <- asNamespace("susieRSlidePrior")
  file<-file.path(project,"lib",paste0("two_prior",.Platform$dynlib.ext))
  verified<-file.path(project,"lib/kernel_verified_md5.txt")
  if(file.exists(verified)&&unname(tools::md5sum(file))!=readLines(verified,n=1))stop("Verified experiment kernel changed")
  dll <- dyn.load(file)
  address <- getNativeSymbolInfo("two_prior_ser",dll)$address
  validate <- function(grid, prior) {
    if(is.null(prior)) stop("These experiments require a finite discrete prior")
    if(!is.numeric(grid)||any(!is.finite(grid))||any(abs(grid)>1.5)||
       any(diff(grid)<=0)||!any(grid==0)||length(grid)!=length(prior)||
       any(!is.finite(prior))||any(prior<0)||!any(prior>0)) stop("Invalid experiment grid/prior")
    prior <- prior/max(prior); unname(prior/sum(prior))
  }
  kernel <- function(xx,xh,hh,xy,hy,V,sigma2,grid,prior,forced)
    .Call(address,xx,xh,hh,xy,hy,V,sigma2,grid,prior,forced)
  for(n in c(".slide_validate_prior","slide_prior_ser_native")) {
    unlockBinding(n,ns)
    assign(n,if(n==".slide_validate_prior") validate else kernel,ns)
    lockBinding(n,ns)
  }
  invisible(NULL)
}

two_counts <- function(fit, grid, prior) {
  if(!inherits(fit,"susie_slide")||!isTRUE(fit$converged)||
     !isTRUE(all.equal(as.numeric(fit$delta_grid),as.numeric(grid),tolerance=1e-12))||
     !isTRUE(all.equal(as.numeric(fit$delta_prior),as.numeric(prior),tolerance=1e-10)))
    stop("Unconverged or wrong-prior fit")
  a<-fit$alpha; c<-fit$delta_prior_counts
  if(!is.matrix(a)||!is.numeric(a)||!is.matrix(c)||!is.numeric(c)||
     !identical(dim(c),c(nrow(a),length(grid)))||
     any(!is.finite(c))||any(c<0)||any(!is.finite(a))||any(a<0)||
     any(abs(rowSums(a)-1)>1e-7)) stop("Invalid posterior counts")
  v<-fit$V;if(length(v)==1L)v<-rep(v,nrow(a))
  if(length(v)!=nrow(a)||any(!is.finite(v))||any(v<0))stop("Invalid component variances")
  if(!is.logical(fit$delta_forced)||length(fit$delta_forced)!=ncol(a)||anyNA(fit$delta_forced)||
     length(fit$input_p)!=1L||!is.finite(fit$input_p)||fit$input_p<1||
     fit$input_p>ncol(a)||fit$input_p!=floor(fit$input_p)||
     !identical(dim(fit$alpha_delta),c(nrow(a),ncol(a),length(grid))))
    stop("Invalid forced-SNP, null-column or warm-start posterior metadata")
  c[v==0,]<-0
  free<-!fit$delta_forced & seq_len(ncol(a))<=fit$input_p
  expected<-rowSums(a[,free,drop=FALSE]);expected[v==0]<-0
  if(any(abs(rowSums(c)-expected)>1e-7)||any(c[,prior==0,drop=FALSE]>1e-12))
    stop("Free-SNP posterior mass does not match counts")
  list(counts=colSums(c),active=sum(v>0),free_mass=sum(c))
}

two_initial <- function(wide, thyroid) {
  if(!wide)return(list(grid=seq(-1,1,.125),weights=as.numeric(thyroid)))
  grid<-seq(-1.5,1.5,.125); w<-numeric(length(grid))
  w[grid<=-.5]<-.25/sum(grid<=-.5)
  w[grid>=.5]<-.25/sum(grid>=.5)
  w[abs(grid)<.5]<-.50/sum(abs(grid)<.5)
  list(grid=grid,weights=w)
}

two_qgain <- function(counts, old, new) {
  use<-counts>0
  if(any(old[use]<=0)||any(new[use]<=0))return(-Inf)
  sum(counts[use]*(log(new[use])-log(old[use])))
}

# SQUAREM method 3: theta + 2*a*r + a^2*v, with positive a.
# a=1 gives the two ordinary EM steps exactly. Backtrack toward that point
# until the extrapolate lies on the probability simplex; no clipping of mass.
two_proposal <- function(p,p1,p2,stepmax=4,alpha=NULL) {
  r<-p1-p;v<-p2-2*p1+p
  if(is.null(alpha)) alpha<-if(sum(v*v)>0) sqrt(sum(r*r)/sum(v*v)) else 1
  alpha<-min(stepmax,max(1,alpha))
  repeat {
    q<-p+2*alpha*r+alpha^2*v
    if(all(is.finite(q))&&min(q)>=0&&abs(sum(q)-1)<1e-8)break
    alpha<-1+(alpha-1)/2
    if(alpha-1<1e-8){alpha<-1;q<-p2;break}
  }
  list(weights=q/sum(q),alpha=alpha)
}
