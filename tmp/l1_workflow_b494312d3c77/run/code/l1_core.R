# Sufficient statistics and frozen-variance likelihood export only.
# All fitting is in susie_fit.R, which calls susieRSlidePrior::susie(L=1).
l1_grid <- function() seq(-1,1,length.out=17L)
l1_columns <- function(prefix="log_BF_") sprintf("%s%02d",prefix,1:17)
l1_lse <- function(x) { m <- max(x);m+log(sum(exp(x-m))) }

l1_statistics <- function(X,y,chunk_size=2048L) {
  stopifnot(is.matrix(X),nrow(X)==length(y),ncol(X)>0,all(is.finite(X)),
    all(X%in%0:2),all(is.finite(y)),length(y)>=3)
  y <- y-mean(y);n <- length(y);yy <- sum(y*y)
  if(yy<=0)stop("Zero phenotype variance")
  parts <- list()
  for(first in seq.int(1L,ncol(X),by=chunk_size)) {
    ii <- first:min(first+chunk_size-1L,ncol(X));G <- X[,ii,drop=FALSE];H <- 1*(G==1)
    sx <- colSums(G);sh <- colSums(H)
    parts[[length(parts)+1L]] <- data.frame(snp=colnames(X)[ii],
      xx=colSums(G*G)-sx*sx/n,hh=sh-sh*sh/n,xh=sh-sx*sh/n,
      xy=as.numeric(crossprod(y,G)),hy=as.numeric(crossprod(y,H)),
      n0=colSums(G==0),n1=sh,n2=colSums(G==2))
  }
  d <- do.call(rbind,parts);if(any(d$xx<=0))stop("Constant SNP reached L1 fitting")
  grid <- l1_grid()
  ss <- vapply(grid,function(delta)pmax(0,d$xx+2*delta*d$xh+delta^2*d$hh),numeric(nrow(d)))
  tt <- vapply(grid,function(delta)d$xy+delta*d$hy,numeric(nrow(d)))
  dim(ss) <- dim(tt) <- c(nrow(d),17L);tt[ss==0] <- 0
  rss <- pmax(0,yy-d$xy^2/d$xx)
  t <- abs(d$xy/sqrt(d$xx*rss/(n-2)))
  logp <- log(2)+pt(t,df=n-2,lower.tail=FALSE,log.p=TRUE)
  lead <- order(logp,d$snp,method="radix")[1]
  list(n=n,p=nrow(d),yy=yy,var_y=yy/(n-1),ss=ss,tt=tt,snps=d,
    min_p_additive=exp(logp[lead]),neg_log10_min_p_additive=-logp[lead]/log(10),
    additive_lead_snp=d$snp[lead],fraction_low_genotype_count=mean(pmin(d$n0,d$n1,d$n2)<5))
}

l1_evaluate <- function(s,sigma2,V,moments=FALSE) {
  if(!is.finite(sigma2)||sigma2<=0||!is.finite(V)||V<0)stop("Invalid nuisance variances")
  denom <- sigma2+V*s$ss
  logBF <- .5*((V/denom)*(s$tt^2/sigma2)-log1p(V*s$ss/sigma2))
  log_null <- -.5*(s$n*log(2*pi*sigma2)+s$yy/sigma2)
  total <- l1_lse(logBF)-log(length(logBF))
  ans <- list(loglik=log_null+total,log_null=log_null,logBF=logBF)
  if(moments) {
    joint <- exp(logBF-l1_lse(logBF))
    mu <- V*s$tt/denom;mu2 <- V*sigma2/denom+mu^2
    Eb2 <- sum(joint*mu2)
    Erss <- s$yy-2*sum(joint*mu*s$tt)+sum(joint*mu2*s$ss)
    ans$gradient <- c(.5*(Eb2/V-1),.5*(Erss/sigma2-s$n))
    ans$joint <- joint
  }
  ans
}

l1_placeholder <- function(gene,tissue,status,n=NA_integer_) {
  row <- data.frame(gene=gene,tissue=tissue,status=status,n=n)
  for(prefix in c("log_BF_","log_L_","delta_prob_"))for(col in l1_columns(prefix))row[[col]] <- NA_real_
  row
}
