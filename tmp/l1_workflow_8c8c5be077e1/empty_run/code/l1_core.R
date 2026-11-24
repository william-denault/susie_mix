# Exact single-effect regression (SuSiE L=1), averaged over SNP and delta.
# Variances are estimated once under uniform SNP/delta priors, then frozen.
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

l1_fit_variances <- function(s) {
  # The explicit V=0 boundary is included, rather than approximated by tiny V.
  null_sigma <- s$yy/s$n
  null_loglik <- l1_evaluate(s,null_sigma,0)$loglik
  lower <- log(s$var_y*c(1e-12,1e-6));upper <- log(s$var_y*c(1e4,10))
  lead_v <- max(s$snps$xy^2/s$snps$xx^2)
  starts <- unique(c(.01,.2,max(.001,min(100,lead_v/s$var_y))))
  candidates <- vector("list",length(starts));cached_par <- NULL;cached_ev <- NULL
  eval <- function(par) {
    if(!identical(par,cached_par)) {
      cached_ev <<- l1_evaluate(s,exp(par[2]),exp(par[1]),moments=TRUE)
      cached_par <<- par
    }
    cached_ev
  }
  for(i in seq_along(starts)) {
    fit <- optim(log(c(starts[i]*s$var_y,null_sigma)),
      fn=function(par)-eval(par)$loglik/s$n,
      gr=function(par)-eval(par)$gradient/s$n,
      method="L-BFGS-B",lower=lower,upper=upper,
      control=list(maxit=500L,factr=1e7,pgtol=1e-8))
    ev <- eval(fit$par)
    candidates[[i]] <- data.frame(start_ratio=starts[i],V=exp(fit$par[1]),sigma2=exp(fit$par[2]),
      loglik=ev$loglik,convergence=fit$convergence,max_gradient=max(abs(ev$gradient))/s$n,
      boundary=any(abs(fit$par-lower)<1e-5|abs(fit$par-upper)<1e-5),
      evaluations=unname(fit$counts["function"]))
  }
  runs <- do.call(rbind,candidates)
  if(any(!is.finite(as.matrix(runs[c("V","sigma2","loglik","max_gradient")]))))stop("Non-finite nuisance fit")
  valid <- which(runs$convergence==0 & runs$max_gradient<1e-5 & !runs$boundary)
  # If a nonconverged/boundary solution is clearly better, do not label the fit successful.
  best_valid <- if(length(valid))max(runs$loglik[valid])else -Inf
  if(max(runs$loglik)>max(null_loglik,best_valid)+1e-6)
    stop("Nuisance optimizer did not validate its best solution; inspect/retry this gene")
  best <- if(length(valid))valid[which.max(runs$loglik[valid])]else NA_integer_
  if(is.na(best)||runs$loglik[best]<=null_loglik+1e-8) {
    return(list(V=0,sigma2=null_sigma,loglik=null_loglik,null_loglik=null_loglik,
      status="null_variance",max_gradient=0,runs=runs))
  }
  list(V=runs$V[best],sigma2=runs$sigma2[best],loglik=runs$loglik[best],
    null_loglik=null_loglik,status="interior_ML",max_gradient=runs$max_gradient[best],runs=runs)
}

l1_scan <- function(X,y) {
  s <- l1_statistics(X,y);fit <- l1_fit_variances(s)
  ev <- l1_evaluate(s,fit$sigma2,fit$V,moments=fit$V>0)
  # Uniform causal-SNP prior; average likelihoods, never posterior-weight them.
  log_BF <- apply(ev$logBF,2,l1_lse)-log(s$p)
  post_delta <- exp(log_BF-l1_lse(log_BF))
  if(abs(l1_lse(log_BF)-log(17)+ev$log_null-fit$loglik)>1e-7)
    stop("SNP-marginalized likelihood and nuisance fit disagree")
  row <- data.frame(n=s$n,n_snps=s$p,min_p_additive=s$min_p_additive,
    neg_log10_min_p_additive=s$neg_log10_min_p_additive,additive_lead_snp=s$additive_lead_snp,
    fraction_low_genotype_count=s$fraction_low_genotype_count,var_y=s$var_y,
    sigma2=fit$sigma2,V=fit$V,variance_status=fit$status,nuisance_loglik=fit$loglik,
    optimized_null_loglik=fit$null_loglik,nuisance_gain=fit$loglik-fit$null_loglik,
    nuisance_max_gradient=fit$max_gradient,log_null=ev$log_null,
    lBF_uniform=l1_lse(log_BF)-log(17),posterior_mean_slider=sum(l1_grid()*post_delta))
  for(k in 1:17) {
    row[[l1_columns("log_BF_")[k]]] <- log_BF[k]
    row[[l1_columns("log_L_")[k]]] <- log_BF[k]+ev$log_null
    row[[l1_columns("delta_prob_")[k]]] <- post_delta[k]
  }
  list(row=row,nuisance_runs=fit$runs)
}

l1_placeholder <- function(gene,tissue,status,n=NA_integer_) {
  row <- data.frame(gene=gene,tissue=tissue,status=status,n=n)
  for(prefix in c("log_BF_","log_L_","delta_prob_"))for(col in l1_columns(prefix))row[[col]] <- NA_real_
  row
}
