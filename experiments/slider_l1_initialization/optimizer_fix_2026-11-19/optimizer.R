# Same L=1 likelihood, variance domain and acceptance checks as the original.
# Continue failed numerical optimizations instead of repeating the same fit.
l1_optimizer_revision <- "optimizer_fix_2026-11-19"
l1_fit_variances <- function(s) {
  null_sigma <- s$yy/s$n
  null_loglik <- l1_evaluate(s,null_sigma,0)$loglik
  lower <- log(s$var_y*c(1e-12,1e-6));upper <- log(s$var_y*c(1e4,10))
  lead_v <- max(s$snps$xy^2/s$snps$xx^2)
  ratios <- unique(c(.01,.2,max(.001,min(100,lead_v/s$var_y))))
  starts <- lapply(ratios,function(v)log(c(v*s$var_y,null_sigma)))
  runs <- list();cached_par <- NULL;cached_ev <- NULL
  evaluate <- function(par) {
    if(!identical(par,cached_par)) {
      cached_ev <<- l1_evaluate(s,exp(par[2]),exp(par[1]),moments=TRUE)
      cached_par <<- par
    }
    cached_ev
  }
  objective <- function(par)-evaluate(par)$loglik/s$n
  gradient <- function(par)-evaluate(par)$gradient/s$n
  attempt <- function(par,phase,method="L-BFGS-B") {
    par <- pmax(lower,pmin(upper,par))
    fit <- tryCatch({
      if(method=="nlminb") {
        z <- nlminb(par,objective,gradient,lower=lower,upper=upper,
          control=list(iter.max=2000L,eval.max=4000L,rel.tol=1e-13,x.tol=1e-12))
        z$counts <- z$evaluations;z
      } else optim(par,objective,gradient,method="L-BFGS-B",lower=lower,upper=upper,
        control=if(phase=="initial")list(maxit=500L,factr=1e7,pgtol=1e-8)
          else list(maxit=3000L,factr=10,pgtol=1e-11))
    },error=identity)
    if(inherits(fit,"error")) {
      endpoint <- par;convergence <- 999L;message <- conditionMessage(fit);count <- NA_real_
    } else {
      endpoint <- fit$par;convergence <- fit$convergence
      message <- if(is.null(fit$message))""else fit$message
      count <- as.numeric(fit$counts[1])
    }
    ev <- tryCatch(l1_evaluate(s,exp(endpoint[2]),exp(endpoint[1]),TRUE),error=function(e)NULL)
    runs[[length(runs)+1L]] <<- data.frame(phase=phase,method=method,
      start_ratio=exp(par[1])/s$var_y,V=exp(endpoint[1]),sigma2=exp(endpoint[2]),
      loglik=if(is.null(ev))NA_real_ else ev$loglik,convergence=convergence,
      max_gradient=if(is.null(ev))Inf else max(abs(ev$gradient))/s$n,
      boundary=any(abs(endpoint-lower)<1e-5|abs(endpoint-upper)<1e-5),
      evaluations=count,message=message)
  }
  assess <- function() {
    tab <- do.call(rbind,runs)
    finite <- is.finite(tab$loglik)&is.finite(tab$max_gradient)&is.finite(tab$V)&is.finite(tab$sigma2)
    valid <- which(finite&tab$convergence==0&tab$max_gradient<1e-5&!tab$boundary)
    best <- if(length(valid))valid[which.max(tab$loglik[valid])]else NA_integer_
    value <- if(is.na(best))null_loglik else max(null_loglik,tab$loglik[best])
    # Preserve the original 1e-6 log-likelihood comparison tolerance.
    acceptable <- any(finite)&&max(tab$loglik[finite])<=value+1e-6
    list(tab=tab,best=best,acceptable=acceptable,finite=finite)
  }
  for(par in starts)attempt(par,"initial")
  state <- assess()
  if(!state$acceptable) {
    # Tighten function/gradient tolerances and restart from EVERY finite endpoint.
    points <- lapply(which(state$finite),function(i)log(c(state$tab$V[i],state$tab$sigma2[i])))
    for(par in c(points,starts))attempt(par,"refine")
    state <- assess()
  }
  if(!state$acceptable) {
    # Independent bounded optimizer, followed by gradient-based polishing.
    chosen <- head(order(state$tab$loglik,decreasing=TRUE,na.last=NA),3L)
    points <- lapply(chosen,function(i)log(c(state$tab$V[i],state$tab$sigma2[i])))
    for(par in c(points,starts))attempt(par,"fallback","nlminb")
    state <- assess()
    chosen <- head(order(state$tab$loglik,decreasing=TRUE,na.last=NA),3L)
    for(i in chosen)attempt(log(c(state$tab$V[i],state$tab$sigma2[i])),"polish")
    state <- assess()
  }
  tab <- state$tab;best <- state$best
  if(!state$acceptable) {
    stop(structure(list(message="Nuisance optimization still unvalidated after strict refinement and independent fallback",
      call=NULL,runs=tab,statistics=s,optimizer_revision=l1_optimizer_revision),
      class=c("l1_optimizer_failure","error","condition")))
  }
  if(is.na(best)||tab$loglik[best]<=null_loglik+1e-8)
    return(list(V=0,sigma2=null_sigma,loglik=null_loglik,null_loglik=null_loglik,
      status="null_variance",max_gradient=0,runs=tab))
  list(V=tab$V[best],sigma2=tab$sigma2[best],loglik=tab$loglik[best],null_loglik=null_loglik,
    status="interior_ML",max_gradient=tab$max_gradient[best],runs=tab)
}

l1_scan_original <- l1_scan
l1_scan <- function(X,y) {
  fit <- l1_scan_original(X,y)
  fit$row$optimizer_revision <- l1_optimizer_revision
  fit$row$optimizer_rescued <- any(fit$nuisance_runs$phase!="initial")
  fit
}
