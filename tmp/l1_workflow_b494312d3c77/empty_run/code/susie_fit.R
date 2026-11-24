# Fitting is performed ONLY by the deployed SuSiE slider algorithm.
# No external optimizer or gradient acceptance gate is used.
l1_scan <- function(X,y,model_init=NULL) {
  s <- l1_statistics(X,y)
  args <- list(X=X,y=y,L=1L,standardize=FALSE,intercept=TRUE,
    min_obs=0L,delta_grid=l1_grid(),delta_prior=rep(1/17,17),
    prior_weights=rep(1/ncol(X),ncol(X)),null_weight=0,
    estimate_residual_variance=TRUE,estimate_prior_variance=TRUE,
    estimate_prior_method="EM",max_iter=5000L,tol=1e-5,coverage=NULL,verbose=FALSE)
  if(!is.null(model_init)) {model_init$call <- NULL;args$model_init <- model_init}
  fit <- do.call(susieRSlidePrior::susie,args);fit$call <- NULL
  if(!isTRUE(fit$converged))stop(structure(list(message="SuSiE slider L=1 has not converged; fit saved for warm retry",
    call=NULL,fit=fit),class=c("l1_susie_failure","error","condition")))
  V <- as.numeric(fit$V);sigma2 <- as.numeric(fit$sigma2)
  if(length(V)!=1L||length(sigma2)!=1L||!is.finite(V)||V<0||!is.finite(sigma2)||sigma2<=0||
     !length(fit$elbo)||any(!is.finite(fit$elbo))||length(fit$niter)!=1L||fit$niter<1L||
     nrow(fit$alpha)!=1L||ncol(fit$alpha)!=ncol(X)||any(fit$delta_forced)||
     max(abs(fit$delta_grid-l1_grid()))>1e-12||max(abs(fit$delta_prior-1/17))>1e-12)
    stop("Unexpected L=1 slider fit structure")
  # Freeze the fitted variances and integrate beta, averaging over ALL SNPs.
  ev <- l1_evaluate(s,sigma2,V)
  log_BF <- apply(ev$logBF,2,l1_lse)-log(s$p)
  post_delta <- exp(log_BF-l1_lse(log_BF))
  null_sigma <- s$yy/s$n;null_loglik <- l1_evaluate(s,null_sigma,0)$loglik
  row <- data.frame(n=s$n,n_snps=s$p,min_p_additive=s$min_p_additive,
    neg_log10_min_p_additive=s$neg_log10_min_p_additive,additive_lead_snp=s$additive_lead_snp,
    fraction_low_genotype_count=s$fraction_low_genotype_count,var_y=s$var_y,
    sigma2=sigma2,V=V,variance_status=if(V==0)"null_variance"else"susie_converged",
    nuisance_loglik=ev$loglik,optimized_null_loglik=null_loglik,nuisance_gain=ev$loglik-null_loglik,
    nuisance_max_gradient=NA_real_,log_null=ev$log_null,lBF_uniform=l1_lse(log_BF)-log(17),
    posterior_mean_slider=sum(l1_grid()*post_delta),fit_method="susie_slider_L1_EM",
    fit_converged=TRUE,fit_niter=fit$niter,fit_elbo=tail(fit$elbo,1),
    fit_elbo_change=if(length(fit$elbo)>1)tail(diff(fit$elbo),1)else NA_real_,
    fit_warm_retry=!is.null(model_init))
  for(k in 1:17) {
    row[[l1_columns("log_BF_")[k]]] <- log_BF[k]
    row[[l1_columns("log_L_")[k]]] <- log_BF[k]+ev$log_null
    row[[l1_columns("delta_prob_")[k]]] <- post_delta[k]
  }
  list(row=row,nuisance_runs=NULL,fit_diagnostics=list(method="susie_slider_L1_EM",
    converged=fit$converged,niter=fit$niter,elbo=fit$elbo,V=V,sigma2=sigma2,
    package_version=as.character(getNamespaceVersion("susieRSlidePrior")),
    min_obs=0L,tol=1e-5,estimate_prior_method="EM"))
}
