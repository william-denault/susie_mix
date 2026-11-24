# Standalone L=1 prior fitter with ashr-style regularization at delta=0.
# Source this file, then call fit_l1_prior(results, delta0_weight=10).
# Generated from experiments/slider_l1_initialization/src/{mixsqp_solver,fit_mixsqp}.R.

# Check all grid points, including those with zero fitted weight.
# delta0_weight is a Dirichlet parameter: 1 = ML; 10 = nine pseudo-counts.
# Maximize sum_i log(sum_k L[i,k]*w[k]) + (delta0_weight-1)*log(w[delta0_index]).
l1_mixsqp_fit <- function(logL, delta0_index=NULL, delta0_weight=1) {
    if(!is.numeric(delta0_weight)||length(delta0_weight)!=1L||
       !is.finite(delta0_weight)||delta0_weight<1)
      stop("delta0_weight must be a finite number >= 1 (1 disables regularization)")
    if(!is.matrix(logL)||!is.numeric(logL)||nrow(logL)<1L||ncol(logL)<2L||
       anyNA(logL)||any(!is.finite(apply(logL,1,max))))
      stop("logL must be a numeric matrix with at least one row, two columns, and a finite maximum in every row")
    L <- exp(sweep(logL, 1, apply(logL, 1, max), "-"))
    row_weights <- rep(1,nrow(L))
    if(delta0_weight>1) {
      if(!is.numeric(delta0_index)||length(delta0_index)!=1L||
         !is.finite(delta0_index)||delta0_index!=as.integer(delta0_index)||
         delta0_index<1L||delta0_index>ncol(L))
        stop("delta0_index must identify the delta = 0 column of logL")
      # A weighted one-hot likelihood row contributes exactly rho*log(w_delta0).
      # Use the scaled likelihood matrix directly so these zeros remain exact.
      pseudo <- rep(0,ncol(L));pseudo[delta0_index] <- 1
      L <- rbind(L,pseudo)
      row_weights <- c(row_weights,delta0_weight-1)
    }
    normalized_row_weights <- row_weights/sum(row_weights)
    uniform <- rep(1/ncol(L), ncol(L))
    start <- uniform
    attempts <- list()
    for (attempt in 1:3) {
      control <- list(tol.svd = 0, eps = 0, verbose = FALSE)
      if (attempt > 1) control <- c(control, list(
        convtol.sqp = 1e-12, convtol.activeset = 1e-14,
        zero.threshold.solution = 0, zero.threshold.searchdir = 1e-14,
        maxiter.sqp = 5000L, maxiter.activeset = 200L, numiter.em = 25L))
      if (attempt == 3) start <- uniform
      fit <- tryCatch(mixsqp::mixsqp(L, w = row_weights, x0 = start,
                                     control = control), error = identity)
      gap <- complementarity <- Inf
      accepted <- FALSE
      status <- if (inherits(fit, "error")) conditionMessage(fit) else fit$status
      if (!inherits(fit, "error")) {
        w <- fit$x
        valid <- length(w) == ncol(L) && all(is.finite(w)) &&
          all(w >= 0) && abs(sum(w) - 1) < 1e-8
        if (valid) {
          q <- drop(L %*% w)
          if (all(is.finite(q)) && all(q > 0)) {
            # The full-grid KKT check must use the SAME penalized objective.
            g <- colSums((L / q) * normalized_row_weights)
            lambda <- sum(w * g)
            gap <- max(0, g - lambda)
            complementarity <- max(abs(w * (g - lambda)))
            accepted <- isTRUE(grepl("^converged", status)) &&
              gap < 1e-5 && complementarity < 1e-5
          }
          start <- (w + 1e-6)/sum(w + 1e-6) # Starting point only.
        }
      }
      attempts[[attempt]] <- list(fit = fit, gap = gap,
        complementarity = complementarity, accepted = accepted)
      if (accepted) break
    }
    list(fit = fit, accepted = accepted, status = status,
         gap = gap, complementarity = complementarity, attempts = attempts,
         delta0_index = delta0_index, delta0_weight = delta0_weight,
         delta0_pseudocount = delta0_weight-1)
  }


# Source this file in RStudio after the report exists. Nothing runs on source.
# Example, after the full scan:
# results <- '/project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19/reports/full/likelihoods'
# fit <- fit_l1_prior(results, p_cutoff=NULL, delta0_weight=10)
# fit <- fit_l1_prior(results, p_cutoff=1e-5, include_null=TRUE, delta0_weight=10)
# delta0_weight=1 recovers ML; 2 adds one pseudo-count; 10 adds nine (ashr default).
# This favors an atom at delta=0, without imposing symmetry or unimodality.
# With include_null=TRUE, the penalty targets the JOINT delta=0 effect weight,
# not the explicit no-effect null or just the conditional-on-effect weight.
# Thus it can also affect the total fitted effect probability.
fit_l1_prior <- function(results,p_cutoff=NULL,include_null=FALSE,outdir=NULL,delta0_weight=10) {
  if(!requireNamespace("mixsqp",quietly=TRUE)||!requireNamespace("ggplot2",quietly=TRUE))
    stop("This separate analysis requires mixsqp and ggplot2 in your R library")
  if(length(include_null)!=1L||is.na(include_null)||!is.logical(include_null))stop("include_null must be TRUE/FALSE")
  if(!is.numeric(delta0_weight)||length(delta0_weight)!=1L||
     !is.finite(delta0_weight)||delta0_weight<1)
    stop("delta0_weight must be a finite number >= 1 (1 disables regularization)")
  results <- normalizePath(results,winslash="/",mustWork=TRUE)
  helper <- new.env(parent=globalenv());source(file.path(results,"likelihood_helpers.R"),local=helper)
  index <- read.csv(file.path(results,"tissue_index.csv"),stringsAsFactors=FALSE)
  tag <- if(is.null(p_cutoff))"unfiltered"else paste0("p_lt_",format(p_cutoff,scientific=TRUE))
  penalty_tag <- if(delta0_weight==1)""else paste0("_delta0_weight_",as.character(delta0_weight))
  if(is.null(outdir))outdir <- file.path(dirname(dirname(dirname(results))),"analysis",
    paste0(paste(basename(dirname(results)),tag,if(include_null)"with_null"else"L1",sep="_"),penalty_tag))
  weights <- diagnostics <- fits <- list()
  for(i in seq_len(nrow(index))) {
    x <- helper$read_l1_likelihoods(results,index$tissue[i],p_cutoff)
    n <- nrow(x$log_BF)
    cat(index$tissue[i],":",n,"genes\n")
    if(length(x$delta_grid)!=ncol(x$log_BF))stop("delta_grid/log_BF column mismatch")
    zero <- which(abs(x$delta_grid)<1e-12)
    if(delta0_weight>1 && length(zero)!=1L)stop("Regularization requires exactly one delta = 0 grid point")
    delta0_index <- if(length(zero)==1L)zero+as.integer(include_null)else NULL
    logL <- if(include_null)cbind(null=0,x$log_BF)else x$log_BF
    informative <- n>0 && any(apply(x$log_BF,1,function(z)max(z)-min(z))>1e-10)
    answer <- if(n>0 && (informative || delta0_weight>1))
      l1_mixsqp_fit(logL,delta0_index,delta0_weight)else list(accepted=FALSE,
        status=if(n)"all rows flat over delta"else"no genes after filtering",
        gap=NA_real_,complementarity=NA_real_,fit=NULL)
    null_weight <- if(include_null)NA_real_ else 0
    w <- rep(NA_real_,length(x$delta_grid));defined <- FALSE
    if(answer$accepted) {
      if(include_null) {
        null_weight <- answer$fit$x[1];non_null <- sum(answer$fit$x[-1])
        if(non_null>1e-6) {w <- answer$fit$x[-1]/non_null;defined <- TRUE}
      }else {w <- answer$fit$x;defined <- TRUE}
    }
    weights[[i]] <- data.frame(tissue=x$tissue,delta=x$delta_grid,weight=w,n_genes=n,
      null_weight=null_weight,accepted=answer$accepted,conditional_prior_defined=defined,
      delta0_weight=delta0_weight,delta0_pseudocount=delta0_weight-1,informative_over_delta=informative)
    diagnostics[[i]] <- data.frame(tissue=x$tissue,n_genes=n,
      n_null_variance=sum(x$row_metadata$V==0),accepted=answer$accepted,
      full_grid_gap=answer$gap,complementarity=answer$complementarity,
      null_weight=null_weight,conditional_prior_defined=defined,status=answer$status,
      delta0_weight=delta0_weight,delta0_pseudocount=delta0_weight-1,informative_over_delta=informative)
    fits[[i]] <- list(tissue=x$tissue,row_ids=x$row_metadata$row_id,result=answer)
  }
  w <- do.call(rbind,weights);d <- do.call(rbind,diagnostics)
  labels <- setNames(paste0(d$tissue,"\nn=",d$n_genes),d$tissue)
  p <- ggplot2::ggplot(w,ggplot2::aes(delta,weight))+
    ggplot2::geom_vline(xintercept=seq(-1,1,length.out=17),linetype="dashed",colour="grey75",linewidth=.3)+
    ggplot2::geom_col(width=.105,fill="#0072B2",na.rm=TRUE)+
    ggplot2::facet_wrap(~tissue,ncol=4,labeller=ggplot2::as_labeller(labels))+
    ggplot2::scale_x_continuous(breaks=seq(-1,1,.5))+
    ggplot2::scale_y_continuous(labels=function(x)paste0(round(100*x),"%"))+
    ggplot2::coord_cartesian(ylim=c(0,1))+
    ggplot2::labs(title="L=1 gene-level slider prior",subtitle=paste(tag,
      if(include_null)"conditional on an effect; explicit null fitted"else"single-effect model",
      paste0("; delta=0 pseudo-count = ",delta0_weight-1)),
      x="Delta",y="Estimated mixture weight",caption="Each row averages all QC-passing SNP likelihoods. No lead-SNP selection.")+
    ggplot2::theme_bw()+ggplot2::theme(panel.grid.minor=ggplot2::element_blank(),panel.grid.major.x=ggplot2::element_blank())
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  write.csv(w,file.path(outdir,"mixsqp_weights.csv"),row.names=FALSE)
  write.csv(d,file.path(outdir,"mixsqp_diagnostics.csv"),row.names=FALSE)
  saveRDS(list(fits=fits,p_cutoff=p_cutoff,include_null=include_null,
    delta0_weight=delta0_weight,delta0_pseudocount=delta0_weight-1,
    penalty_target="joint delta=0 effect weight",source=results,session=sessionInfo()),file.path(outdir,"mixsqp_fits.rds"))
  for(ext in c("pdf","png"))ggplot2::ggsave(file.path(outdir,paste0("mixsqp_by_tissue.",ext)),p,
    width=14,height=max(4.5,2.2*ceiling(nrow(d)/4)+1.5),dpi=160,limitsize=FALSE)
  print(p)
  if(any(!d$accepted|!d$conditional_prior_defined))warning("Some priors unavailable; inspect mixsqp_diagnostics.csv")
  if(delta0_weight>1 && any(d$n_genes>0 & !d$informative_over_delta))
    warning("Some tissues have no likelihood information over delta; their delta prior is determined by regularization (see informative_over_delta)")
  message("Saved to: ",outdir)
  invisible(list(weights=w,diagnostics=d,plot=p,outdir=outdir))
}
