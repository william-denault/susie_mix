# Fixed-prior experiment. File chunks are for checkpointing only: no online updates.
psf_mix <- function(logL,unimodal=FALSE) {
  B<-psim_basis(unimodal);rowmax<-apply(logL,1,max)
  likelihood<-exp(logL-rowmax);L<-likelihood%*%B;m<-ncol(L)
  a<-rep(1/m,m);active<-if(unimodal)c(1L,m)else seq_len(m)
  if(unimodal){a[]<-0;a[active]<-.5}
  ctrl<-mixsqp::mixsqp_control_default();ctrl$verbose<-FALSE
  ctrl$convtol.sqp<-1e-12;ctrl$convtol.activeset<-1e-12
  ctrl$zero.threshold.solution<-1e-12;ctrl$tol.svd<-0;ctrl$maxiter.sqp<-2000L
  for(iter in seq_len(2*m)) {
    f<-mixsqp::mixsqp(L[,active,drop=FALSE],x0=a[active],control=ctrl)
    if(!grepl("^converged",f$status))stop("Mixture fit did not converge: ",f$status)
    a[]<-0;a[active]<-f$x/sum(f$x)
    q<-drop(L%*%a);grad<-colMeans(L/q);lambda<-sum(a*grad)
    gap<-max(c(grad-lambda,abs(a*(grad-lambda))))
    if(gap<1e-6)break
    add<-which.max(grad)
    if(add%in%active) {
      # One stricter warm restart can resolve the objective-based stopping
      # criterion before the independent gradient check is satisfied.
      ctrl$convtol.sqp<-1e-14;ctrl$numiter.em<-0L
    } else {
      active<-sort(unique(c(which(a>0),add)));a[add]<-1e-4;a<-a/sum(a)
    }
  }
  if(gap>=1e-6)stop("Mixture KKT check failed: ",gap)
  p<-drop(B%*%a)
  if(unimodal&&(any(diff(p[1:9])< -1e-10)||any(diff(p[9:17])>1e-10)))stop("Zero-mode constraint failed.")
  list(prior=p,kkt_gap=gap,loglik=sum(log(drop(likelihood%*%p)))+sum(rowmax))
}
psf_additive_logp <- function(st) {
  p<-length(st$xy)/2L;ii<-seq_len(p);xx<-diag(st$gram)[ii]
  rss<-pmax(0,st$yy-st$xy[ii]^2/xx)
  tstat<-abs(st$xy[ii])/sqrt(xx*rss/(st$n-2))
  min(log(2)+pt(tstat,df=st$n-2,lower.tail=FALSE,log.p=TRUE))
}
psf_loglik <- function(st, partial_xy, sigma2, V) {
  p<-length(st$xy)/2L;ii<-seq_len(p);grid<-psim_grid()
  xx<-diag(st$gram)[ii];hh<-diag(st$gram)[p+ii]
  xh<-st$gram[cbind(ii,p+ii)]
  ss<-outer(xx,rep(1,17))+outer(2*xh,grid)+outer(hh,grid^2)
  tt<-outer(partial_xy[ii],rep(1,17))+outer(partial_xy[p+ii],grid)
  den<-sigma2+V*ss
  bf<-.5*(V*tt^2/(sigma2*den)-log1p(V*ss/sigma2))
  apply(bf,2,psim_lse)-log(p)
}
psf_worker_l1 <- function(i) {
  cfg<-PSIM_CFG;g<-psim_gene(i,cfg);st<-g$fast_stats
  tm<-system.time(f<-psim_fit(g,rep(1/17,17),1L,cfg,cfg$l1_tol))["elapsed"]
  lp<-psf_additive_logp(st)
  list(gene=i,logL=psf_loglik(st,st$xy,f$sigma2,f$V),truth=g$truth,
    design=transform(g$design,min_additive_p=exp(lp),log_min_additive_p=lp),
    diagnostics=data.frame(gene=i,seconds=unname(tm),V=f$V,sigma2=f$sigma2,niter=f$niter,
      over_initial_budget=attr(f,"retried"),warning_count=length(attr(f,"warnings"))))
}
psf_worker_frozen <- function(i) {
  cfg<-PSIM_CFG;g<-psim_gene(i,cfg);st<-g$fast_stats
  case_ids<-colnames(PSF_ELIGIBLE)[PSF_ELIGIBLE[i,]]
  ans<-lapply(case_ids,function(id) {
    case<-PSF_CASES[[id]]
    tm<-system.time(f<-psim_fit(g,case$prior,cfg$fit_L,cfg,cfg$inner_tol))["elapsed"]
    active<-which(f$V>0)
    co<-rbind(t(f$alpha*f$mu),t(f$alpha*f$mu_delta))
    other<-matrix(rowSums(co),nrow(co),ncol(co))-co
    partial<-matrix(st$xy,length(st$xy),ncol(co))-st$gram%*%other
    ll<-if(length(active))t(vapply(active,function(l)psf_loglik(st,partial[,l],f$sigma2,f$V[l]),numeric(17)))else matrix(numeric(),0,17)
    list(logL=ll,row_metadata=data.frame(gene=rep(i,length(active)),component=active),
      diagnostics=data.frame(gene=i,case=id,filter=case$filter,start=case$start,
        niter=f$niter,active=length(active),sigma2=f$sigma2,seconds=unname(tm),
        over_initial_budget=attr(f,"retried"),warning_count=length(attr(f,"warnings"))))
  })
  names(ans)<-case_ids;list(gene=i,cases=ans)
}
psf_selection <- function(design,causal,cfg) {
  keys<-c("All","p_lt_1e-02","p_lt_1e-04","p_lt_1e-06")
  if(!identical(as.numeric(cfg$p_cutoffs),c(1e-2,1e-4,1e-6)))stop("Update filter labels for changed thresholds.")
  masks<-c(list(All=rep(TRUE,nrow(design))),setNames(lapply(cfg$p_cutoffs,function(cut)design$log_min_additive_p<log(cut)),keys[-1]))
  selected_truth<-cohorts<-list()
  for(k in names(masks)) {
    use<-masks[[k]];ids<-design$gene[use];cs<-causal[causal$gene%in%ids,,drop=FALSE]
    selected_truth[[k]]<-if(nrow(cs))tabulate(cs$delta_index,17)/nrow(cs)else rep(NA_real_,17)
    cohorts[[k]]<-data.frame(filter=k,n_genes=sum(use),n_null=sum(design$is_null[use]),
      null_fraction=mean(design$is_null[use]),n_signal=sum(!design$is_null[use]),
      signal_retention=sum(!design$is_null[use])/sum(!design$is_null),n_causal_effects=nrow(cs),
      mean_causal_per_signal=if(any(!design$is_null[use]))mean(design$n_causal[use&!design$is_null])else NA_real_,
      true_negative_endpoint_count=sum(cs$delta_index==1),true_positive_endpoint_count=sum(cs$delta_index==17))
  }
  list(masks=masks,selected_truth=selected_truth,cohorts=do.call(rbind,cohorts))
}
psf_metrics <- function(priors,truth,realized,selected) {
  do.call(rbind,lapply(priors,function(x) {
    p<-x$prior
    data.frame(filter=x$filter,stage=x$stage,method=x$method,start=x$start,
      tv_generating=sum(abs(p-truth))/2,tv_realized_all=sum(abs(p-realized))/2,
      tv_selected_realized=sum(abs(p-selected[[x$filter]]))/2,
      rmse=sqrt(mean((p-truth)^2)),p_zero=p[9],p_minus1=p[1],p_plus1=p[17],
      plateau_mass=sum(p[8:11]),tail_mass=sum(p[abs(psim_grid())>.3]),
      zero_entries=sum(p<1e-6),kkt_gap=x$kkt_gap,row.names=NULL)
  }))
}
psf_run <- function(cfg,stage="all") {
  stopifnot(stage%in%c("all","l1"),cfg$filter_direction=="keep_below")
  if(nzchar(cfg$extra_library)) .libPaths(c(cfg$extra_library,.libPaths()))
  for(p in c("susieRSlidePrior","mixsqp","ggplot2","Rcpp"))if(!requireNamespace(p,quietly=TRUE))stop("Install ",p)
  out<-cfg$output_dir;dir.create(file.path(out,"checkpoints"),recursive=TRUE,showWarnings=FALSE)
  out<-normalizePath(out,winslash="/")
  scientific<-cfg[setdiff(names(cfg),c("workers","resume","output_dir","display_plots","extra_library"))]
  manifest<-list(config=scientific,versions=sapply(c("susieRSlidePrior","mixsqp","Rcpp"),function(p)as.character(packageVersion(p))),code_version=1L)
  mf<-file.path(out,"manifest.rds")
  if(file.exists(mf)) {if(!identical(readRDS(mf),manifest))stop("Output belongs to a different scientific configuration.")}
  else psim_save(manifest,mf)
  Sys.setenv(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
  cl<-if(cfg$workers>1)parallel::makePSOCKcluster(cfg$workers,outfile=file.path(out,"workers.log"),rscript_args="--vanilla",master="127.0.0.1",setup_timeout=30)else NULL
  if(!is.null(cl))on.exit(parallel::stopCluster(cl))
  env<-environment(psf_run)
  if(!is.null(cl)) {
    parallel::clusterExport(cl,ls(env,pattern="^(psim_|psf_)"),envir=env)
    parallel::clusterCall(cl,function(paths,cfg){.libPaths(paths);PSIM_CFG<<-cfg;NULL},.libPaths(),cfg)
    for(w in seq_along(cl))parallel::clusterCall(cl[w],function(cfg){Rcpp::sourceCpp(cfg$fast_cpp,cacheDir=cfg$fast_cache,env=.GlobalEnv);NULL},cfg)
  }else assign("PSIM_CFG",cfg,envir=env)
  apply_genes<-function(ids,fun)if(is.null(cl))lapply(ids,fun)else parallel::parLapplyLB(cl,ids,fun)
  set.seed(cfg$chunk_seed)
  ids<-sample.int(cfg$n_genes);chunks<-split(ids,ceiling(seq_along(ids)/cfg$chunk_size))
  psim_save(chunks,file.path(out,"chunks.rds"))
  started<-proc.time()["elapsed"]
  l1<-vector("list",length(chunks))
  for(b in seq_along(chunks)) {
    path<-file.path(out,"checkpoints",sprintf("l1_%03d.rds",b))
    l1[[b]]<-if(cfg$resume&&file.exists(path))readRDS(path)else {
      z<-apply_genes(chunks[[b]],psf_worker_l1);psim_save(z,path);z
    }
    message("L1 chunk ",b,"/",length(chunks),"; elapsed ",round(proc.time()["elapsed"]-started)," s")
  }
  l1<-unlist(l1,recursive=FALSE)
  design<-do.call(rbind,lapply(l1,`[[`,"design"));causal<-do.call(rbind,lapply(l1,`[[`,"truth"))
  logL<-do.call(rbind,lapply(l1,`[[`,"logL"));diag_l1<-do.call(rbind,lapply(l1,`[[`,"diagnostics"))
  truth<-psim_true(cfg);realized<-tabulate(causal$delta_index,17)/nrow(causal)
  sel<-psf_selection(design,causal,cfg)
  if(any(vapply(sel$masks,sum,0)==0))stop("A threshold retains no genes.")
  priors<-cases<-list()
  for(filter in names(sel$masks))for(method in c("NPMLE","Unimodal0")) {
    message("L1 prior: ",filter," / ",method)
    fitted<-psf_mix(logL[sel$masks[[filter]],,drop=FALSE],method=="Unimodal0")
    id<-paste(filter,method,sep="__")
    priors[[paste0(id,"__L1")]]<-list(filter=filter,stage="L1",method=method,start=method,
      prior=fitted$prior,kkt_gap=fitted$kkt_gap)
    cases[[id]]<-list(filter=filter,start=method,prior=psim_floor(fitted$prior,cfg$start_floor))
  }
  eligible<-matrix(FALSE,cfg$n_genes,length(cases),dimnames=list(NULL,names(cases)))
  for(id in names(cases))eligible[design$gene[sel$masks[[cases[[id]]$filter]]],id]<-TRUE
  result<-list(config=cfg,truth=truth,realized=realized,selection=sel,design=design,causal=causal,
    priors=priors,cases=cases,diagnostics_l1=diag_l1,complete=FALSE)
  write.csv(design,file.path(out,"gene_design_and_additive_p.csv"),row.names=FALSE)
  write.csv(causal,file.path(out,"causal_effects.csv"),row.names=FALSE)
  write.csv(sel$cohorts,file.path(out,"cohorts.csv"),row.names=FALSE)
  write.csv(diag_l1,file.path(out,"l1_diagnostics.csv"),row.names=FALSE)
  psim_save(list(gene=design$gene,logL=logL),file.path(out,"l1_likelihoods.rds"))
  result$metrics<-psf_metrics(priors,truth,realized,sel$selected_truth)
  write.csv(result$metrics,file.path(out,"l1_metrics.csv"),row.names=FALSE)
  psim_save(result,file.path(out,"l1_result.rds"))
  print(sel$cohorts,row.names=FALSE)
  if(stage=="l1")return(invisible(result))
  if(!is.null(cl))parallel::clusterCall(cl,function(cases,eligible){PSF_CASES<<-cases;PSF_ELIGIBLE<<-eligible;NULL},cases,eligible)
  else {assign("PSF_CASES",cases,envir=env);assign("PSF_ELIGIBLE",eligible,envir=env)}
  frozen<-metadata<-diags<-setNames(vector("list",length(cases)),names(cases))
  for(b in seq_along(chunks)) {
    path<-file.path(out,"checkpoints",sprintf("fixed_multi_%03d.rds",b))
    if(cfg$resume&&file.exists(path)) {
      saved<-readRDS(path)
      if(!identical(saved$cases,cases))stop("Fixed-prior checkpoint starts differ.")
      z<-saved$results
    }else {
      z<-apply_genes(chunks[[b]],psf_worker_frozen)
      psim_save(list(cases=cases,results=z),path)
    }
    for(id in names(cases)) {
      zz<-Filter(Negate(is.null),lapply(z,function(x)x$cases[[id]]))
      if(length(zz)) {
        frozen[[id]][[b]]<-do.call(rbind,lapply(zz,`[[`,"logL"))
        metadata[[id]][[b]]<-do.call(rbind,lapply(zz,`[[`,"row_metadata"))
        diags[[id]][[b]]<-do.call(rbind,lapply(zz,`[[`,"diagnostics"))
      }
    }
    message("Fixed-prior L4 chunk ",b,"/",length(chunks),"; elapsed ",round(proc.time()["elapsed"]-started)," s; no online prior update")
    psim_save(list(completed_chunks=b,n_chunks=length(chunks),cases=cases),file.path(out,"progress.rds"))
  }
  for(id in names(cases)) {
    frozen[[id]]<-do.call(rbind,frozen[[id]]);metadata[[id]]<-do.call(rbind,metadata[[id]])
    diags[[id]]<-do.call(rbind,diags[[id]])
    if(nrow(diags[[id]])!=sum(eligible[,id]))stop("Fixed-fit cohort size mismatch.")
    for(method in c("NPMLE","Unimodal0")) {
      message("Frozen prior: ",id," / ",method)
      fitted<-psf_mix(frozen[[id]],method=="Unimodal0")
      priors[[paste(id,"Frozen",method,sep="__")]]<-list(filter=cases[[id]]$filter,stage="Frozen",method=method,
        start=cases[[id]]$start,prior=fitted$prior,kkt_gap=fitted$kkt_gap)
    }
  }
  result$priors<-priors;result$diagnostics_multi<-do.call(rbind,diags)
  result$metrics<-psf_metrics(priors,truth,realized,sel$selected_truth)
  result$complete<-TRUE;result$completed_chunks<-length(chunks)
  result$elapsed_this_invocation<-unname(proc.time()["elapsed"]-started)
  psim_save(list(likelihoods=frozen,row_metadata=metadata,cases=cases),file.path(out,"frozen_likelihoods.rds"))
  psim_save(result,file.path(out,"result.rds"))
  write.csv(result$metrics,file.path(out,"metrics.csv"),row.names=FALSE)
  write.csv(result$diagnostics_multi,file.path(out,"fixed_multi_diagnostics.csv"),row.names=FALSE)
  write.csv(do.call(rbind,lapply(priors,function(x)data.frame(filter=x$filter,stage=x$stage,method=x$method,start=x$start,
    delta=psim_grid(),probability=x$prior))),file.path(out,"priors.csv"),row.names=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
  print(result$metrics[,c("filter","stage","method","start","tv_generating")],row.names=FALSE)
  message("Completed fixed-prior filter experiment: ",out)
  invisible(result)
}
