# Gene-cluster bootstrap for a single frozen tissue likelihood matrix.
# Requires helpers.R and optimizer.R from frozen_refit_cached in this environment.
fb_rng_guard <- function(fun) {
  kind<-RNGkind();had<-exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  old<-if(had)get(".Random.seed",envir=.GlobalEnv)else NULL
  on.exit({do.call(RNGkind,as.list(kind))
    if(had)assign(".Random.seed",old,envir=.GlobalEnv)else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
      rm(".Random.seed",envir=.GlobalEnv)},add=TRUE)
  fun()
}
fb_streams <- function(seed,n) fb_rng_guard(function() {
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection");set.seed(seed)
  state<-get(".Random.seed",envir=.GlobalEnv);ans<-vector("list",n)
  for(i in seq_len(n)){ans[[i]]<-state;state<-parallel::nextRNGStream(state)}
  ans
})
fb_draw <- function(n,state) fb_rng_guard(function() {
  assign(".Random.seed",state,envir=.GlobalEnv)
  sample.int(n,n,replace=TRUE)
})
fb_gene_rows <- function(x) {
  genes<-as.character(x$genes$gene)
  stopifnot(!anyNA(genes),all(nzchar(genes)),!anyDuplicated(genes))
  membership<-match(as.character(x$row_metadata$gene),genes)
  stopifnot(!anyNA(membership))
  # Empty groups are retained, including eligible genes whose V values are all 0.
  split(seq_len(nrow(x$M)),factor(membership,levels=seq_along(genes)))
}
fb_check_fit <- function(f,n,unimodal,lambda,tol) {
  stopifnot(is.list(f),length(f$prior)==17L,all(is.finite(f$prior)),all(f$prior>=0),
    abs(sum(f$prior)-1)<1e-10,f$n_components==n,f$zero_pseudocount==lambda,
    is.finite(f$kkt_gap),f$kkt_gap<tol,identical(f$unimodal,unimodal))
  if(unimodal)stopifnot(all(diff(f$prior[1:9])>=-1e-10),all(diff(f$prior[9:17])<=1e-10))
  invisible(TRUE)
}
fb_summarize <- function(original,replicates,grid,conf_level,tissue) {
  methods<-c("NPMLE","Unimodal0");B<-length(replicates);weights<-accepted<-list()
  diagnostics<-summary<-metrics<-list();prob<-c((1-conf_level)/2,(1+conf_level)/2)
  for(method in methods) {
    mat<-matrix(NA_real_,B,length(grid),dimnames=list(sprintf("bootstrap_%06d",seq_len(B)),as.character(grid)))
    ok<-rep(FALSE,B);attempted<-0L
    for(b in seq_len(B)) {
      z<-replicates[[b]];v<-z$methods[[method]]
      if(is.null(v))next
      attempted<-attempted+1L;ok[b]<-isTRUE(v$success)
      if(ok[b])mat[b,]<-v$fit$prior
      diagnostics[[length(diagnostics)+1L]]<-data.frame(replicate=b,method,success=ok[b],
        n_components=z$n_components,elapsed_seconds=v$elapsed_seconds,
        kkt_gap=if(ok[b])v$fit$kkt_gap else NA_real_,
        error=if(is.null(v$error))""else v$error)
    }
    raw<-mat[ok,,drop=FALSE];n<-sum(ok)
    avg<-if(n)colMeans(raw)else rep(NA_real_,length(grid))
    sd<-if(n>=2)apply(raw,2,stats::sd)else rep(NA_real_,length(grid))
    ci<-if(n>=2)apply(raw,2,stats::quantile,probs=prob,names=FALSE,type=7)else matrix(NA_real_,2,length(grid))
    summary[[method]]<-data.frame(tissue,method,delta=grid,original=original[[method]]$prior,
      bootstrap_mean=avg,bootstrap_sd=sd,ci_lower=ci[1,],ci_upper=ci[2,],
      n_success=n,n_attempted=attempted,conf_level=conf_level)
    selections<-list(p_zero=which(grid==0),p_abs_gt_0.3=which(abs(grid)>.3),p_abs_gt_0.5=which(abs(grid)>.5))
    for(metric in names(selections)) {
      jj<-selections[[metric]];vv<-if(n)rowSums(raw[,jj,drop=FALSE])else numeric()
      qq<-if(n>=2)stats::quantile(vv,prob,names=FALSE,type=7)else c(NA_real_,NA_real_)
      metrics[[length(metrics)+1L]]<-data.frame(tissue,method,metric,
        original=sum(original[[method]]$prior[jj]),bootstrap_mean=if(n)mean(vv)else NA_real_,
        bootstrap_sd=if(n>=2)stats::sd(vv)else NA_real_,ci_lower=qq[1],ci_upper=qq[2],n_success=n)
    }
    weights[[method]]<-mat;accepted[[method]]<-ok
  }
  list(summary=fc_bind(summary),metrics=fc_bind(metrics),diagnostics=fc_bind(diagnostics),
       weights=weights,accepted=accepted)
}
fb_plots <- function(summary,tissue,lambda,tol,conf_level,out,show=FALSE) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  d<-summary;colors<-c(NPMLE="#D55E00",Unimodal0="#0072B2")
  display<-function(v)ifelse(v<tol,0,v)
  caption<-paste0("Dots: probability below ",format(tol,scientific=TRUE),", displayed at zero; triangles: otherwise.\n",
        "Contributing genes are resampled with their selected CS rows together. Saved likelihoods and variances remain fixed.")
  clean_plot<-function(value,title) {
    z<-d;z$y<-display(z[[value]]);z$marker<-ifelse(z[[value]]<tol,"Below tolerance","At or above tolerance")
    z<-z[is.finite(z$y),,drop=FALSE]
    ggplot2::ggplot(z,ggplot2::aes(delta,y,color=method,group=method))+
      ggplot2::geom_line(linewidth=.8)+ggplot2::geom_point(ggplot2::aes(shape=marker),size=2)+
      ggplot2::scale_color_manual(values=colors,labels=c(NPMLE="NPMLE",Unimodal0="Unimodal at zero"))+
      ggplot2::scale_shape_manual(values=c("Below tolerance"=16,"At or above tolerance"=17),guide="none")+
      ggplot2::labs(title=paste(tissue,title,sep=": "),subtitle=paste0("High-purity reported CSs; ",lambda," fixed zero pseudocounts per fit"),
        x="Slider value",y="Prior probability",color=NULL,caption=caption)+
      ggplot2::theme_bw(base_size=12)+ggplot2::theme(legend.position="bottom",plot.caption=ggplot2::element_text(hjust=0))
  }
  original<-clean_plot("original","original fitted priors")
  ggplot2::ggsave(file.path(out,"original_fits.png"),original,width=10,height=5.5,dpi=150)
  if(!any(d$n_success>0)) {if(show)print(original);return(invisible(NULL))}
  mean_plot<-clean_plot("bootstrap_mean","bootstrap mean priors")
  ggplot2::ggsave(file.path(out,"bootstrap_means.png"),mean_plot,width=10,height=5.5,dpi=150)
  key<-unique(d[c("method","n_success","n_attempted")])
  labels<-setNames(paste0(ifelse(key$method=="NPMLE","NPMLE","Unimodal at zero"),"\n",
    key$n_success,"/",key$n_attempted," accepted"),key$method)
  d$panel<-factor(d$method,levels=key$method,labels=labels)
  band<-d[is.finite(d$ci_lower)&is.finite(d$ci_upper),,drop=FALSE]
  band$lower<-display(band$ci_lower);band$upper<-display(band$ci_upper)
  a<-b<-d;a$curve<-"Original estimate";a$value<-a$original
  b$curve<-"Bootstrap mean";b$value<-b$bootstrap_mean
  curves<-rbind(a,b);curves<-curves[is.finite(curves$value),,drop=FALSE]
  curves$y<-display(curves$value)
  curves$marker<-ifelse(curves$value<tol,"Below tolerance","At or above tolerance")
  p<-ggplot2::ggplot()+
    ggplot2::geom_ribbon(data=band,ggplot2::aes(delta,ymin=lower,ymax=upper),fill="#0072B2",alpha=.18)+
    ggplot2::geom_line(data=curves,ggplot2::aes(delta,y,color=curve,linetype=curve,group=curve),linewidth=.75)+
    ggplot2::geom_point(data=curves,ggplot2::aes(delta,y,color=curve,shape=marker),size=1.7)+
    ggplot2::facet_wrap(~panel,ncol=2)+
    ggplot2::scale_color_manual(values=c("Original estimate"="grey55","Bootstrap mean"="#0072B2"))+
    ggplot2::scale_linetype_manual(values=c("Original estimate"="dashed","Bootstrap mean"="solid"))+
    ggplot2::scale_shape_manual(values=c("Below tolerance"=16,"At or above tolerance"=17),guide="none")+
    ggplot2::labs(title=paste0(tissue,": gene-bootstrap prior uncertainty"),
      subtitle=paste0(round(100*conf_level),"% pointwise percentile intervals; selected CSs; ",lambda," fixed zero pseudocounts"),
      x="Slider value",y="Prior probability",color=NULL,linetype=NULL,caption=caption)+
    ggplot2::theme_bw(base_size=12)+ggplot2::theme(legend.position="bottom",plot.caption=ggplot2::element_text(hjust=0))
  ggplot2::ggsave(file.path(out,"bootstrap_means_with_ci.png"),p,width=12,height=5.5,dpi=150)
  saveRDS(p,file.path(out,"bootstrap_means_with_ci_plot.rds"))
  if(show)print(p)
  invisible(NULL)
}
hp_bootstrap <- function(input_file,project_dir,code_files,n_boot=100L,update_every=10L,
    zero_pseudocount=2L,conf_level=.95,seed=20261203L,plot_zero_tol=1e-3,
    output_dir=NULL,show_plots=interactive(),retry_failed=TRUE,kkt_tol=1e-6,original_fits=NULL) {
  for(pkg in c("mixsqp","ggplot2"))if(!requireNamespace(pkg,quietly=TRUE))stop("Install required package: ",pkg)
  stopifnot(length(n_boot)==1L,is.finite(n_boot),n_boot>=1,n_boot==as.integer(n_boot),
    length(update_every)==1L,is.finite(update_every),update_every>=1,update_every==as.integer(update_every),
    length(seed)==1L,is.finite(seed),seed>=0,seed<=.Machine$integer.max,seed==floor(seed),
    is.finite(conf_level),conf_level>0,conf_level<1,is.finite(plot_zero_tol),plot_zero_tol>0,
    is.finite(zero_pseudocount),zero_pseudocount>=0,zero_pseudocount==floor(zero_pseudocount),
    is.finite(kkt_tol),kkt_tol>0)
  input_file<-normalizePath(input_file,winslash="/",mustWork=TRUE)
  project_dir<-normalizePath(project_dir,winslash="/",mustWork=TRUE)
  x<-readRDS(input_file);fc_validate_matrix(x)
  if(is.null(x$selection$purity_min)||!all(c("cs","cs_purity","cs_n_snps")%in%names(x$row_metadata))||
     any(!is.finite(x$row_metadata$cs_purity)|x$row_metadata$cs_purity<=x$selection$purity_min)||
     any(x$row_metadata$cs_n_snps<=0)||!all(x$genes$gene%in%x$row_metadata$gene))
    stop("Bootstrap input must be a verified selected-CS matrix with contributing genes only.")
  if(!nrow(x$M)||!nrow(x$genes))stop("No eligible gene/effect rows in this tissue.")
  groups<-fb_gene_rows(x);G<-length(groups);methods<-c("NPMLE","Unimodal0")
  if(is.null(output_dir)) {
    parent<-file.path(project_dir,"summary_slider_em/frozen_cs_refit/bootstrap")
    dir.create(parent,recursive=TRUE,showWarnings=FALSE)
    output_dir<-tempfile(paste0("run_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_"),tmpdir=parent)
  }
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  out<-normalizePath(output_dir,winslash="/",mustWork=TRUE)
  source_dir<-normalizePath(dirname(input_file),winslash="/",mustWork=TRUE)
  if(out==source_dir||startsWith(paste0(out,"/"),paste0(source_dir,"/")))stop("Choose an output directory outside the input likelihood folder.")
  lock<-file.path(out,".writer")
  if(!dir.create(lock,showWarnings=FALSE))stop("Output is locked. If the previous process has stopped, remove the empty .writer directory and resume: ",lock)
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  message("BOOTSTRAP OUTPUT DIRECTORY: ",out)
  message("Resume this workflow using the top-level HIGH-PURITY CS OUTPUT DIRECTORY, not this per-tissue folder.")
  message(x$tissue,": ",G," contributing genes, ",nrow(x$M)," high-purity reported CS rows. No p-value filter.")
  config<-list(input_file=input_file,n_boot=as.integer(n_boot),zero_pseudocount=zero_pseudocount,
    conf_level=conf_level,seed=seed,plot_zero_tol=plot_zero_tol,kkt_tol=kkt_tol)
  provenance<-list(input_md5=unname(tools::md5sum(input_file)),
    code_md5=setNames(unname(tools::md5sum(code_files)),basename(code_files)),
    R_version=as.character(getRversion()),packages=sapply(c("mixsqp","ggplot2"),function(p)as.character(utils::packageVersion(p))))
  path<-file.path(out,"manifest.rds")
  if(file.exists(path)) {
    manifest<-readRDS(path)
    if(!identical(config,manifest$config)||!identical(provenance,manifest$provenance))
      stop("Settings, source likelihood, R/packages or code changed. Use the original settings or a new output directory.")
  } else {
    existing<-list.files(out,all.files=TRUE,no..=TRUE)
    if(any(existing!=".writer"))stop("Output directory must be new, or contain a compatible bootstrap manifest.")
    manifest<-list(config=config,provenance=provenance,tissue=x$tissue,gene_order=as.character(x$genes$gene),
      streams=fb_streams(seed,n_boot),resampling="Sample G contributing genes with replacement; retain selected CS rows of each sampled gene.",
      uncertainty="Pointwise percentile intervals conditional on saved CS selection, likelihoods, variances and source fits.")
    fc_save(manifest,path)
  }
  original_path<-file.path(out,"original_fits.rds")
  original<-if(file.exists(original_path))readRDS(original_path)else if(!is.null(original_fits))original_fits else list()
  for(method in methods) {
    if(is.null(original[[method]])) {
      message("Original selected-CS fit: ",method)
      original[[method]]<-fc_fit(x$M,x$grid,method=="Unimodal0",zero_pseudocount,kkt_tol)
      fc_save(original,original_path)
    }
    fb_check_fit(original[[method]],nrow(x$M),method=="Unimodal0",zero_pseudocount,kkt_tol)
    score<-fc_score(x$M,original[[method]]$prior,zero_pseudocount)["penalized_loglik"]
    stopifnot(abs(score-original[[method]]$objective)<1e-6*(1+abs(score)))
  }
  if(!file.exists(original_path))fc_save(original,original_path)
  replicates<-vector("list",n_boot)
  paths<-file.path(out,"checkpoints",sprintf("bootstrap_%06d.rds",seq_len(n_boot)))
  for(b in which(file.exists(paths))) {
    z<-readRDS(paths[b]);draw<-fb_draw(G,manifest$streams[[b]])
    stopifnot(identical(z$replicate,as.integer(b)),identical(z$draw,draw),identical(z$seed,manifest$streams[[b]]),
      z$n_components==sum(lengths(groups)[draw]))
    for(method in methods)if(isTRUE(z$methods[[method]]$success))
      fb_check_fit(z$methods[[method]]$fit,z$n_components,method=="Unimodal0",zero_pseudocount,kkt_tol)
    replicates[[b]]<-z
  }
  publish<-function(snapshot=NULL) {
    summaries<-fb_summarize(original,replicates,x$grid,conf_level,x$tissue)
    counts<-fc_bind(lapply(methods,function(m) {
      dd<-summaries$diagnostics;s<-dd[dd$method==m,,drop=FALSE]
      data.frame(method=m,attempted=nrow(s),accepted=sum(s$success%in%TRUE),failed=sum(s$success%in%FALSE))
    }))
    complete<-all(counts$accepted==n_boot)
    result<-c(list(tissue=x$tissue,grid=x$grid,n_genes=G,n_original_components=nrow(x$M),
      original=original,metadata=manifest,counts=counts,output_dir=out,complete=complete),summaries)
    fc_save(result,file.path(out,"bootstrap_result.rds"))
    fc_write(summaries$summary,file.path(out,"bootstrap_summary.csv"))
    fc_write(summaries$metrics,file.path(out,"bootstrap_tail_summary.csv"))
    fc_write(summaries$diagnostics,file.path(out,"bootstrap_diagnostics.csv"))
    fc_write(counts,file.path(out,"bootstrap_success.csv"))
    fc_save(list(n_boot=n_boot,counts=counts,complete=complete),file.path(out,"progress.rds"))
    fb_plots(summaries$summary,x$tissue,zero_pseudocount,plot_zero_tol,conf_level,file.path(out,"plots"),show_plots)
    if(!is.null(snapshot)) {
      # On resume, later replicates can already exist. Label the snapshot by
      # actual attempted counts, not by the current loop's replicate index.
      dest<-file.path(out,"progress",sprintf("after_%06d",max(counts$attempted)));dir.create(dest,recursive=TRUE,showWarnings=FALSE)
      for(name in c("bootstrap_result.rds","bootstrap_summary.csv","bootstrap_tail_summary.csv","bootstrap_success.csv"))
        file.copy(file.path(out,name),file.path(dest,name),overwrite=TRUE)
      dir.create(file.path(dest,"plots"),showWarnings=FALSE)
      files<-list.files(file.path(out,"plots"),full.names=TRUE)
      file.copy(files,file.path(dest,"plots",basename(files)),overwrite=TRUE)
    }
    message("Saved bootstrap summary: ",paste(paste0(counts$method," ",counts$accepted,"/",counts$attempted," accepted"),collapse="; "))
    result
  }
  result<-publish()
  changed<-FALSE
  for(b in seq_len(n_boot)) {
    z<-replicates[[b]]
    if(is.null(z)) {
      draw<-fb_draw(G,manifest$streams[[b]])
      z<-list(replicate=as.integer(b),seed=manifest$streams[[b]],draw=draw,
        n_components=sum(lengths(groups)[draw]),methods=list())
      fc_save(z,paths[b])
    }
    needed<-methods[vapply(methods,function(m)is.null(z$methods[[m]])||(retry_failed&&!isTRUE(z$methods[[m]]$success)),logical(1))]
    if(length(needed)) {
      rows<-unlist(groups[z$draw],use.names=FALSE)
      stopifnot(length(rows)==z$n_components)
      boot_M<-x$M[rows,,drop=FALSE]
      for(method in needed) {
        message("Bootstrap ",b,"/",n_boot," / ",method," (",nrow(boot_M)," effect rows)")
        start<-proc.time()["elapsed"]
        f<-tryCatch({
          fit<-fc_fit(boot_M,x$grid,method=="Unimodal0",zero_pseudocount,kkt_tol)
          fb_check_fit(fit,nrow(boot_M),method=="Unimodal0",zero_pseudocount,kkt_tol);fit
        },error=identity)
        success<-!inherits(f,"error")
        z$methods[[method]]<-list(success=success,fit=if(success)f else NULL,
          error=if(success)NULL else conditionMessage(f),error_detail=if(success)NULL else f,
          elapsed_seconds=unname(proc.time()["elapsed"]-start))
        # Save after EACH method so an interruption never loses accepted fits.
        fc_save(z,paths[b]);replicates[[b]]<-z;changed<-TRUE
        if(!success)message("Fit failed; continuing. ",conditionMessage(f))
      }
      rm(boot_M)
    } else replicates[[b]]<-z
    if(changed&&(b%%update_every==0L||b==n_boot)){result<-publish(b);changed<-FALSE}
  }
  writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
  if(result$complete) {
    fc_atomic(file.path(out,"COMPLETE.txt"),function(p)writeLines(c("COMPLETE",paste(n_boot,"accepted paired gene bootstraps per method"),
      "Intervals are conditional on saved likelihoods and variances; they are pointwise, not simultaneous."),p))
  } else message("Some fits failed. See bootstrap_diagnostics.csv. Resume retries the SAME failed draws; accepted fits are retained.")
  message("BOOTSTRAP RESULTS: ",out)
  invisible(result)
}
