hp_plot<-function(d,s,out,name="refitted_priors") {
  if(!nrow(d))return(invisible(NULL))
  d$display<-ifelse(d$probability<s$plot_zero_tol,0,d$probability)
  d$marker<-ifelse(d$probability<s$plot_zero_tol,"Below tolerance","At or above tolerance")
  p<-ggplot2::ggplot(d,ggplot2::aes(delta,display,color=method,group=method))+
    ggplot2::geom_line(linewidth=.65)+ggplot2::geom_point(ggplot2::aes(shape=marker),size=1.3)+
    ggplot2::facet_wrap(~tissue,ncol=4,scales="free_y")+
    ggplot2::scale_color_manual(values=c(NPMLE="#D55E00",Unimodal0="#0072B2"))+
    ggplot2::scale_shape_manual(values=c("Below tolerance"=16,"At or above tolerance"=17),guide="none")+
    ggplot2::labs(title=if(name=="bootstrap_means")"High-purity CSs: bootstrap mean priors"else"High-purity CSs: frozen fitted priors",
      subtitle=paste0("Reported nonempty CSs; purity > ",s$purity_min,"; ",s$zero_pseudocount," fixed zero pseudocounts; no p-value filter"),
      x="Slider value",y="Prior probability",color=NULL,
      caption=paste0("Dots: probability below ",format(s$plot_zero_tol,scientific=TRUE),", displayed at zero. Triangles: otherwise."))+
    ggplot2::theme_bw(base_size=11)+ggplot2::theme(legend.position="bottom",plot.caption=ggplot2::element_text(hjust=0))
  dir.create(file.path(out,"plots"),showWarnings=FALSE)
  ggplot2::ggsave(file.path(out,"plots",paste0(name,".png")),p,width=14,
    height=max(4,2.1*ceiling(length(unique(d$tissue))/4)),dpi=160)
  saveRDS(p,file.path(out,"plots",paste0(name,"_plot.rds")))
  if(s$show_plots)print(p)
}
hp_run<-function(s) {
  stopifnot(s$stage%in%c("prepare","refit","bootstrap","all"),s$input_mode%in%c("auto","tissue_matrices","gene_checkpoints"),
    length(s$purity_min)==1L,is.finite(s$purity_min),s$purity_min>=0,s$purity_min<1,
    s$zero_pseudocount>=0,s$zero_pseudocount==floor(s$zero_pseudocount),
    s$n_boot>=1,s$n_boot==as.integer(s$n_boot),s$update_every>=1,s$update_every==as.integer(s$update_every),
    s$conf_level>0,s$conf_level<1,s$seed>=0,s$seed<.Machine$integer.max-1000L,
    s$plot_zero_tol>0,s$kkt_tol>0)
  for(pkg in c("mixsqp","ggplot2"))if(!requireNamespace(pkg,quietly=TRUE))stop("Install ",pkg," in the R/4.2.0 analysis library.")
  s$project_dir<-normalizePath(s$project_dir,winslash="/",mustWork=TRUE)
  s$cache_dir<-normalizePath(fc_path(s$cache_dir,s$project_dir),winslash="/",mustWork=TRUE)
  s$cs_summary<-normalizePath(fc_path(s$cs_summary,s$project_dir),winslash="/",mustWork=TRUE)
  ctx<-hp_load_cs(s);plan<-hp_plan(s,ctx)
  message("CS/source snapshot verified: ",nrow(ctx$source)," files; ",nrow(ctx$cs)," qualifying reported CSs; cache mode ",plan$mode)
  if(!nzchar(s$output_dir)) {
    parent<-file.path(s$project_dir,"summary_slider_em/frozen_cs_refit");dir.create(parent,recursive=TRUE,showWarnings=FALSE)
    s$output_dir<-tempfile(paste0("run_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_"),tmpdir=parent)
  }
  out<-fc_path(s$output_dir,s$project_dir);dir.create(out,recursive=TRUE,showWarnings=FALSE)
  out<-normalizePath(out,winslash="/",mustWork=TRUE)
  if(out==s$cache_dir||startsWith(paste0(out,"/"),paste0(s$cache_dir,"/")))stop("Output must be outside the source cache.")
  lock<-file.path(out,".writer")
  if(!dir.create(lock,showWarnings=FALSE))stop("Writer lock exists: ",lock,". Remove this empty directory only after the earlier process has stopped.")
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  message("HIGH-PURITY CS OUTPUT DIRECTORY: ",out)
  message("Resume: bash ",file.path(s$project_dir,"job/submit_frozen_slider_cs.sh")," ",out)
  code<-file.path(s$code_dir,c("support/helpers.R","support/optimizer.R","support/bootstrap_engine.R","selection.R","pipeline.R"))
  config<-s[setdiff(names(s),c("output_dir","stage","show_plots","code_dir","update_every"))]
  proof<-list(cache_manifest_md5=unname(tools::md5sum(file.path(s$cache_dir,"manifest.rds"))),
    cs_summary_md5=unname(tools::md5sum(s$cs_summary)),code_md5=setNames(unname(tools::md5sum(code)),basename(code)),
    packages=sapply(c("mixsqp","ggplot2"),function(p)as.character(utils::packageVersion(p))),
    R_version=as.character(getRversion()))
  manifest<-list(config=config,proof=proof,plan=plan,source=ctx$source,
    definition="Cached full-effect likelihood rows selected by matching reported nonempty CS, V>0, purity>purity_min; no p-value filtering.")
  mf<-file.path(out,"manifest.rds")
  if(file.exists(mf)) {
    if(!identical(manifest,readRDS(mf)))stop("Configuration, source metadata, compact cache, code or packages changed; choose a new output directory.")
  } else {
    existing<-list.files(out,all.files=TRUE,no..=TRUE)
    if(any(!grepl("^(\\.writer|\\.run\\.lock|slurm_[0-9]+\\.(out|err)|submission_[0-9]+\\.txt)$",existing)))stop("Output is not a fresh analysis directory.")
    fc_save(manifest,mf)
  }
  selected<-hp_prepare(s,ctx,plan,out);index<-selected$index
  if(s$stage=="prepare")return(invisible(list(output_dir=out,selected=selected)))
  refs<-priors<-scores<-fit_errors<-list()
  for(i in seq_len(nrow(index))) {
    tissue<-index$tissue[i];id<-index$tissue_id[i];x<-readRDS(file.path(out,index$file[i]));fits<-list()
    for(method in c("NPMLE","Unimodal0")) {
      dest<-file.path(out,"fits",sprintf("tissue_%03d_%s.rds",id,method))
      message("Refit ",tissue," / ",method," / ",nrow(x$M)," selected CS rows")
      f<-tryCatch({
        f<-if(file.exists(dest))readRDS(dest)else fc_fit(x$M,x$grid,method=="Unimodal0",s$zero_pseudocount,s$kkt_tol)
        fb_check_fit(f,nrow(x$M),method=="Unimodal0",s$zero_pseudocount,s$kkt_tol)
        score<-fc_score(x$M,f$prior,s$zero_pseudocount)
        stopifnot(abs(score["penalized_loglik"]-f$objective)<1e-6*(1+abs(f$objective)))
        if(!file.exists(dest))fc_save(f,dest)
        f
      },error=identity)
      if(inherits(f,"error")) {
        fit_errors[[length(fit_errors)+1L]]<-data.frame(tissue,method,error=conditionMessage(f))
        fc_save(f,file.path(out,"failed_refits",basename(dest)));next
      }
      fits[[method]]<-f
      priors[[length(priors)+1L]]<-data.frame(tissue,method,delta=x$grid,probability=f$prior,kkt_gap=f$kkt_gap)
      scores[[length(scores)+1L]]<-data.frame(tissue,method,n_genes=nrow(x$genes),n_cs=nrow(x$M),
        as.list(fc_score(x$M,f$prior,s$zero_pseudocount)),source_prior_data_score=0)
    }
    refs[[tissue]]<-fits
    fc_write(fc_bind(priors),file.path(out,"refitted_priors.csv"));fc_write(fc_bind(scores),file.path(out,"likelihood_scores.csv"))
    fc_write(fc_bind(fit_errors),file.path(out,"refit_errors.csv"))
    fc_save(list(fits=refs,priors=fc_bind(priors),scores=fc_bind(scores),selected=selected,metadata=manifest,
      output_dir=out,complete=i==nrow(index)&&!length(fit_errors)),file.path(out,"refit.rds"))
  }
  hp_plot(fc_bind(priors),s,out)
  refit_ok<-!length(fit_errors)
  if(refit_ok)writeLines("All eligible tissue refits accepted.",file.path(out,"REFIT_COMPLETE.txt"))
  if(s$stage=="refit") {
    if(!refit_ok)stop("Some original fits failed; inspect refit_errors.csv. Successful fits and all selected matrices are saved.")
    return(invisible(readRDS(file.path(out,"refit.rds"))))
  }
  boot_summary<-boot_metrics<-boot_counts<-boot_errors<-list()
  for(i in seq_len(nrow(index))) {
    tissue<-index$tissue[i];id<-index$tissue_id[i]
    if(length(refs[[tissue]])!=2L) {
      boot_errors[[length(boot_errors)+1L]]<-data.frame(tissue,error="Original refit missing; bootstrap deferred.");next
    }
    b<-tryCatch(hp_bootstrap(input_file=file.path(out,index$file[i]),project_dir=s$project_dir,code_files=code,
      n_boot=s$n_boot,update_every=s$update_every,zero_pseudocount=s$zero_pseudocount,
      conf_level=s$conf_level,seed=as.integer(s$seed+id-1L),plot_zero_tol=s$plot_zero_tol,
      output_dir=file.path(out,"bootstrap",sprintf("tissue_%03d",id)),show_plots=s$show_plots,
      kkt_tol=s$kkt_tol,original_fits=refs[[tissue]]),error=identity)
    if(inherits(b,"error")) {
      boot_errors[[length(boot_errors)+1L]]<-data.frame(tissue,error=conditionMessage(b))
      message("Bootstrap failed for ",tissue,": ",conditionMessage(b))
    } else {
      boot_summary[[tissue]]<-b$summary;boot_metrics[[tissue]]<-b$metrics
      boot_counts[[tissue]]<-data.frame(tissue,b$counts,complete=b$complete)
      if(!b$complete)boot_errors[[length(boot_errors)+1L]]<-data.frame(tissue,error="Some bootstrap fits failed; same-draw retry available on resume.")
    }
    bs<-fc_bind(boot_summary);bc<-fc_bind(boot_counts)
    fc_write(bs,file.path(out,"bootstrap_summary.csv"));fc_write(fc_bind(boot_metrics),file.path(out,"bootstrap_tail_summary.csv"))
    fc_write(bc,file.path(out,"bootstrap_success.csv"));fc_write(fc_bind(boot_errors),file.path(out,"bootstrap_errors.csv"))
    if(nrow(bs)) {
      dd<-bs;dd$probability<-dd$bootstrap_mean;dd<-dd[is.finite(dd$probability),,drop=FALSE]
      hp_plot(dd,s,out,"bootstrap_means")
    }
    fc_save(list(processed_tissues=i,total_tissues=nrow(index),counts=bc,complete=FALSE),file.path(out,"progress.rds"))
  }
  complete<-refit_ok&&!length(boot_errors)&&length(boot_counts)==nrow(index)
  result<-list(output_dir=out,selected=selected,fits=refs,priors=fc_bind(priors),scores=fc_bind(scores),
    bootstrap_summary=fc_bind(boot_summary),bootstrap_metrics=fc_bind(boot_metrics),bootstrap_counts=fc_bind(boot_counts),
    errors=fc_bind(boot_errors),metadata=manifest,complete=complete)
  fc_save(result,file.path(out,"results.rds"));writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
  fc_save(list(processed_tissues=nrow(index),total_tissues=nrow(index),counts=result$bootstrap_counts,complete=complete),file.path(out,"progress.rds"))
  if(!complete)stop("Some fits remain incomplete. Inspect refit_errors.csv and bootstrap_errors.csv. Resume reuses selected matrices and accepted fits.")
  writeLines(c("COMPLETE: selected-CS refits and bootstraps",manifest$definition),file.path(out,"COMPLETE.txt"))
  message("COMPLETE: ",out)
  invisible(result)
}
