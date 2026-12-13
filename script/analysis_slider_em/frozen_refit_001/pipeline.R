# Frozen saved-coordinate analysis. No raw genotype reads or gene refits.
fr_key<-function(gene,tissue)paste(gene,tissue,sep="\r")
fr_filter_name<-function(p)paste0("p_lt_",format(p,scientific=TRUE,trim=TRUE))
fr_signature<-function(paths) {
  z<-file.info(paths)
  if(anyNA(z$size))stop("A required source file is missing.")
  data.frame(path=normalizePath(paths,winslash="/",mustWork=TRUE),bytes=z$size,mtime=as.numeric(z$mtime),row.names=NULL)
}
fr_identity_map<-function(source,l1) {
  # Remove only a terminal numeric version. Preserve PAR_Y and other suffixes:
  # stripping everything after the first dot can merge distinct expression IDs.
  stable<-function(x) {
    x<-trimws(as.character(x));x[is.na(x)|!nzchar(x)]<-NA_character_
    sub("\\.[0-9]+(?=(_PAR_Y)?$)","",x,perl=TRUE)
  }
  sid<-stable(source$expression_id)
  pairs<-unique(data.frame(gene=as.character(l1$gene),id=stable(l1$expression_id),stringsAsFactors=FALSE))
  pairs<-pairs[!is.na(pairs$gene)&nzchar(pairs$gene)&!is.na(pairs$id),,drop=FALSE]
  repeated<-function(x)unique(x[!is.na(x)&(duplicated(x)|duplicated(x,fromLast=TRUE))])
  # Repeated identical rows are harmless; genuinely many-to-many aliases are not.
  bad_genes<-repeated(pairs$gene)
  bad_ids<-unique(c(repeated(pairs$id),pairs$id[pairs$gene%in%bad_genes],repeated(sid)))
  j<-match(sid,pairs$id)
  status<-rep("unmapped_expression_id",length(sid))
  status[is.na(sid)]<-"missing_expression_id"
  status[!is.na(j)]<-"expression_id"
  status[!is.na(sid)&sid%in%bad_ids]<-"ambiguous_expression_id"
  alias<-rep(NA_character_,length(sid));ok<-status=="expression_id"
  alias[ok]<-pairs$gene[j[ok]]
  data.frame(source_gene=as.character(source$gene),stable_expression_id=sid,
    fallback_gene=alias,fallback_status=status,stringsAsFactors=FALSE)
}
fr_pvalues<-function(s,ctx) {
  if(!length(s$p_cutoffs))return(list(table=data.frame(),files=character()))
  root<-sem_path(s$l1_root,ctx$project_dir)
  path<-file.path(root,"reports/full/summary/gene_summary.csv")
  if(!file.exists(path))stop("Missing additive-p metadata: ",path)
  d<-read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
  if(!all(c("gene","tissue")%in%names(d))||anyNA(d$gene)||anyNA(d$tissue)||
     anyDuplicated(fr_key(d$gene,d$tissue)))stop("Invalid or duplicated gene/tissue p-value metadata.")
  nlp<-rep(NA_real_,nrow(d))
  if("neg_log10_min_p_additive"%in%names(d)) {
    v<-as.numeric(d$neg_log10_min_p_additive);ok<-!is.na(v)&v>=0
    nlp[ok]<-v[ok]
  }
  if("min_p_additive"%in%names(d)) {
    v<-as.numeric(d$min_p_additive);ok<-is.na(nlp)&is.finite(v)&v>=0&v<=1
    nlp[ok]<- -log10(v[ok])
  }
  if("status"%in%names(d))nlp[is.na(d$status)|d$status!="ok"]<-NA_real_
  if(all(is.na(nlp)))stop("No usable additive p-values in ",path)
  d<-data.frame(gene=as.character(d$gene),tissue=as.character(d$tissue),log_p= -log(10)*nlp,neg_log10_p=nlp,
    p_n=if("n"%in%names(d))as.numeric(d$n)else NA_real_,stringsAsFactors=FALSE)
  d$key<-fr_key(d$gene,d$tissue)
  index<-new.env(hash=TRUE,parent=emptyenv(),size=max(29L,nrow(d)))
  list2env(setNames(as.list(seq_len(nrow(d))),d$key),envir=index)
  # Exact gene names first; stable expression IDs are an audited fallback.
  alias<-alias_reason<-NULL;identity_audit<-data.frame();files<-path;mf<-file.path(root,"inputs/genes.csv")
  if(file.exists(mf)&&!is.null(ctx$gene_index)&&"expression_id"%in%names(ctx$gene_index)) {
    lm<-read.csv(mf,stringsAsFactors=FALSE)
    if(all(c("gene","expression_id")%in%names(lm))) {
      identity_audit<-fr_identity_map(ctx$gene_index,lm)
      alias<-setNames(identity_audit$fallback_gene,identity_audit$source_gene)
      alias_reason<-setNames(identity_audit$fallback_status,identity_audit$source_gene)
      message("Expression-ID fallback: ",sum(identity_audit$fallback_status=="expression_id"),
        " unambiguous; ",sum(identity_audit$fallback_status=="ambiguous_expression_id"),
        " ambiguous. Exact gene/tissue matches take precedence.")
      files<-c(files,mf)
    }
  }
  list(table=d,files=files,alias=alias,alias_reason=alias_reason,identity_audit=identity_audit,index=index)
}
fr_p_lookup<-function(gene,tissue,pv) {
  d<-pv$table
  if(!nrow(d))return(list(log_p=NA_real_,neg_log10_p=NA_real_,p_n=NA_real_,p_gene=NA_character_,p_match="not_requested"))
  j<-get0(fr_key(gene,tissue),envir=pv$index,inherits=FALSE,ifnotfound=NA_integer_);kind<-"exact_gene"
  missing_kind<-"missing_gene_tissue"
  if(is.na(j)&&length(pv$alias)) {
    alias<-unname(pv$alias[gene])
    if(length(alias)==1&&!is.na(alias))j<-get0(fr_key(alias,tissue),envir=pv$index,inherits=FALSE,ifnotfound=NA_integer_)
    reason<-unname(pv$alias_reason[gene])
    if(length(reason)==1&&!is.na(reason)&&reason!="expression_id")missing_kind<-reason
    kind<-"expression_id"
  }
  if(is.na(j))return(list(log_p=NA_real_,neg_log10_p=NA_real_,p_n=NA_real_,p_gene=NA_character_,p_match=missing_kind))
  list(log_p=d$log_p[j],neg_log10_p=d$neg_log10_p[j],p_n=d$p_n[j],p_gene=d$gene[j],p_match=if(is.na(d$log_p[j]))"missing_valid_p"else kind)
}
fr_extract_gene<-function(file,ctx,s,pv) {
  cp<-sem_read_gene(file,ctx);gene<-attr(cp,"gene");ans<-audit<-list()
  tissues<-names(cp)
  if(!is.null(s$tissues))tissues<-intersect(tissues,s$tissues)
  for(tissue in tissues) {
    x<-cp[[tissue]];f<-x$fit_slide_prior;pa<-fr_p_lookup(gene,tissue,pv)
    n<-if(length(x$n))x$n[1]else if(length(x$n_ind))x$n_ind[1]else NA_real_
    rec<-data.frame(gene,tissue,status="",log_p=pa$log_p,neg_log10_p=pa$neg_log10_p,pvalue_gene=pa$p_gene,pvalue_match=pa$p_match,
      source_n=n,pvalue_n=pa$p_n,sample_size_mismatch=is.finite(n)&&is.finite(pa$p_n)&&n!=pa$p_n,
      source_file=basename(file),online_batch=attr(cp,"online_batch")%||fpr% NA_integer_,stringsAsFactors=FALSE)
    if(is.null(f))rec$status<-paste0("no_fit:",x$status%||fpr% "missing")
    else if(s$converged_only&&!isTRUE(f$converged))rec$status<-"excluded_iteration_cap"
    else {
      a<-fpr_extract(f)
      rec$status<-if(isTRUE(f$converged))"converged"else"iteration_cap"
      component<-data.frame(gene,tissue,a$diagnostics,log_p=pa$log_p,neg_log10_p=pa$neg_log10_p,stringsAsFactors=FALSE)
      ans[[tissue]]<-list(M=a$M,component=component,
        prior=data.frame(gene,tissue,delta=a$grid,probability=a$old_prior),gene=rec)
    }
    audit[[tissue]]<-rec
  }
  list(tissues=ans,audit=sem_bind(audit),gene=gene)
}
fr_masks<-function(neg_log10_p,s) {
  x<-if(s$include_unfiltered)list(all_genes=rep(TRUE,length(neg_log10_p)))else list()
  for(p in s$p_cutoffs)x[[fr_filter_name(p)]]<-!is.na(neg_log10_p)&neg_log10_p> -log10(p)
  x
}
fr_score<-function(M,p,lambda) {
  v<-if(nrow(M))log(drop(M%*%p))else numeric()
  penalty<-if(lambda>0)lambda*log(p[9])else 0
  c(data_loglik=sum(v),mean_loglik=if(length(v))mean(v)else NA_real_,
    zero_penalty=penalty,penalized_loglik=sum(v)+penalty)
}
fr_plot<-function(priors,scores,s,out) {
  if(!nrow(priors))return(invisible(NULL))
  library(ggplot2)
  priors$marker<-ifelse(priors$probability<s$plot_zero_tol,"Below tolerance","At or above tolerance")
  priors$display_probability<-ifelse(priors$probability<s$plot_zero_tol,0,priors$probability)
  cols<-c(NPMLE="#D55E00",Unimodal0="#0072B2")
  for(filter in unique(priors$filter)) {
    d<-priors[priors$filter==filter,]
    destination<-file.path(out,"plots",filter);dir.create(destination,recursive=TRUE,showWarnings=FALSE)
    make<-function(z,label)ggplot(z,aes(delta,display_probability,color=method,group=method))+
      geom_line(linewidth=.65)+geom_point(aes(shape=marker),size=1.3)+
      facet_wrap(~tissue,ncol=4,scales="free_y")+scale_color_manual(values=cols)+
      scale_shape_manual(values=c("Below tolerance"=16,"At or above tolerance"=17),guide="none")+
      labs(title=paste0("Frozen iteration-001 priors: ",label),subtitle=paste0("Gene filter: ",filter,"; zero pseudocounts: ",s$zero_pseudocount),
        x="Slider value",y="Prior probability",color=NULL,
        caption=paste0("Dots: probabilities below ",format(s$plot_zero_tol,scientific=TRUE)," (displayed at zero); triangles: otherwise. Saved variances and gene fits remain fixed."))+
      theme_bw(base_size=11)+theme(legend.position="bottom",plot.caption=element_text(hjust=0))
    h<-max(4,2.1*ceiling(length(unique(d$tissue))/4))
    p<-make(d,"NPMLE and unimodal at zero")
    ggsave(file.path(destination,"both_methods.png"),p,width=14,height=h,dpi=160)
    saveRDS(p,file.path(destination,"both_methods_plot.rds"))
    for(method in unique(d$method))ggsave(file.path(destination,paste0(method,".png")),
      make(d[d$method==method,],method),width=14,height=h,dpi=160)
    if(s$display_plots)print(p)
  }
  d<-scores[scores$evaluation_filter=="all_genes",]
  if(nrow(d)) {
    filters<-names(fr_masks(0,s));d$estimate_filter<-factor(d$estimate_filter,levels=filters)
    for(metric in c("data_loglik","penalized_loglik")) {
      d$score<-d[[metric]];d<-d[is.finite(d$score),,drop=FALSE]
      p<-ggplot(d,aes(estimate_filter,score,color=method,group=method))+geom_line()+geom_point(size=1.5)+
        facet_wrap(~tissue,ncol=4,scales="free_y")+scale_color_manual(values=cols)+
        labs(title=paste("Every estimate scored on ALL eligible saved genes:",metric),x="Filter used to estimate the prior",
          y="Frozen log-likelihood ratio score",color=NULL,
          caption="Identical evaluation rows within each tissue. Data score is relative to each fit's saved-coordinate evidence; source-prior data score is zero.")+
        theme_bw(base_size=10)+theme(legend.position="bottom",axis.text.x=element_text(angle=30,hjust=1),plot.caption=element_text(hjust=0))
      ggsave(file.path(out,"plots",paste0("all_genes_",metric,".png")),p,width=14,height=max(4,2.2*ceiling(length(unique(d$tissue))/4)),dpi=160)
    }
  }
}
fr_run<-function(s) {
  for(p in c("mixsqp","ggplot2"))if(!requireNamespace(p,quietly=TRUE))stop("Install ",p," in the R/4.2.0 analysis library before submission.")
  stopifnot(length(s$zero_pseudocount)==1,is.finite(s$zero_pseudocount),s$zero_pseudocount>=0,
    s$zero_pseudocount==floor(s$zero_pseudocount),all(is.finite(s$p_cutoffs)),all(s$p_cutoffs>0&s$p_cutoffs<=1),
    !anyDuplicated(s$p_cutoffs),s$include_unfiltered||length(s$p_cutoffs)>0,
    length(s$plot_zero_tol)==1,is.finite(s$plot_zero_tol),s$plot_zero_tol>0)
  ctx<-sem_context(list(project_dir=s$project_dir,results_root=s$results_root,iteration=s$iteration,
    baseline_dir="results",summary_root="summary_slider_em",high_purity=.5))
  pv<-fr_pvalues(s,ctx)
  if(!nzchar(s$output_dir))s$output_dir<-tempfile(paste0("run_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_"),
    tmpdir=file.path(ctx$project_dir,"summary_slider_em/frozen_refit_001"))
  out<-sem_path(s$output_dir,ctx$project_dir)
  dir.create(out,recursive=TRUE,showWarnings=FALSE);out<-normalizePath(out,winslash="/",mustWork=TRUE)
  if(startsWith(paste0(out,"/"),paste0(normalizePath(ctx$results_root,winslash="/",mustWork=TRUE),"/")))stop("Output cannot be inside source results.")
  message("FROZEN REFIT OUTPUT DIRECTORY: ",out)
  manifest_path<-file.path(out,"manifest.rds")
  config<-s[setdiff(names(s),c("output_dir","resume","display_plots","publish_every_genes"))]
  if(file.exists(manifest_path)) {
    if(!s$resume)stop("Existing analysis; use resume=TRUE or choose a new output directory.")
    manifest<-readRDS(manifest_path)
    if(!identical(manifest$config,config))stop("Settings changed. Use a new output directory.")
    files<-manifest$source$path
  } else {
    existing<-list.files(out,all.files=TRUE,no..=TRUE)
    if(any(!grepl("^(slurm_[0-9]+\\.(out|err)|\\.run\\.lock|submission_[0-9]+\\.txt)$",existing)))
      stop("Output is not a fresh analysis directory.")
    files<-sem_files(ctx)
    extra<-c(pv$files,if(!is.null(ctx$gene_index))file.path(ctx$results_root,"inputs/genes.csv"))
    code<-file.path(s$code_dir,c("pipeline.R","support/frozen_prior_refit_functions.R","support/slider_em_utils.R"))
    manifest<-list(schema_version=1L,config=config,source=fr_signature(files),
      extra_md5=tools::md5sum(extra),code_md5=tools::md5sum(code),
      packages=sapply(c("mixsqp","ggplot2"),function(p)as.character(packageVersion(p))),
      likelihood="Last saved coordinate likelihood ratios: A_j = fixed_mass + posterior_count_j / actual_saved_prior_j.")
    sem_save(manifest,manifest_path)
  }
  if(!identical(manifest$source,fr_signature(files))||
     !identical(manifest$extra_md5,tools::md5sum(names(manifest$extra_md5)))||
     !identical(manifest$code_md5,tools::md5sum(names(manifest$code_md5)))||
     !identical(manifest$packages,sapply(c("mixsqp","ggplot2"),function(p)as.character(packageVersion(p)))))
    stop("Source files, analysis code or package versions changed; use a new output directory.")
  if(!is.null(pv$identity_audit)&&nrow(pv$identity_audit))
    sem_write(pv$identity_audit,file.path(out,"gene_identity_audit.csv"))
  expected<-if(is.null(ctx$gene_index))NA_integer_ else nrow(ctx$gene_index)
  missing_files<-if(is.null(ctx$gene_index))character() else setdiff(ctx$gene_index$file,basename(files))
  sem_write(data.frame(expected_gene_files=expected,snapshot_gene_files=length(files),
    missing_expected_files=if(is.na(expected))NA_integer_ else length(missing_files)),file.path(out,"snapshot_coverage.csv"))
  if(length(missing_files))message("Snapshot excludes ",length(missing_files)," indexed genes with no source file yet.")
  cache<-file.path(out,"checkpoints/genes");dir.create(cache,recursive=TRUE,showWarnings=FALSE)
  extracted<-vector("list",length(files));errors<-list();fresh<-0L
  for(i in seq_along(files)) {
    dest<-file.path(cache,sprintf("gene_%06d.rds",i))
    if(s$resume&&file.exists(dest)) {
      z<-readRDS(dest)
      if(!identical(z$source,manifest$source[i,,drop=FALSE]))stop("Extraction checkpoint belongs to another source.")
    } else {
      value<-tryCatch(fr_extract_gene(files[i],ctx,s,pv),error=function(e)e)
      z<-list(source=manifest$source[i,,drop=FALSE],value=if(inherits(value,"error"))NULL else value,
        error=if(inherits(value,"error"))conditionMessage(value)else NULL)
      now<-fr_signature(files[i]);old<-manifest$source[i,,drop=FALSE];rownames(old)<-NULL
      if(!identical(now,old))stop("Source changed while being read: ",files[i])
      sem_save(z,dest);fresh<-fresh+1L
    }
    if(!is.null(z$error))errors[[length(errors)+1L]]<-data.frame(file=basename(files[i]),error=z$error)
    else extracted[i]<-list(z$value)
    if(i%%s$publish_every_genes==0L||i==length(files)) {
      sem_write(sem_bind(errors),file.path(out,"errors.csv"))
      sem_save(list(processed=i,total=length(files),newly_read=fresh,n_errors=length(errors),complete=FALSE),file.path(out,"progress.rds"))
      message("Extracted/reused ",i,"/",length(files)," gene files; newly read ",fresh,"; errors ",length(errors))
      gc(FALSE)
    }
  }
  if(length(errors))stop("Invalid/incomplete input files; inspect errors.csv. No priors fitted. Source data were not changed.")
  if(!identical(manifest$source,fr_signature(files))||!identical(manifest$extra_md5,tools::md5sum(names(manifest$extra_md5))))stop("Inputs changed during extraction.")
  audit<-sem_bind(lapply(extracted,`[[`,"audit"));sem_write(audit,file.path(out,"fit_audit.csv"))
  tissues<-sort(unique(audit$tissue))
  if(!length(tissues))stop("No eligible fits.")
  if(!is.null(s$tissues)&&!all(s$tissues%in%audit$tissue))stop("A requested tissue was not present in the source.")
  dir.create(file.path(out,"likelihoods"),showWarnings=FALSE)
  dir.create(file.path(out,"fits"),showWarnings=FALSE)
  all_fits<-prior_rows<-scores<-cohorts<-component_audit<-likelihood_index<-tissue_status<-list();grid<-seq(-1,1,length.out=17)
  for(ti in seq_along(tissues)) {
    tissue<-tissues[ti];parts<-Filter(Negate(is.null),lapply(extracted,function(z)z$tissues[[tissue]]))
    if(!length(parts)) {
      tissue_status[[ti]]<-data.frame(tissue,status="no_eligible_saved_fits",n_fits=0L)
      next
    }
    M<-do.call(rbind,lapply(parts,`[[`,"M"));cd<-sem_bind(lapply(parts,`[[`,"component"))
    gd<-sem_bind(lapply(parts,`[[`,"gene"));old<-sem_bind(lapply(parts,`[[`,"prior"))
    used<-cd[cd$used,,drop=FALSE]
    stopifnot(nrow(M)==nrow(used),!anyDuplicated(gd$gene))
    gm<-fr_masks(gd$neg_log10_p,s);rm<-fr_masks(used$neg_log10_p,s)
    # Always evaluate on the unfiltered extracted population, even if fitting it is disabled.
    eval_rm<-c(list(all_genes=rep(TRUE,nrow(M))),rm[setdiff(names(rm),"all_genes")])
    eval_gm<-c(list(all_genes=rep(TRUE,nrow(gd))),gm[setdiff(names(gm),"all_genes")])
    component_audit[[tissue]]<-cd
    likfile<-sprintf("likelihoods/tissue_%03d.rds",ti)
    sem_save(list(tissue=tissue,grid=grid,M=M,row_metadata=used,genes=gd,source_priors=old,
      baseline_data_loglik=0,definition=manifest$likelihood),file.path(out,likfile))
    likelihood_index[[ti]]<-data.frame(tissue,file=likfile,genes=nrow(gd),components=nrow(M))
    fits<-list()
    for(filter in names(gm)) {
      use<-rm[[filter]];ncomp<-sum(use)
      cohorts[[length(cohorts)+1L]]<-data.frame(tissue,filter,n_genes=sum(gm[[filter]]),n_components=ncomp,
        missing_p_genes=sum(is.na(gd$log_p)),iteration_cap_genes=sum(gd$status[gm[[filter]]]=="iteration_cap"),
        informative_components=if(ncomp)sum(apply(M[use,,drop=FALSE],1,function(v)diff(range(v))/max(v)>1e-10))else 0L)
      if(!ncomp)next
      for(method in c("NPMLE","Unimodal0")) {
        id<-paste(filter,method,sep="__");fitfile<-file.path(out,"fits",sprintf("tissue_%03d_%s.rds",ti,id))
        fit<-if(s$resume&&file.exists(fitfile))readRDS(fitfile)else {
          message("Fitting ",tissue," / ",filter," / ",method," (",ncomp," components)")
          z<-fpr_fit(M[use,,drop=FALSE],grid,method=="Unimodal0",s$zero_pseudocount)
          sem_save(z,fitfile);z
        }
        stopifnot(fit$kkt_gap<1e-6,fit$zero_pseudocount==s$zero_pseudocount)
        fits[[id]]<-fit
        prior_rows[[length(prior_rows)+1L]]<-data.frame(tissue,filter,method,delta=grid,probability=fit$prior,kkt_gap=fit$kkt_gap)
        for(evaluation in names(eval_rm)) {
          ev<-eval_rm[[evaluation]];score<-fr_score(M[ev,,drop=FALSE],fit$prior,s$zero_pseudocount)
          if(evaluation==filter)stopifnot(abs(score["penalized_loglik"]-fit$objective)<1e-5*(1+abs(fit$objective)))
          scores[[length(scores)+1L]]<-data.frame(tissue,estimate_filter=filter,method,evaluation_filter=evaluation,
            n_genes=sum(eval_gm[[evaluation]]),n_genes_with_active_components=length(unique(used$gene[ev])),
            n_components=sum(ev),as.list(score),source_prior_data_score=0)
        }
      }
    }
    all_fits[[tissue]]<-fits
    tissue_status[[ti]]<-data.frame(tissue,status=if(length(fits))"fitted"else"no_active_components_in_requested_filters",n_fits=length(fits))
    sem_write(sem_bind(prior_rows),file.path(out,"refitted_priors.csv"))
    sem_write(sem_bind(scores),file.path(out,"likelihood_scores.csv"))
    sem_write(sem_bind(cohorts),file.path(out,"cohorts.csv"))
    message("Completed tissue ",ti,"/",length(tissues),": ",tissue)
  }
  priors<-sem_bind(prior_rows);score_table<-sem_bind(scores)
  if(!nrow(priors))stop("No active likelihood components in any requested cohort.")
  sem_write(sem_bind(component_audit),file.path(out,"component_audit.csv"))
  sem_write(sem_bind(likelihood_index),file.path(out,"likelihood_index.csv"))
  sem_write(sem_bind(tissue_status),file.path(out,"tissue_status.csv"))
  sem_write(score_table[score_table$evaluation_filter=="all_genes",],file.path(out,"likelihood_scores_all_genes.csv"))
  # Sum log scores across tissues only on the same tissue coverage for every candidate.
  global<-aggregate(cbind(data_loglik,penalized_loglik,n_components)~estimate_filter+method,
    score_table[score_table$evaluation_filter=="all_genes",],sum)
  nt<-aggregate(tissue~estimate_filter+method,score_table[score_table$evaluation_filter=="all_genes",],length)
  names(nt)[3]<-"n_tissues";global<-merge(global,nt,by=c("estimate_filter","method"))
  global$comparable_all_tissues<-global$n_tissues==length(tissues)
  sem_write(global,file.path(out,"overall_likelihood_scores.csv"))
  result<-list(settings=s,metadata=manifest,fits=all_fits,priors=priors,scores=score_table,cohorts=sem_bind(cohorts),
    likelihood_index=sem_bind(likelihood_index),output_dir=out,complete=TRUE)
  sem_save(result,file.path(out,"refit.rds"))
  fr_plot(priors,score_table,s,out)
  sem_save(list(processed=length(files),total=length(files),newly_read=fresh,n_errors=0L,complete=TRUE),file.path(out,"progress.rds"))
  writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
  writeLines(c("COMPLETE",paste("Source:",ctx$results_dir),paste("Output:",out),
    "Scores are frozen last-coordinate log-likelihood ratios, not the full multi-effect marginal likelihood.",
    "Source-prior data-score baseline is zero. Penalty is applied once per tissue, not once per component.",
    "No gene fitting, variance updates, bootstrap or source-prior replacement was performed."),file.path(out,"COMPLETE.txt"))
  message("Finished frozen prior analysis: ",out)
  invisible(result)
}
