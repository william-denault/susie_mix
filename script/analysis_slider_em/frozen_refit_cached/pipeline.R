# Reads ONLY saved compact extractions or explicitly selected tissue matrices.
# The original iteration-001 gene RDS files are never opened or re-fitted.
fc_assemble<-function(s,manifest,out) {
  marker<-file.path(out,"assembly.rds")
  if(file.exists(marker)) {
    done<-readRDS(marker)
    paths<-file.path(out,done$index$file)
    if(!identical(unname(tools::md5sum(paths)),done$matrix_md5))stop("An assembled likelihood file changed.")
    message("Reusing all assembled tissue likelihoods; no extraction checkpoints re-read.")
    return(done$index)
  }
  index<-list();audit<-list();component_audit<-list()
  publish<-function(x,i) {
    fc_validate_matrix(x);rel<-sprintf("likelihoods/tissue_%03d.rds",i)
    # Assembly resumes use an existing valid matrix; no fitting starts until all
    # tissues have been published and the assembly completion marker exists.
    dest<-file.path(out,rel)
    if(file.exists(dest)) {
      existing<-readRDS(dest)
      if(!identical(existing,x))stop("Partially assembled matrix differs from frozen inputs: ",rel)
    } else fc_save(x,dest)
    data.frame(tissue=x$tissue,file=rel,genes=nrow(x$genes),components=nrow(x$M))
  }
  if(s$input_mode=="tissue_matrices") {
    for(i in seq_len(nrow(manifest$inputs)))index[[i]]<-publish(readRDS(manifest$inputs$path[i]),i)
  } else {
    n<-nrow(manifest$inputs);extracted<-vector("list",n)
    for(i in seq_len(n)) {
      z<-readRDS(manifest$inputs$path[i])
      if(!identical(z$source,manifest$source_manifest$source[i,,drop=FALSE]))stop("Checkpoint identity mismatch at index ",i)
      if(!is.null(z$error)||is.null(z$value))stop("Invalid extraction checkpoint ",i,": ",z$error)
      extracted[[i]]<-z$value
      if(i%%1000L==0L||i==n) {
        message("Read compact checkpoints: ",i,"/",n)
        fc_save(list(stage="reading_compact_checkpoints",processed=i,total=n,complete=FALSE),file.path(out,"progress.rds"))
      }
    }
    audit<-fc_bind(lapply(extracted,`[[`,"audit"));fc_write(audit,file.path(out,"fit_audit.csv"))
    tissues<-sort(unique(audit$tissue));status<-list()
    for(ti in seq_along(tissues)) {
      tissue<-tissues[ti];parts<-Filter(Negate(is.null),lapply(extracted,function(z)z$tissues[[tissue]]))
      if(!length(parts)) {
        status[[ti]]<-data.frame(tissue,status="no_eligible_saved_fits");next
      }
      cd<-fc_bind(lapply(parts,`[[`,"component"))
      stopifnot(is.logical(cd$used),!anyNA(cd$used),all(cd$used==(cd$V>0)))
      x<-list(tissue=tissue,grid=seq(-1,1,length.out=17),M=do.call(rbind,lapply(parts,`[[`,"M")),
        row_metadata=cd[cd$used,,drop=FALSE],genes=fc_bind(lapply(parts,`[[`,"gene")),
        source_priors=fc_bind(lapply(parts,`[[`,"prior")),baseline_data_loglik=0,
        definition=manifest$source_manifest$likelihood)
      index[[length(index)+1L]]<-publish(x,ti)
      component_audit[[ti]]<-cd;status[[ti]]<-data.frame(tissue,status="assembled")
      message("Assembled ",tissue,": ",nrow(x$genes)," genes; ",nrow(x$M)," positive-variance components")
      fc_write(fc_bind(index),file.path(out,"likelihood_index.csv"))
      rm(parts,x);gc(FALSE)
    }
    fc_write(fc_bind(component_audit),file.path(out,"component_audit.csv"))
    fc_write(fc_bind(status),file.path(out,"assembly_status.csv"))
  }
  index<-fc_bind(index)
  if(!nrow(index)||anyDuplicated(index$tissue))stop("No unique eligible tissue matrices.")
  if(!identical(manifest$inputs,fc_signature(manifest$inputs$path)))stop("Cached inputs changed during assembly.")
  fc_write(index,file.path(out,"likelihood_index.csv"))
  fc_save(list(index=index,matrix_md5=unname(tools::md5sum(file.path(out,index$file)))),marker)
  message("ALL ",nrow(index)," tissue matrices saved before fitting.")
  index
}
fc_run<-function(s) {
  for(pkg in c("mixsqp","ggplot2"))if(!requireNamespace(pkg,quietly=TRUE))stop("Install ",pkg," in the R analysis library.")
  stopifnot(s$input_mode%in%c("gene_checkpoints","tissue_matrices"),
    length(s$zero_pseudocount)==1L,is.finite(s$zero_pseudocount),s$zero_pseudocount>=0,
    s$zero_pseudocount==floor(s$zero_pseudocount),s$kkt_tol>0,is.finite(s$kkt_tol),
    all(is.finite(s$p_cutoffs)),all(s$p_cutoffs>0&s$p_cutoffs<=1),!anyDuplicated(s$p_cutoffs),
    s$include_unfiltered||length(s$p_cutoffs)>0,is.finite(s$plot_zero_tol),s$plot_zero_tol>0)
  s$project_dir<-normalizePath(s$project_dir,winslash="/",mustWork=TRUE)
  s$cache_dir<-normalizePath(fc_path(s$cache_dir,s$project_dir),winslash="/",mustWork=TRUE)
  parent<-file.path(s$project_dir,"summary_slider_em/frozen_refit_cached")
  dir.create(parent,recursive=TRUE,showWarnings=FALSE)
  if(!nzchar(s$output_dir))s$output_dir<-tempfile(paste0("run_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_"),tmpdir=parent)
  out<-fc_path(s$output_dir,s$project_dir)
  dir.create(out,recursive=TRUE,showWarnings=FALSE);out<-normalizePath(out,winslash="/",mustWork=TRUE)
  if(out==s$cache_dir||startsWith(paste0(out,"/"),paste0(s$cache_dir,"/")))stop("Use a new output directory outside the source cache.")
  # This also protects RStudio against concurrent writers; Slurm additionally
  # holds flock. An abrupt kill leaves this directory: inspect the job before
  # manually removing the EMPTY .writer directory to resume.
  lock<-file.path(out,".writer")
  if(!dir.create(lock,showWarnings=FALSE))stop("Output is locked: ",lock,". If the previous process has stopped, remove this empty directory and resume.")
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  message("CACHED REFIT OUTPUT DIRECTORY: ",out)
  config<-s[setdiff(names(s),c("output_dir","resume","display_plots","code_dir"))]
  code<-file.path(s$code_dir,c("helpers.R","optimizer.R","plots.R","pipeline.R"))
  provenance<-list(code_md5=setNames(unname(tools::md5sum(code)),basename(code)),
    packages=sapply(c("mixsqp","ggplot2"),function(p)as.character(packageVersion(p))))
  manifest_path<-file.path(out,"manifest.rds");source_path<-file.path(s$cache_dir,"manifest.rds")
  if(file.exists(manifest_path)) {
    if(!s$resume)stop("Existing output: use resume=TRUE or a new directory.")
    manifest<-readRDS(manifest_path)
    if(!identical(config,manifest$config)||!identical(provenance,manifest$provenance)||
       !identical(unname(tools::md5sum(source_path)),manifest$source_manifest_md5)||
       !identical(manifest$inputs,fc_signature(manifest$inputs$path)))stop("Settings, code, packages or cached inputs changed; use a new output directory.")
  } else {
    existing<-list.files(out,all.files=TRUE,no..=TRUE)
    if(any(!grepl("^(slurm_[0-9]+\\.(out|err)|\\.run\\.lock|\\.writer|submission_[0-9]+\\.txt)$",existing)))stop("Output directory is not fresh.")
    sm<-readRDS(source_path)
    if(s$input_mode=="gene_checkpoints") {
      stopifnot(is.data.frame(sm$source),nrow(sm$source)>0)
      files<-file.path(s$cache_dir,"checkpoints/genes",sprintf("gene_%06d.rds",seq_len(nrow(sm$source))))
    } else files<-sort(list.files(file.path(s$cache_dir,"likelihoods"),pattern="^tissue_[0-9]+\\.rds$",full.names=TRUE))
    if(!length(files))stop("No cached inputs found. Raw gene fits will not be read.")
    manifest<-list(schema=1L,config=config,provenance=provenance,inputs=fc_signature(files),
      source_manifest=sm,source_manifest_md5=unname(tools::md5sum(source_path)),
      component_selection="All saved positive-variance effect slots; no CS filtering.",
      scope=if(s$input_mode=="gene_checkpoints")"Full extracted snapshot"else"Only available aggregated tissue matrices")
    fc_save(manifest,manifest_path)
    coverage<-file.path(s$cache_dir,"snapshot_coverage.csv")
    if(file.exists(coverage))file.copy(coverage,file.path(out,"snapshot_coverage.csv"))
  }
  index<-fc_assemble(s,manifest,out)
  all_fits<-priors<-scores<-cohorts<-diagnostics<-errors<-list()
  publish<-function(complete=FALSE,processed=0L) {
    pt<-fc_bind(priors);st<-fc_bind(scores);ct<-fc_bind(cohorts);et<-fc_bind(errors)
    fc_write(pt,file.path(out,"refitted_priors.csv"));fc_write(st,file.path(out,"likelihood_scores.csv"))
    fc_write(ct,file.path(out,"cohorts.csv"));fc_write(fc_bind(diagnostics),file.path(out,"optimizer_diagnostics.csv"))
    fc_write(et,file.path(out,"fit_errors.csv"))
    if(nrow(st)) {
      a<-st[st$evaluation_filter=="all_genes",];fc_write(a,file.path(out,"likelihood_scores_all_genes.csv"))
      # Explicit summation preserves -Inf evaluations instead of silently dropping them.
      groups<-split(seq_len(nrow(a)),interaction(a$estimate_filter,a$method,drop=TRUE))
      overall<-fc_bind(lapply(groups,function(ii) {
        d<-a[ii,];data.frame(estimate_filter=d$estimate_filter[1],method=d$method[1],
          data_loglik=sum(d$data_loglik),penalized_loglik=sum(d$penalized_loglik),
          n_components=sum(d$n_components),n_tissues=length(unique(d$tissue)),
          comparable_all_tissues=length(unique(d$tissue))==nrow(index))
      }))
      fc_write(overall,file.path(out,"overall_likelihood_scores.csv"))
    }
    result<-list(settings=s,metadata=manifest,fits=all_fits,priors=pt,scores=st,cohorts=ct,
      likelihood_index=index,errors=et,output_dir=out,complete=complete)
    fc_save(result,file.path(out,"refit.rds"))
    fc_save(list(stage=if(complete)"complete"else"fitting",processed_tissues=processed,total_tissues=nrow(index),
      accepted_fits=length(priors),n_errors=nrow(et),complete=complete),file.path(out,"progress.rds"))
    fc_plot(pt,st,s,out)
    result
  }
  for(ti in seq_len(nrow(index))) {
    x<-readRDS(file.path(out,index$file[ti]));fc_validate_matrix(x)
    M<-x$M;used<-x$row_metadata;gd<-x$genes;tissue<-x$tissue
    gm<-fc_masks(gd$neg_log10_p,s);rm<-fc_masks(used$neg_log10_p,s)
    eval_rm<-c(list(all_genes=rep(TRUE,nrow(M))),rm[setdiff(names(rm),"all_genes")])
    eval_gm<-c(list(all_genes=rep(TRUE,nrow(gd))),gm[setdiff(names(gm),"all_genes")])
    fits<-list()
    for(filter in names(gm)) {
      use<-rm[[filter]];ncomp<-sum(use)
      cohorts[[length(cohorts)+1L]]<-data.frame(tissue,filter,n_genes=sum(gm[[filter]]),n_components=ncomp,
        missing_p_genes=sum(is.na(gd$neg_log10_p)),iteration_cap_genes=sum(gd$status[gm[[filter]]]=="iteration_cap"))
      if(!ncomp)next
      for(method in c("NPMLE","Unimodal0")) {
        id<-paste(filter,method,sep="__");fitfile<-file.path(out,"fits",sprintf("tissue_%03d_%s.rds",ti,id))
        message("Fitting/reusing ",tissue," / ",filter," / ",method,": ",ncomp," components")
        start<-proc.time()["elapsed"]
        fit<-tryCatch({
          z<-if(s$resume&&file.exists(fitfile))readRDS(fitfile)else
            fc_fit(M[use,,drop=FALSE],x$grid,method=="Unimodal0",s$zero_pseudocount,s$kkt_tol)
          stopifnot(z$kkt_gap<s$kkt_tol,z$zero_pseudocount==s$zero_pseudocount,z$n_components==ncomp,
            length(z$prior)==17L,all(is.finite(z$prior)),all(z$prior>=0),abs(sum(z$prior)-1)<1e-10)
          if(method=="Unimodal0")stopifnot(all(diff(z$prior[1:9])>=-1e-10),all(diff(z$prior[9:17])<=1e-10))
          sc<-fc_score(M[use,,drop=FALSE],z$prior,s$zero_pseudocount)
          stopifnot(abs(sc["penalized_loglik"]-z$objective)<1e-6*(1+abs(z$objective)))
          if(!file.exists(fitfile))fc_save(z,fitfile)
          z
        },error=identity)
        elapsed<-unname(proc.time()["elapsed"]-start)
        if(inherits(fit,"error")) {
          errors[[length(errors)+1L]]<-data.frame(tissue,filter,method,error=conditionMessage(fit))
          fc_save(fit,file.path(out,"failed_attempts",basename(fitfile)))
          message("FAILED; continuing other fits: ",conditionMessage(fit));next
        }
        fits[[id]]<-fit
        priors[[length(priors)+1L]]<-data.frame(tissue,filter,method,delta=x$grid,probability=fit$prior,kkt_gap=fit$kkt_gap)
        diagnostics[[length(diagnostics)+1L]]<-data.frame(tissue,filter,method,n_components=ncomp,
          elapsed_seconds=elapsed,kkt_gap=fit$kkt_gap,solver=fit$solver,objective_gap_bound=fit$objective_gap_bound)
        for(evaluation in names(eval_rm)) {
          ev<-eval_rm[[evaluation]];sc<-fc_score(M[ev,,drop=FALSE],fit$prior,s$zero_pseudocount)
          scores[[length(scores)+1L]]<-data.frame(tissue,estimate_filter=filter,method,evaluation_filter=evaluation,
            n_genes=sum(eval_gm[[evaluation]]),n_genes_with_active_components=length(unique(used$gene[ev])),
            n_components=sum(ev),as.list(sc),source_prior_data_score=0)
        }
      }
    }
    all_fits[[tissue]]<-fits
    publish(processed=ti)
    message("Saved fits, scores and plots through tissue ",ti,"/",nrow(index),": ",tissue)
  }
  complete<-length(errors)==0L&&length(priors)>0L
  result<-publish(complete,nrow(index))
  writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
  if(!complete)stop("Some requested fits failed or no components were eligible. Saved successful fits and plots; inspect fit_errors.csv. Resume uses the assembled matrices.")
  fc_atomic(file.path(out,"COMPLETE.txt"),function(p)writeLines(c("COMPLETE",manifest$scope,
    manifest$component_selection,"Scores are frozen conditional log-likelihood ratios, not the full multi-effect marginal likelihood."),p))
  message("COMPLETE: ",out)
  invisible(result)
}
