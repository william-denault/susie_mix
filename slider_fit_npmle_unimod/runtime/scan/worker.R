ns_validate_fit <- function(fit,prior,snps) {
  spe_fit_counts(fit,prior,require_converged=FALSE)
  if(!identical(colnames(fit$alpha),snps)||!length(fit$elbo)||any(!is.finite(fit$elbo))||
     length(fit$sigma2)!=1L||!is.finite(fit$sigma2)||fit$sigma2<=0)stop("Invalid saved fit or SNP identities.")
  invisible(TRUE)
}
ns_gene_audit <- function(z,m,origin="new",source_path=NA_character_) {
  do.call(rbind,lapply(m$tissues,function(tissue) {
    v<-z$tissues[[tissue]];f<-v$fit_slide_prior
    if(!is.null(f))ns_validate_fit(f,spe_prior(m$priors[[z$method]],tissue),v$snps)
    data.frame(index=z$index,gene=z$gene,method=z$method,tissue,status=v$status,n=v$n,n_snps=v$n_snps,
      converged=if(is.null(f))NA else isTRUE(f$converged),niter=if(is.null(f))NA else f$niter,
      elbo=if(is.null(f))NA_real_ else tail(f$elbo,1),
      fit_origin=origin,fit_tol=z$settings$tol,fit_max_iter=z$settings$max_iter,
      source_run_id=z$run_id,source_path=source_path,stringsAsFactors=FALSE)
  }))
}
ns_gene <- function(s,m,index,scratch,fit_fun=susieRSlidePrior::susie,extractor=em_extract,
                    methods=c("npmle","unimodal")) {
  stopifnot(length(methods)>0L,!anyDuplicated(methods),all(methods%in%c("npmle","unimodal")))
  j<-match(index,m$genes$index);stopifnot(!is.na(j))
  done<-setNames(vapply(methods,function(k)ns_done(s,m,k,index),logical(1)),methods)
  if(all(done))return(invisible(TRUE))
  inputfile<-file.path(m$cache,"inputs/genes",sprintf("gene_%06d.rds",index))
  fi<-file.info(inputfile);expected<-m$proof$gene_files[j,]
  stopifnot(fi$size==expected$size,as.numeric(fi$mtime)==expected$mtime)
  input<-readRDS(inputfile);meta<-input$metadata
  stopifnot(meta$index==index,meta$gene==m$genes$gene[j])
  cp<-list()
  for(method in methods[!done]) {
    path<-ns_fit_path(s,method,index);prior_md5<-ns_md5(file.path(s$output_root,method,"priors.csv"))
    cp[[method]]<-if(file.exists(path))readRDS(path)else list(run_id=m$run_id,method=method,index=as.integer(index),gene=meta$gene,
      iteration=1L,stage=1L,batch=NA_integer_,input_md5=ns_md5(inputfile),prior_md5=prior_md5,
      settings=m$settings,fit_policy="fixed_bootstrap_mean_cold_start",tissues=list(),complete=FALSE)
    z<-cp[[method]]
    if(!identical(z$run_id,m$run_id)||z$method!=method||z$index!=index||z$gene!=meta$gene||
       !identical(z$settings,m$settings)||z$input_md5!=ns_md5(inputfile)||z$prior_md5!=prior_md5)
      stop("Foreign/incompatible gene checkpoint: ",path)
  }
  geno<-cov<-NULL
  for(tissue in m$tissues) {
    needed<-methods[!done & vapply(methods,function(k) {
      z<-cp[[k]]$tissues[[tissue]];is.null(z)||z$status=="fit_error"
    },logical(1))]
    if(!length(needed))next
    status<-meta$status;n<-NA_integer_;ids<-snps<-character();pheno<-NULL;X<-NULL
    if(status=="ready") {
      if(is.null(geno)) {
        ex<-extractor(meta,m$ready,m$settings,scratch);geno<-ex$X
        covfile<-file.path(m$cache,"inputs/covariates.rds")
        if(ns_md5(covfile)!=m$proof$covariates)stop("Cached covariates changed.")
        cov<-readRDS(covfile);stopifnot(identical(as.character(cov$SAMPID),input$sample_ids));cov$count<-input$count
        for(k in methods[!done])cp[[k]]$genotype_qc<-ex$audit
      }
      if(!ncol(geno))status<-"no_snps_after_global_qc" else {
        pheno<-ia_pheno(cov[cov$SMTS==tissue,,drop=FALSE],rownames(geno),m$settings$min_samples)
        status<-pheno$status;n<-pheno$n
        if(status=="ok") {
          ids<-pheno$ids;X<-geno[ids,,drop=FALSE];sx<-colSums(X)
          keep<-sx>=m$settings$min_n_rec & colSums(X*X)-sx*sx/nrow(X)>0
          X<-X[,keep,drop=FALSE];snps<-colnames(X)
          if(!ncol(X))status<-"no_snps_after_tissue_qc"
        }
      }
    }
    for(method in needed) {
      saved<-list(status=status,sample_ids=ids,snps=snps,n=n,n_snps=length(snps))
      if(status=="ok") {
        p<-spe_prior(m$priors[[method]],tissue);set.seed(m$settings$seed)
        fit<-tryCatch({
          f<-em_fit(X,pheno$y,p,m$settings,warm=NULL,fit_fun=fit_fun)
          ns_validate_fit(f,p,snps);f
        },error=identity)
        if(inherits(fit,"error")) {
          saved$status<-"fit_error";saved$error<-conditionMessage(fit)
        } else {
          saved$status<-if(isTRUE(fit$converged))"ok"else"iteration_cap"
          saved$fit_slide_prior<-fit;saved$em_warm_started<-FALSE
          saved$mean_read<-pheno$mean_read;saved$median_read<-pheno$median_read
          r<-as.numeric(cor(X,pheno$y));stat<-abs(r)*sqrt((n-2)/pmax(0,1-r*r))
          saved$min_pv<-min(2*pt(stat,df=n-2,lower.tail=FALSE))
        }
      }
      cp[[method]]$tissues[[tissue]]<-saved
      ns_save(cp[[method]],ns_fit_path(s,method,index))
      message("gene=",index," ",meta$gene," / ",tissue," / ",method," / ",saved$status)
    }
  }
  success<-TRUE
  allowed<-c("ok","iteration_cap","too_few_samples","zero_phenotype_variance","no_snps_after_global_qc",
    "no_snps_after_tissue_qc","expression_missing","annotation_missing","ambiguous_recovery_annotation")
  for(method in methods[!done]) {
    z<-cp[[method]]
    if(!setequal(names(z$tissues),m$tissues))stop("Incomplete tissue coverage.")
    z$tissues<-z$tissues[m$tissues]
    if(any(vapply(z$tissues,function(x)x$status=="fit_error",logical(1)))){success<-FALSE;next}
    if(any(!vapply(z$tissues,function(x)x$status%in%allowed,logical(1))))stop("Unexpected QC status.")
    audit<-ns_gene_audit(z,m)
    z$complete<-TRUE;path<-ns_fit_path(s,method,index);ns_save(z,path);fi<-file.info(path)
    ns_save(list(run_id=m$run_id,index=as.integer(index),gene=meta$gene,method=method,complete=TRUE,
      md5=ns_md5(path),size=unname(fi$size),mtime=unname(as.numeric(fi$mtime)),audit=audit),ns_receipt_path(s,method,index))
  }
  invisible(success)
}
ns_single_worker <- function(s,method,index,scratch) {
  s<-ns_resolve(s);m<-ns_model(s)
  stopifnot(length(method)==1L,method%in%c("npmle","unimodal"),index%in%m$genes$index)
  # Completed results are checked before loading the fitter or extracting data.
  if(!ns_done(s,m,method,index)) {
    env<-ns_load_environment(s)
    if(!identical(env,m$environment))stop("Worker environment differs from preparation.")
    dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
    if(!isTRUE(ns_gene(s,m,index,scratch,methods=method)))stop("Some tissue fits failed; completed tissues are saved for retry.")
  }
  ns_scheduler_receipt(s,m,method,index)
  message("Completed ",method," / gene ",index,"; no other gene or method was fitted in this job.")
}
ns_worker <- function(s,worker,n_workers,scratch) {
  s<-ns_resolve(s);m<-ns_model(s);env<-ns_load_environment(s)
  if(!identical(env,m$environment))stop("Worker environment differs from preparation.")
  stopifnot(worker>=1L,worker<=n_workers,n_workers>=1L)
  dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
  # Striding covers the final partial group: gene 18263 cannot be truncated.
  indices<-m$genes$index[(seq_len(nrow(m$genes))-1L)%%n_workers==worker-1L]
  failed<-list();start<-proc.time()["elapsed"]
  for(index in indices) {
    if(proc.time()["elapsed"]-start>21.5*3600)stop("Worker reached checkpoint boundary before time limit; resubmit to resume remaining genes.")
    ans<-tryCatch(ns_gene(s,m,index,scratch),error=identity)
    if(inherits(ans,"error")||!isTRUE(ans)) {
      msg<-if(inherits(ans,"error"))conditionMessage(ans)else"One or more tissue fits failed."
      failed[[length(failed)+1L]]<-data.frame(index,error=msg);message("FAILED ",index,": ",msg)
    }
    ns_csv(if(length(failed))do.call(rbind,failed)else data.frame(index=integer(),error=character()),
      file.path(s$output_root,"logs",sprintf("worker_%03d_errors.csv",worker)))
    gc(FALSE)
  }
  if(length(failed))stop(length(failed)," gene(s) need retry; accepted tissue fits are preserved.")
  message("Worker ",worker," completed ",length(indices)," genes for both priors.")
}
ns_check_complete <- function(s,hash=FALSE) {
  m<-ns_model(s);audit<-list();missing<-list()
  for(method in c("npmle","unimodal"))for(i in m$genes$index) {
    if(ns_done(s,m,method,i,hash))audit[[length(audit)+1L]]<-readRDS(ns_receipt_path(s,method,i))$audit else
      missing[[length(missing)+1L]]<-data.frame(method,index=i)
  }
  ns_csv(if(length(missing))do.call(rbind,missing)else data.frame(method=character(),index=integer()),file.path(s$output_root,"missing_genes.csv"))
  if(length(missing))stop(length(missing)," method/gene results remain incomplete. See missing_genes.csv; resubmit the same bundle.")
  a<-do.call(rbind,audit);ns_csv(a,file.path(s$output_root,"fit_audit.csv"))
  provenance<-unique(a[,c("method","index","gene","fit_origin","fit_tol","fit_max_iter","source_run_id","source_path")])
  ns_csv(provenance,file.path(s$output_root,"fit_provenance.csv"))
  ns_csv(provenance,file.path(s$summary_root,"fit_provenance.csv"))
  stopifnot(nrow(a)==2L*nrow(m$genes)*length(m$tissues))
  ns_save(list(complete=TRUE,run_id=m$run_id,n_genes=nrow(m$genes),n_tissues=length(m$tissues),
    status_counts=as.data.frame(table(a$method,a$status)),checked_at=Sys.time()),file.path(s$output_root,"SCAN_COMPLETE.rds"))
  ns_csv(data.frame(run_id=m$run_id,job_id=Sys.getenv("SLURM_JOB_ID"),complete=TRUE,n_genes=nrow(m$genes)),
    file.path(s$output_root,"scheduler/check_complete.csv"))
  invisible(TRUE)
}
