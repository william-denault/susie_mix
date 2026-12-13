# Reuse only completed gene/method results. Source trees are always read-only.
ns_reuse_source <- function(root,m) {
  path<-file.path(root,"manifest.rds");old<-readRDS(path)
  strip_controls<-function(x){x[c("tol","max_iter")]<-NULL;x}
  fields<-c("environment","genes","tissues","cache","ready","priors","proof")
  for(field in fields)if(!identical(old[[field]],m[[field]]))
    stop("Reuse source differs in ",field,": ",root)
  if(!identical(strip_controls(old$settings),strip_controls(m$settings)))
    stop("Reuse source has different model/QC settings: ",root)
  stopifnot(is.character(old$run_id),length(old$run_id)==1L,
    length(old$settings$tol)==1L,is.finite(old$settings$tol),old$settings$tol>0,
    length(old$settings$max_iter)==1L,is.finite(old$settings$max_iter),old$settings$max_iter>=1)
  list(root=root,model=old,manifest_md5=ns_md5(path))
}

ns_reuse_validate <- function(source,m,method,index) {
  old<-source$model;root<-source$root;src<-list(output_root=root)
  fp<-ns_fit_path(src,method,index);rp<-ns_receipt_path(src,method,index)
  if(!file.exists(fp))return(list(status="missing",reason="No result file"))
  if(!file.exists(rp))return(list(status="unverified",reason="No completion receipt"))
  if(!ns_done(src,old,method,index,hash=TRUE))
    return(list(status="invalid",reason="Completion receipt identity/size/mtime/hash mismatch"))
  z<-readRDS(fp);r<-readRDS(rp)
  stopifnot(isTRUE(z$complete),identical(z$run_id,old$run_id),z$method==method,
    z$index==index,z$gene==m$genes$gene[match(index,m$genes$index)],
    identical(z$settings,old$settings),identical(z$fit_policy,"fixed_bootstrap_mean_cold_start"),
    !anyDuplicated(names(z$tissues)),setequal(names(z$tissues),m$tissues),
    identical(z$input_md5,ns_md5(file.path(m$cache,"inputs/genes",sprintf("gene_%06d.rds",index)))),
    identical(z$prior_md5,ns_md5(file.path(root,method,"priors.csv"))))
  allowed<-c("too_few_samples","zero_phenotype_variance","no_snps_after_global_qc",
    "no_snps_after_tissue_qc","expression_missing","annotation_missing","ambiguous_recovery_annotation")
  for(tissue in m$tissues) {
    v<-z$tissues[[tissue]];f<-v$fit_slide_prior
    if(v$status%in%c("ok","iteration_cap")) {
      stopifnot(!is.null(f),identical(isTRUE(f$converged),v$status=="ok"),
        length(f$niter)==1L,is.finite(f$niter),f$niter>=1,f$niter<=z$settings$max_iter,
        length(v$sample_ids)==v$n,!anyDuplicated(v$sample_ids),length(v$snps)==v$n_snps,!anyDuplicated(v$snps))
      ns_validate_fit(f,spe_prior(m$priors[[method]],tissue),v$snps)
    } else stopifnot(v$status%in%allowed,is.null(f))
  }
  list(status="reused",reason="Validated complete gene and receipt",path=fp,receipt=rp,
    md5=r$md5,audit=ns_gene_audit(z,m,origin="reused",source_path=fp))
}

ns_reuse_copy <- function(accepted,s,m,method,index,source) {
  dest<-ns_fit_path(s,method,index)
  if(file.exists(dest)) {
    if(!identical(ns_md5(dest),accepted$md5))stop("Refusing to overwrite a different checkpoint: ",dest)
  } else {
    dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
    tmp<-tempfile("reuse_",tmpdir=dirname(dest));on.exit(if(file.exists(tmp))unlink(tmp),add=TRUE)
    if(!file.copy(accepted$path,tmp)||!identical(ns_md5(tmp),accepted$md5))
      stop("Reuse copy failed or source changed during copy: ",accepted$path)
    if(!file.rename(tmp,dest))stop("Cannot publish reused result: ",dest)
  }
  # A copied result without its receipt is recovered on the next preparation.
  hook<-getOption("ns_reuse_after_copy");if(is.function(hook))hook(dest)
  fi<-file.info(dest)
  ns_save(list(run_id=m$run_id,index=as.integer(index),gene=m$genes$gene[match(index,m$genes$index)],
    method=method,complete=TRUE,md5=accepted$md5,size=unname(fi$size),mtime=unname(as.numeric(fi$mtime)),
    audit=accepted$audit,reused_from=list(root=source$root,run_id=source$model$run_id,
      manifest_md5=source$manifest_md5,result_path=accepted$path,result_md5=accepted$md5,
      receipt_path=accepted$receipt,receipt_md5=ns_md5(accepted$receipt))),ns_receipt_path(s,method,index))
  ns_scheduler_receipt(s,m,method,index)
}

ns_reuse_completed <- function(s,m) {
  if(!length(s$reuse_roots))return(invisible(TRUE))
  marker<-file.path(s$output_root,"REUSE_COMPLETE.rds")
  if(file.exists(marker)) {
    z<-readRDS(marker);stopifnot(identical(z$run_id,m$run_id),isTRUE(z$complete));return(invisible(TRUE))
  }
  available<-s$reuse_roots[file.exists(file.path(s$reuse_roots,"manifest.rds"))]
  if(!length(available))stop("No reuse source manifest found. Expected: ",paste(s$reuse_roots,collapse=", "))
  sources<-lapply(available,ns_reuse_source,m=m)
  proof<-lapply(sources,function(x)list(root=x$root,manifest_md5=x$manifest_md5,run_id=x$model$run_id,settings=x$model$settings))
  proof_path<-file.path(s$output_root,"reuse_sources.rds")
  if(file.exists(proof_path)) {
    if(!identical(readRDS(proof_path),proof))stop("Reuse source manifests changed during interrupted preparation.")
  } else ns_save(proof,proof_path)
  rows<-list();scanned<-reused<-0L;total<-2L*nrow(m$genes)
  for(index in m$genes$index)for(method in c("npmle","unimodal")) {
    scanned<-scanned+1L;origin<-NA_character_;detail<-character();status<-"missing"
    if(ns_done(s,m,method,index,hash=TRUE)) {
      r<-readRDS(ns_receipt_path(s,method,index));status<-if(!is.null(r$reused_from))"reused"else"already_complete"
      if(status=="reused")origin<-r$reused_from$result_path
    } else for(source in sources) {
      accepted<-tryCatch(ns_reuse_validate(source,m,method,index),error=function(e)
        list(status="invalid",reason=conditionMessage(e)))
      if(accepted$status=="reused") {
        ns_reuse_copy(accepted,s,m,method,index,source)
        status<-"reused";origin<-accepted$path;break
      }
      detail<-c(detail,paste(source$root,accepted$status,accepted$reason,sep=": "))
      if(accepted$status!="missing")status<-accepted$status
    }
    if(status=="reused")reused<-reused+1L
    rows[[scanned]]<-data.frame(method,index,gene=m$genes$gene[match(index,m$genes$index)],
      status,source_path=origin,detail=paste(detail,collapse=" | "),stringsAsFactors=FALSE)
    if(scanned%%100L==0L||scanned==total)ns_csv(data.frame(scanned,total,reused,
      updated=format(Sys.time(),tz="UTC",usetz=TRUE)),file.path(s$output_root,"reuse_progress.csv"))
  }
  audit<-do.call(rbind,rows);ns_csv(audit,file.path(s$output_root,"reuse_audit.csv"))
  ns_save(list(run_id=m$run_id,complete=TRUE,reused=reused,total=total,checked_at=Sys.time()),marker)
  message("REUSE COMPLETE: ",reused," completed gene/method fits retained; ",total-reused," left for inventory.")
  invisible(TRUE)
}
