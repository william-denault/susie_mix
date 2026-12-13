ns_path <- function(x,root) if(grepl("^(/|[A-Za-z]:[/\\\\])",x))x else file.path(root,x)
ns_resolve <- function(s) {
  s$project_dir<-normalizePath(s$project_dir,winslash="/",mustWork=TRUE)
  for(n in c("bootstrap_dir","smooth_root","em_root","output_root","summary_root","baseline_dir"))
    s[[n]]<-ns_path(s[[n]],s$project_dir)
  s$code_dir<-file.path(s$project_dir,"script/analysis_slider_npmle_unimod_reuse100_20261206")
  s$reuse_roots<-vapply(s$reuse_roots,ns_path,character(1),root=s$project_dir,USE.NAMES=FALSE)
  if(s$output_root%in%s$reuse_roots)stop("Reuse source cannot be the destination.")
  s
}
ns_save <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-tempfile(paste0(basename(path),".tmp."),tmpdir=dirname(path));on.exit(unlink(tmp))
  saveRDS(x,tmp,compress="gzip");if(!file.rename(tmp,path))stop("Cannot publish ",path)
}
ns_csv <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-tempfile(tmpdir=dirname(path));on.exit(unlink(tmp))
  write.csv(x,tmp,row.names=FALSE,na="NA");if(!file.rename(tmp,path))stop("Cannot publish ",path)
}
ns_md5 <- function(path) unname(tools::md5sum(path))
ns_code <- function(s) {
  paths<-sort(list.files(s$code_dir,pattern="\\.(R|py|sh)$",recursive=TRUE,full.names=TRUE))
  paths<-paths[!grepl("/tests/",paths)]
  setNames(ns_md5(paths),substring(paths,nchar(s$code_dir)+2L))
}
ns_load_environment <- function(s,analysis=FALSE) {
  cache<-readLines(file.path(s$smooth_root,"CACHE_ROOT"),warn=FALSE)
  stopifnot(length(cache)==1L)
  ready<-readRDS(file.path(cache,"inputs/READY.rds"))
  # Preserve the original expression-cache data.table before adding private libraries.
  loadNamespace("data.table")
  if(as.character(getNamespaceVersion("data.table"))!=ready$data_table_version)
    stop("data.table differs from the expression cache. Use the original R/4.2.0 module environment.")
  lib<-Sys.getenv("SLIDER_R_LIBRARY","")
  if(!nzchar(lib))lib<-readLines(file.path(s$smooth_root,"environment/library.path"),warn=FALSE)
  stopifnot(length(lib)==1L,dir.exists(lib))
  .libPaths(c(lib,.libPaths()));loadNamespace("susieRSlidePrior")
  old<-readRDS(file.path(s$smooth_root,"model.rds"))
  if(as.character(getNamespaceVersion("susieRSlidePrior"))!=old$slider_version)
    stop("Slider package version differs from the saved Smooth scan.")
  if(analysis) {
    alib<-Sys.getenv("SUSIE_ANALYSIS_R_LIBRARY",file.path(Sys.getenv("HOME"),"R/frozen_slider_001_R42"))
    .libPaths(c(alib,.libPaths()))
    for(p in c("ggplot2","gridExtra","matrixStats"))if(!requireNamespace(p,quietly=TRUE))stop("Missing analysis package: ",p)
  }
  data.table::setDTthreads(1L)
  list(slider=as.character(getNamespaceVersion("susieRSlidePrior")),
       slider_path=normalizePath(getNamespaceInfo("susieRSlidePrior","path"),winslash="/"),
       data_table=as.character(getNamespaceVersion("data.table")),R=as.character(getRversion()))
}
ns_model <- function(s,check_code=TRUE) {
  m<-readRDS(file.path(s$output_root,"manifest.rds"))
  if(!identical(m$config,s))stop("Scan settings changed; restore them before resuming this run.")
  if(check_code&&!identical(m$code,ns_code(s)))stop("Bundle code changed after initialization; use the original frozen bundle.")
  m
}
ns_prior_means <- function(source,tissues,require_complete=TRUE) {
  r<-readRDS(file.path(source,"results.rds"))
  if(require_complete&&!isTRUE(r$complete))stop("Source bootstrap is incomplete; finish it before freezing scan priors.")
  idx<-r$selected$index
  if(!is.data.frame(idx)||anyDuplicated(idx$tissue)||!setequal(idx$tissue,tissues))
    stop("The bootstrap must contain every scan tissue exactly once; no fallback prior is used.")
  means<-list(npmle=list(),unimodal=list());audit<-list();files<-character()
  for(tissue in tissues) {
    id<-idx$tissue_id[match(tissue,idx$tissue)]
    path<-file.path(source,"bootstrap",sprintf("tissue_%03d",id),"bootstrap_result.rds")
    b<-readRDS(path);files<-c(files,path)
    stopifnot(identical(b$tissue,tissue),isTRUE(all.equal(b$grid,seq(-1,1,length.out=17))))
    if(require_complete&&!isTRUE(b$complete))stop("Incomplete bootstrap for ",tissue)
    for(key in names(means)) {
      method<-if(key=="npmle")"NPMLE"else"Unimodal0"
      w<-b$weights[[method]];ok<-b$accepted[[method]]
      if(!is.matrix(w)||ncol(w)!=17L||!is.logical(ok)||length(ok)!=nrow(w)||anyNA(ok)||!any(ok))stop("Invalid bootstrap weights: ",tissue)
      if(require_complete&&!all(ok))stop("Failed bootstrap fits remain for ",tissue)
      z<-w[ok,,drop=FALSE]
      stopifnot(all(is.finite(z)),all(z>=0),max(abs(rowSums(z)-1))<1e-8)
      if(key=="unimodal")stopifnot(all(apply(z,1,function(v)all(diff(v[1:9])>=-1e-10)&&all(diff(v[9:17])<=1e-10))))
      p<-colMeans(z);p<-p/sum(p)
      reported<-b$summary[b$summary$method==method,,drop=FALSE]
      reported<-reported[order(reported$delta),,drop=FALSE]
      stopifnot(nrow(reported)==17L,max(abs(reported$bootstrap_mean-p))<1e-10,p[9]>0)
      means[[key]][[tissue]]<-data.frame(tissue,as.list(setNames(p,sprintf("w_%02d",1:17))),check.names=FALSE)
      audit[[length(audit)+1L]]<-data.frame(tissue,method=key,n_accepted=sum(ok),n_attempted=nrow(w),
        n_training_genes=b$n_genes,n_training_cs=b$n_original_components,
        minimum_prior=min(p),p_zero=p[9],source_file=path,source_md5=ns_md5(path))
    }
  }
  list(priors=lapply(means,function(z)do.call(rbind,z)),audit=do.call(rbind,audit),
       source_md5=setNames(ns_md5(c(file.path(source,"results.rds"),files)),c("results.rds",basename(dirname(files)))))
}
ns_receipt_path <- function(s,method,index) file.path(s$output_root,method,"receipts",sprintf("gene_%06d.rds",index))
ns_fit_path <- function(s,method,index) file.path(s$output_root,method,"iteration_001/results",sprintf("gene_%06d.rds",index))
ns_done <- function(s,m,method,index,hash=FALSE) {
  rp<-ns_receipt_path(s,method,index);fp<-ns_fit_path(s,method,index)
  if(!file.exists(rp)||!file.exists(fp))return(FALSE)
  r<-tryCatch(readRDS(rp),error=function(e)NULL)
  valid<-!is.null(r)&&identical(r$run_id,m$run_id)&&identical(r$method,method)&&r$index==index&&
    r$gene==m$genes$gene[match(index,m$genes$index)]&&isTRUE(r$complete)
  if(!valid)return(FALSE)
  fi<-file.info(fp)
  valid<-identical(r$size,unname(fi$size))&&identical(r$mtime,unname(as.numeric(fi$mtime)))
  if(hash)valid<-valid&&identical(r$md5,ns_md5(fp))
  isTRUE(valid)
}
ns_scheduler_receipt <- function(s,m,method,index) {
  if(!ns_done(s,m,method,index))stop("Cannot publish a scheduler receipt for an unfinished fit.")
  fp<-ns_fit_path(s,method,index);rp<-ns_receipt_path(s,method,index)
  f<-file.info(fp);r<-file.info(rp)
  ns_csv(data.frame(run_id=m$run_id,method=method,index=index,gene=m$genes$gene[match(index,m$genes$index)],
    complete=TRUE,result_size=f$size,result_mtime=as.numeric(f$mtime),
    receipt_size=r$size,receipt_mtime=as.numeric(r$mtime)),sub("[.]rds$",".csv",rp))
}
ns_scheduler_inventory <- function(s) {
  m<-ns_model(s);rows<-list()
  for(i in m$genes$index)for(method in c("npmle","unimodal")) {
    done<-ns_done(s,m,method,i)
    rows[[length(rows)+1L]]<-data.frame(key=sprintf("%s:%06d",method,i),index=i,method=method,
      gene=m$genes$gene[match(i,m$genes$index)],complete=done)
  }
  ns_csv(do.call(rbind,rows),file.path(s$output_root,"scheduler/tasks.csv"))
  ns_csv(data.frame(run_id=m$run_id,n_genes=nrow(m$genes),n_tasks=length(rows)),file.path(s$output_root,"scheduler/config.csv"))
  invisible(TRUE)
}
