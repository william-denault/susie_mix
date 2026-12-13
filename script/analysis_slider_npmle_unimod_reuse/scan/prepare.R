ns_validate_frozen_prior <- function(p,tissues,method) {
  weights<-sprintf("w_%02d",1:17)
  if(!is.data.frame(p)||!all(c("tissue",weights)%in%names(p))||
     !identical(as.character(p$tissue),tissues)||anyDuplicated(p$tissue)||
     !all(vapply(p[weights],is.numeric,logical(1))))stop("Invalid frozen prior table: ",method)
  w<-as.matrix(p[weights])
  if(any(!is.finite(w))||any(w<0)||any(abs(rowSums(w)-1)>1e-8)||any(w[,9]<=0))
    stop("Invalid frozen prior weights: ",method)
  if(method=="unimodal"&&!all(apply(w,1,function(v)
    all(diff(v[1:9])>=-1e-10)&&all(diff(v[9:17])<=1e-10))))
    stop("Frozen unimodal prior does not have its mode at zero.")
  invisible(TRUE)
}

ns_frozen_scan_priors <- function(s,current) {
  available<-s$reuse_roots[file.exists(file.path(s$reuse_roots,"manifest.rds"))]
  if(!length(available))stop("No frozen scan manifest found in reuse_roots: ",paste(s$reuse_roots,collapse=", "))
  root<-available[1];path<-file.path(root,"manifest.rds");saved<-readRDS(path)
  for(field in c("environment","genes","tissues","cache","ready"))
    if(!identical(saved[[field]],current[[field]]))stop("Frozen prior source differs in ",field,": ",root)
  strip_controls<-function(x){x[c("tol","max_iter")]<-NULL;x}
  if(!identical(strip_controls(saved$settings),strip_controls(current$settings)))
    stop("Frozen prior source has different model/QC settings: ",root)
  input_proof<-saved$proof;input_proof$boot<-NULL
  if(!identical(input_proof,current$proof))stop("Frozen prior source has different cached input proof: ",root)
  if(!is.character(saved$run_id)||length(saved$run_id)!=1L||
     !setequal(names(saved$priors),c("npmle","unimodal"))||!length(saved$proof$boot))
    stop("Frozen scan manifest lacks prior provenance: ",path)
  audit<-list();csv_hashes<-character();manifest_md5<-ns_md5(path);weights<-sprintf("w_%02d",1:17)
  for(method in c("npmle","unimodal")) {
    p<-saved$priors[[method]];ns_validate_frozen_prior(p,current$tissues,method)
    csv<-file.path(root,method,"priors.csv")
    disk<-read.csv(csv,stringsAsFactors=FALSE);ns_validate_frozen_prior(disk,current$tissues,method)
    if(!isTRUE(all.equal(as.matrix(p[weights]),as.matrix(disk[weights]),tolerance=1e-12,check.attributes=FALSE)))
      stop("Saved prior CSV disagrees with its frozen scan manifest: ",csv)
    csv_hashes[method]<-ns_md5(csv)
    audit[[method]]<-data.frame(tissue=current$tissues,method,prior_source="frozen_scan_manifest",
      source_manifest=path,source_manifest_md5=manifest_md5,source_run_id=saved$run_id,
      source_prior_csv=csv,source_prior_csv_md5=unname(csv_hashes[method]),
      minimum_prior=apply(as.matrix(p[weights]),1,min),p_zero=p$w_09,stringsAsFactors=FALSE)
  }
  message("Using exact frozen priors from ",path,"; raw bootstrap files are not read.")
  # Keep full-precision saved vectors, zeros and historical bootstrap hashes.
  # Never re-normalize or recompute means from the mutable bootstrap source.
  list(priors=saved$priors,audit=do.call(rbind,audit),source_md5=saved$proof$boot,
    frozen_source=list(manifest=path,manifest_md5=manifest_md5,run_id=saved$run_id,prior_csv_md5=csv_hashes))
}

ns_prepare <- function(s,environment=ns_load_environment) {
  s<-ns_resolve(s);env<-environment(s)
  # Fail on missing analysis dependencies before allocating the full scan.
  environment(s,analysis=TRUE)
  for(path in c(s$baseline_dir,file.path(s$smooth_root,"iteration_001/results"),
               file.path(s$em_root,sprintf("iteration_%03d",s$em_iteration),"results")))
    if(!dir.exists(path)||!length(list.files(path,pattern="[.]rds$")))
      stop("Missing saved comparison inputs: ",path,". Adjust scan/settings.R before starting.")
  old<-readRDS(file.path(s$smooth_root,"model.rds"))
  cache<-readLines(file.path(s$smooth_root,"CACHE_ROOT"),warn=FALSE)
  stopifnot(length(cache)==1L,dir.exists(cache))
  ready<-readRDS(file.path(cache,"inputs/READY.rds"))
  genes<-read.csv(file.path(cache,"inputs/genes.csv"),stringsAsFactors=FALSE,colClasses=c(chromosome="character"))
  stopifnot(nrow(genes)==s$expected_genes,ready$n_genes==s$expected_genes,
    !anyNA(genes$index),!anyDuplicated(genes$index),!anyDuplicated(genes$gene),
    setequal(genes$index,seq_len(s$expected_genes)),length(ready$tissues)==s$expected_tissues,
    identical(ready$tissues,old$tissues))
  genes<-genes[order(genes$index),,drop=FALSE];rownames(genes)<-NULL
  if(!identical(genes$gene,old$genes$gene[match(genes$index,old$genes$index)]))stop("Smooth and cache gene manifests differ.")
  inputfiles<-file.path(cache,"inputs/genes",sprintf("gene_%06d.rds",genes$index))
  if(any(!file.exists(inputfiles)))stop("Missing expression caches: ",paste(genes$index[!file.exists(inputfiles)],collapse=","))
  settings<-old$settings;settings$L<-10L;settings$max_iter<-s$max_iter;settings$tol<-s$tol;settings$seed<-s$seed
  stopifnot(identical(settings$delta_grid,seq(-1,1,length.out=17)),settings$min_abs_corr==.5)
  cache_info<-file.info(inputfiles)
  proof<-list(source_model=ns_md5(file.path(s$smooth_root,"model.rds")),
    ready=ns_md5(file.path(cache,"inputs/READY.rds")),covariates=ns_md5(file.path(cache,"inputs/covariates.rds")),
    gene_files=data.frame(index=genes$index,size=cache_info$size,mtime=as.numeric(cache_info$mtime)))
  current<-list(environment=env,genes=genes,tissues=ready$tissues,cache=cache,ready=ready,settings=settings,proof=proof)
  # A migrated run owns its frozen priors and completed copies. Historical source
  # paths remain provenance only; resuming must not reopen a mutable bootstrap.
  dest<-file.path(s$output_root,"manifest.rds")
  if(file.exists(dest)) {
    saved<-readRDS(dest)
    if(!is.null(saved$migration)) {
      saved<-ns_model(s)
      for(field in c("environment","genes","tissues","cache","ready","settings"))
        if(!identical(saved[[field]],current[[field]]))stop("Migrated scan differs in ",field)
      input_proof<-saved$proof;input_proof$boot<-NULL
      if(!identical(input_proof,proof))stop("Migrated scan cached input proof changed.")
      ns_validate_owned_priors(s,saved)
      message("Resuming migrated run using its own frozen priors and receipts.")
      return(invisible(saved))
    }
  }
  imported<-if(length(s$reuse_roots))ns_frozen_scan_priors(s,current) else
    ns_prior_means(s$bootstrap_dir,ready$tissues,s$require_complete_bootstrap)
  proof$boot<-imported$source_md5
  candidate<-list(config=s,environment=env,code=ns_code(s),genes=genes,tissues=ready$tissues,
    cache=cache,ready=ready,settings=settings,priors=imported$priors,proof=proof,prior_source=imported$frozen_source)
  dest<-file.path(s$output_root,"manifest.rds")
  if(file.exists(dest)) {
    m<-readRDS(dest);same<-m;same$run_id<-NULL
    if(!identical(same,candidate))stop("Existing scan inputs/code/settings differ. No results overwritten.")
    ns_reuse_completed(s,m)
    message("Prepared run already exists; resuming its fixed priors.");return(invisible(m))
  }
  if(any(vapply(c("npmle","unimodal"),function(k)length(list.files(file.path(s$output_root,k,"iteration_001/results")))>0,logical(1))))
    stop("Results exist without a valid run manifest; refusing to replace priors.")
  candidate$run_id<-paste0(format(Sys.time(),"%Y%m%dT%H%M%S",tz="UTC"),"_",Sys.getpid())
  for(method in names(imported$priors)) {
    root<-file.path(s$output_root,method)
    ns_csv(genes,file.path(root,"inputs/genes.csv"))
    ns_save(ready,file.path(root,"inputs/READY.rds"))
    ns_csv(imported$priors[[method]],file.path(root,"priors.csv"))
    ns_csv(imported$priors[[method]],file.path(root,"iteration_001/priors.csv"))
    ns_save(settings,file.path(root,"iteration_001/settings.rds"))
    ns_csv(data.frame(column=sprintf("w_%02d",1:17),delta=seq(-1,1,length.out=17)),file.path(root,"delta_grid.csv"))
    ns_csv(imported$audit[imported$audit$method==method,],file.path(root,"prior_import_audit.csv"))
    dir.create(file.path(root,"iteration_001/results"),recursive=TRUE,showWarnings=FALSE)
  }
  ns_csv(imported$audit,file.path(s$output_root,"prior_import_audit.csv"))
  ns_save(candidate,dest)
  ns_reuse_completed(s,candidate)
  writeLines(capture.output(sessionInfo()),file.path(s$output_root,"prepare_sessionInfo.txt"))
  message("READY: ",nrow(genes)," genes, ",length(ready$tissues)," tissues, two fixed bootstrap mean priors.")
  invisible(candidate)
}

ns_validate_owned_priors <- function(s,m) {
  weights<-sprintf("w_%02d",1:17)
  for(method in c("npmle","unimodal")) {
    p<-m$priors[[method]];ns_validate_frozen_prior(p,m$tissues,method)
    for(relative in c("priors.csv","iteration_001/priors.csv")) {
      disk<-read.csv(file.path(s$output_root,method,relative),stringsAsFactors=FALSE)
      ns_validate_frozen_prior(disk,m$tissues,method)
      if(!isTRUE(all.equal(as.matrix(p[weights]),as.matrix(disk[weights]),tolerance=1e-12,check.attributes=FALSE)))
        stop("Owned prior CSV differs from frozen manifest: ",method,"/",relative)
    }
    if(!identical(readRDS(file.path(s$output_root,method,"iteration_001/settings.rds")),m$settings))
      stop("Owned fit settings differ from frozen manifest: ",method)
  }
  invisible(TRUE)
}
