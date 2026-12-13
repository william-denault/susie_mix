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
  imported<-ns_prior_means(s$bootstrap_dir,ready$tissues,s$require_complete_bootstrap)
  settings<-old$settings;settings$L<-10L;settings$max_iter<-s$max_iter;settings$tol<-s$tol;settings$seed<-s$seed
  stopifnot(identical(settings$delta_grid,seq(-1,1,length.out=17)),settings$min_abs_corr==.5)
  cache_info<-file.info(inputfiles)
  proof<-list(source_model=ns_md5(file.path(s$smooth_root,"model.rds")),
    ready=ns_md5(file.path(cache,"inputs/READY.rds")),covariates=ns_md5(file.path(cache,"inputs/covariates.rds")),
    gene_files=data.frame(index=genes$index,size=cache_info$size,mtime=as.numeric(cache_info$mtime)),
    boot=imported$source_md5)
  candidate<-list(config=s,environment=env,code=ns_code(s),genes=genes,tissues=ready$tissues,
    cache=cache,ready=ready,settings=settings,priors=imported$priors,proof=proof)
  dest<-file.path(s$output_root,"manifest.rds")
  if(file.exists(dest)) {
    m<-readRDS(dest);same<-m;same$run_id<-NULL
    if(!identical(same$code,candidate$code)) {
      known<-read.csv(file.path(s$code_dir,"compat/v1_code_md5.csv"),stringsAsFactors=FALSE)
      expected<-setNames(known$md5,known$file)
      recognized<-setequal(names(m$code),names(expected))&&
        identical(unname(m$code[names(expected)]),unname(expected))
      scientific<-same;scientific$code<-candidate$code
      if(!recognized||!identical(scientific,candidate))
        stop("Existing code or scientific inputs differ from the supported v1 release; no migration performed.")
      # Only dispatch/checkpoint plumbing changed; preserve run identity and fits.
      backup<-file.path(s$output_root,"scheduler/migration/manifest_v1.rds")
      if(!file.exists(backup))ns_save(m,backup)
      m$code<-candidate$code;ns_save(m,dest);same$code<-candidate$code
      message("Migrated verified v1 runtime manifest; priors, data, run ID and completed fits preserved.")
    }
    if(!identical(same,candidate))stop("Existing scan inputs/code/settings differ. No results overwritten.")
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
  writeLines(capture.output(sessionInfo()),file.path(s$output_root,"prepare_sessionInfo.txt"))
  message("READY: ",nrow(genes)," genes, ",length(ready$tissues)," tissues, two fixed bootstrap mean priors.")
  invisible(candidate)
}
