# Cached expression, the existing production L=10 model, and unchanged count helper.
em_atomic_rds <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp <- tempfile(paste0(basename(path),".tmp."),tmpdir=dirname(path))
  on.exit(if(file.exists(tmp))unlink(tmp),add=TRUE)
  saveRDS(x,tmp,compress="gzip")
  if(!file.rename(tmp,path))stop("Cannot publish gene checkpoint")
}

em_fit <- function(X,y,prior,settings,warm=NULL,fit_fun=susieRSlidePrior::susie) {
  args <- list(X=X,y=y,L=settings$L,standardize=settings$standardize,
    intercept=TRUE,estimate_prior_variance=TRUE,estimate_residual_variance=TRUE,
    estimate_prior_method=settings$estimate_prior_method,min_obs=settings$min_obs,
    delta_grid=settings$delta_grid,delta_prior=prior,min_abs_corr=settings$min_abs_corr,
    max_iter=settings$max_iter,tol=settings$tol,verbose=FALSE)
  if(!is.null(warm)) {warm$call <- NULL;args$model_init <- warm}
  fit <- do.call(fit_fun,args);fit$call <- NULL;fit
}

em_extract <- function(meta,ready,settings,scratch) {
  allocation <- as.integer(Sys.getenv("SCAN_JOB_MEMORY_MIB"))
  memory <- as.integer(Sys.getenv("SCAN_PLINK_MEMORY_MIB"))
  actual <- as.integer(Sys.getenv("SLURM_MEM_PER_NODE"))
  if(is.na(allocation)||!allocation%in%c(24576L,49152L)||is.na(memory)||memory!=.75*allocation||
     is.na(actual)||actual<allocation)stop("Invalid Slurm/PLINK memory allocation")
  prefix <- tempfile("plink_",tmpdir=scratch)
  on.exit(unlink(Sys.glob(paste0(prefix,".*"))),add=TRUE)
  args <- c("--bfile",shQuote(file.path(ready$datadir,"GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv")),
    "--chr",shQuote(as.character(meta$chromosome)),"--from-bp",format(max(0,meta$tss-settings$cis_window),scientific=FALSE),
    "--to-bp",format(meta$tss+settings$cis_window,scientific=FALSE),"--snps-only","--max-alleles","2",
    "--rm-dup","exclude-all","--threads","1","--memory",as.character(memory),"require",
    "--maf","0","--recode","A","--out",shQuote(prefix))
  status <- system2(file.path(ready$datadir,"plink2"),args,
    stdout=paste0(prefix,".out"),stderr=paste0(prefix,".err"))
  if(status!=0L || !file.exists(paste0(prefix,".raw"))) {
    detail <- paste(unlist(lapply(paste0(prefix,c(".out",".err",".log")),function(p)
      if(file.exists(p))tail(readLines(p,warn=FALSE),20)else character())),collapse="\n")
    stop("PLINK extraction failed: ",detail)
  }
  raw <- data.table::fread(paste0(prefix,".raw"),showProgress=FALSE)
  if(anyDuplicated(raw$IID))stop("Duplicate genotype IID")
  X <- as.matrix(raw[,-(1:6),with=FALSE]);storage.mode(X) <- "double"
  rownames(X) <- as.character(raw$IID);rm(raw)
  qc <- ia_qc(X,settings$min_maf,settings$hwe_thresh)
  list(X=qc$X,audit=list(n_extracted=nrow(qc$audit),n_retained=ncol(qc$X),
    n_flipped=sum(qc$audit$flipped_to_minor)))
}

