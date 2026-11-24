# Only numerical controls differ; the cached inputs, model and posterior-count helper stay fixed.
em_structural_settings <- function(settings) settings[setdiff(names(settings),c("max_iter","tol"))]
em_cap_status <- function(fit,prior) {
  if(length(fit$niter)!=1L || !is.finite(fit$niter) || fit$niter<1 || fit$niter>100 ||
     fit$niter!=floor(fit$niter) || length(fit$converged)!=1L || is.na(fit$converged) ||
     !is.logical(fit$converged) || !length(fit$elbo) || any(!is.finite(fit$elbo)) ||
     !length(fit$sigma2) || any(!is.finite(fit$sigma2)) || any(fit$sigma2<=0))
    stop("Invalid capped fit: iteration count, convergence flag, objective or variance")
  spe_fit_counts(fit,prior,require_converged=FALSE)
  if(isTRUE(fit$converged))return("ok")
  if(fit$niter==100L)return("iteration_cap")
  stop("Fit stopped before its iteration cap without convergence")
}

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

em_worker <- function(root,stage,iteration,batch,index,scratch,fit_fun=susieRSlidePrior::susie,extractor=em_extract) {
  model <- readRDS(file.path(root,"model.rds"));settings <- model$settings
  if(iteration<1L)stop("The 100-iteration policy cannot run pass 000")
  settings$max_iter <- 100L;settings$tol <- .001
  numerical_sha <- Sys.getenv("SMOOTH_NUMERICAL_POLICY_SHA256")
  if(!grepl("^[0-9a-f]{64}$",numerical_sha))stop("Missing immutable numerical-policy binding")
  cache <- readLines(file.path(root,"CACHE_ROOT"),warn=FALSE)
  ready <- readRDS(file.path(root,"inputs/READY.rds"))
  fingerprint <- readLines(file.path(root,"CONFIG_SHA256"),warn=FALSE)
  dir <- file.path(root,sprintf("iteration_%03d",iteration))
  batchdir <- file.path(dir,"batches",sprintf("batch_%03d",batch))
  priorfile <- Sys.getenv("SMOOTH_PRIOR_FILE",unset=file.path(batchdir,"priors.csv"))
  priors <- read.csv(priorfile,stringsAsFactors=FALSE);spe_validate_priors(priors)
  if(!identical(priors$tissue,model$tissues))stop("Prior tissue order changed")
  inputfile <- file.path(cache,"inputs/genes",sprintf("gene_%06d.rds",index))
  input <- readRDS(inputfile);meta <- input$metadata
  if(meta$index!=index || meta$gene!=model$genes$gene[match(index,model$genes$index)])stop("Wrong cached gene")
  file <- file.path(dir,"results",sprintf("gene_%06d.rds",index))
  cp <- if(file.exists(file))readRDS(file)else list(config_sha256=fingerprint,stage=stage,
    iteration=iteration,batch=batch,index=index,gene=meta$gene,input_md5=ia_md5(inputfile),
    prior_md5=ia_md5(priorfile),settings=settings,numerical_policy_sha256=numerical_sha,
    fit_policy="capped100",tissues=list(),complete=FALSE)
  if(!identical(cp$config_sha256,fingerprint)||cp$stage!=stage||cp$index!=index||
     cp$prior_md5!=ia_md5(priorfile)||cp$input_md5!=ia_md5(inputfile)||
     !identical(cp$settings,settings) || !identical(cp$numerical_policy_sha256,numerical_sha) ||
     !identical(cp$fit_policy,"capped100"))stop("Gene checkpoint belongs to different inputs, controls or model")
  previous <- if(iteration>0L)readRDS(file.path(root,sprintf("iteration_%03d",iteration-1L),"results",basename(file)))else NULL
  if(!is.null(previous) && (!isTRUE(previous$complete)||previous$index!=index||
     previous$config_sha256!=fingerprint||previous$input_md5!=cp$input_md5||
     !identical(em_structural_settings(previous$settings),em_structural_settings(settings))||
     !identical(names(previous$tissues),model$tissues)))
    stop("Invalid previous-pass warm start")
  geno <- cov <- NULL
  for(tissue in model$tissues) {
    prior <- spe_prior(priors,tissue)
    saved <- cp$tissues[[tissue]]
    if(!is.null(saved) && saved$status!="not_converged") {
      if(saved$status %in% c("ok","iteration_cap")) {
        if(!identical(saved$status,em_cap_status(saved$fit_slide_prior,prior)))
          stop("Checkpoint status does not match fit convergence")
      }
      next
    }
    old <- if(is.null(previous))NULL else previous$tissues[[tissue]]
    if(!is.null(old) && !old$status %in% c("ok","iteration_cap")) {
      cp$tissues[[tissue]] <- old;em_atomic_rds(cp,file);next
    }
    status <- meta$status;n <- NA_integer_;ids <- character();snps <- character();fit <- NULL
    if(meta$status=="ready") {
      if(is.null(geno)) {
        extracted <- extractor(meta,ready,settings,scratch);geno <- extracted$X;cp$genotype_qc <- extracted$audit
        cov <- readRDS(file.path(cache,"inputs/covariates.rds"))
        if(!identical(as.character(cov$SAMPID),input$sample_ids))stop("Cached sample order changed")
        cov$count <- input$count
      }
      if(!ncol(geno))status <- "no_snps_after_global_qc" else {
        pheno <- ia_pheno(cov[cov$SMTS==tissue,,drop=FALSE],rownames(geno),settings$min_samples)
        status <- pheno$status;n <- pheno$n
        if(status=="ok") {
          ids <- pheno$ids;X <- geno[ids,,drop=FALSE];sx <- colSums(X)
          keep <- sx>=settings$min_n_rec & colSums(X*X)-sx*sx/nrow(X)>0
          X <- X[,keep,drop=FALSE];snps <- colnames(X)
          if(!ncol(X))status <- "no_snps_after_tissue_qc" else {
            warm <- if(!is.null(saved))saved else old
            if(!is.null(warm) && (!identical(warm$sample_ids,ids)||!identical(warm$snps,snps)))
              stop("Warm-start sample or SNP identities changed")
            set.seed(settings$seed)
            fit <- em_fit(X,pheno$y,prior,settings,
              if(is.null(warm))NULL else warm$fit_slide_prior,fit_fun)
            cp$tissues[[tissue]] <- list(status=em_cap_status(fit,prior),
              sample_ids=ids,snps=snps,n=n,n_snps=length(snps),fit_slide_prior=fit,
              em_warm_started=!is.null(warm))
            em_atomic_rds(cp,file)
            spe_fit_counts(fit,prior,require_converged=FALSE)
            if(!isTRUE(fit$converged))cat(meta$gene," / ",tissue,
              ": reached cap 100; saved approximate fit (converged=FALSE)\n",sep="")
            if(!length(fit$elbo)||any(!is.finite(fit$elbo))||any(!is.finite(fit$sigma2))||any(fit$sigma2<=0))
              stop("Non-finite objective or invalid residual variance")
          }
        }
      }
    }
    if(is.null(fit)) {
      if(!is.null(old)&&old$status %in% c("ok","iteration_cap"))stop("Previously fitted tissue no longer passes QC")
      cp$tissues[[tissue]] <- list(status=status,sample_ids=ids,snps=snps,n=n,n_snps=length(snps))
      em_atomic_rds(cp,file)
    }
    cat(sprintf("stage=%d gene=%s tissue=%s status=%s\n",stage,meta$gene,tissue,cp$tissues[[tissue]]$status));flush.console()
  }
  if(!identical(names(cp$tissues),model$tissues))stop("Incomplete tissue checkpoint")
  rows <- lapply(model$tissues,function(tissue) {
    saved <- cp$tissues[[tissue]];fit <- saved$fit_slide_prior
    counts <- if(saved$status %in% c("ok","iteration_cap")) {
      if(!identical(saved$status,em_cap_status(fit,spe_prior(priors,tissue))))stop("Invalid saved fit status")
      colSums(spe_fit_counts(fit,spe_prior(priors,tissue),require_converged=FALSE))
    } else rep(0,17)
    if(saved$status=="not_converged")stop("Unconverged tissue cannot be published")
    data.frame(index=index,gene=meta$gene,tissue=tissue,stage=stage,status=saved$status,
      fit_policy="capped100",inner_max_iter=100L,inner_tol=.001,
      n=saved$n,n_snps=saved$n_snps,converged=if(is.null(fit))NA else fit$converged,
      niter=if(is.null(fit))NA else fit$niter,elbo=if(is.null(fit))NA_real_ else tail(fit$elbo,1),
      active=if(is.null(fit))0L else sum(fit$V>0),free_mass=sum(counts),
      setNames(as.list(counts),spe_columns()),check.names=FALSE)
  })
  cp$complete <- TRUE;em_atomic_rds(cp,file)
  out <- do.call(rbind,rows);out$result_md5 <- ia_md5(file);out$config_sha256 <- fingerprint
  data.table::fwrite(out,file.path(scratch,"counts.csv"),na="NA")
  invisible(cp)
}

if(sys.nframe()==0L) {
  a <- commandArgs(TRUE);if(length(a)!=6L)stop("Expected root,stage,iteration,batch,index,scratch")
  root <- normalizePath(a[1],winslash="/",mustWork=TRUE)
  for(n in c("scan_core.R","slide_prior_em_utils.R","load_slider.R"))source(file.path(root,"code",n))
  load_slider(root,file.path(root,"code"));data.table::setDTthreads(1L)
  em_worker(root,as.integer(a[2]),as.integer(a[3]),as.integer(a[4]),as.integer(a[5]),a[6])
}
