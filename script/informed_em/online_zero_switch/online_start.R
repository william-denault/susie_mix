# Online from iteration zero. Reuse completed cold fits only at their exact
# original 52/3 prior; otherwise they are warm starts and must be refitted.
mb_check_warm <- function(w) {
  if(anyNA(w$path) || any(nzchar(w$path) & !file.exists(w$path)))
    stop("A recorded warm-start file is missing")
  invisible(TRUE)
}

mb_fresh_initialize <- function(branch) {
  if(file.exists(file.path(branch,"state.rds"))) return(invisible(NULL))
  cfg <- readRDS(file.path(branch,"model.rds"));prior <- cfg$initial_priors
  S <- matrix(0,nrow(prior),17,dimnames=list(prior$tissue,spe_columns()))
  latest <- data.frame(gene=cfg$genes,path="",md5="",priors="",iteration=-1L,stringsAsFactors=FALSE)
  seed <- read.csv(file.path(branch,"cold_seed.csv"),colClasses="character",na.strings=character(),check.names=FALSE)
  if(!identical(names(seed),c("gene","path","md5","priors","iteration")) ||
     anyDuplicated(seed$gene) || any(!seed$gene %in% cfg$genes) ||
     any(!file.exists(seed$path)) || any(!file.exists(seed$priors))) stop("Invalid cold seed manifest")
  if(nrow(seed)) {
    idx <- match(seed$gene,latest$gene)
    latest[idx,c("path","md5","priors")] <- seed[,c("path","md5","priors"),drop=FALSE]
    latest$iteration[idx] <- as.integer(seed$iteration)
  }
  st <- list(stage=0L,S=S,priors=prior,latest=latest,seed=NULL)
  mb_save(data.frame(iteration=0L,stage=0L,phase="minibatch",pass=1L,batch=0L,rho=.8,
    n_genes=length(cfg$genes),source_iteration=-1L,checkpoint_iteration=-1L,prior_role="input",
    created_at=format(Sys.time(),tz="UTC",usetz=TRUE),prior),file.path(branch,"initial_priors.csv"),TRUE)
  mb_save(st,file.path(branch,"state.rds"))
}

mb_first_update <- function(prior,counts,batch_n,rho) {
  # Estimate only the active-count scale from this RANDOM first minibatch.
  # Therefore q1 = .2*q0 + .8*normalized_counts when a tissue has positive mass.
  S0 <- as.matrix(prior[,spe_columns(),drop=FALSE]) * (rowSums(counts)/batch_n)
  dimnames(S0) <- dimnames(counts)
  answer <- mb_update(S0,counts,batch_n,prior,rho)
  answer$initial_S <- S0
  answer
}

mb_worker <- function(branch,d,gene,run_gene=run_slide_prior_gene) {
  x <- readRDS(file.path(d,"input.rds"));cfg <- readRDS(file.path(branch,"model.rds"))
  if(!gene %in% x$genes || !identical(cfg$packages,mb_packages()) || x$phase!="minibatch") stop("Invalid online worker")
  settings <- cfg$settings
  if(!identical(spe_settings(),settings[names(spe_settings())])) stop("Frozen model settings differ")
  ctx <- list(iteration=x$iteration,priors=x$priors,settings=settings)
  outfile <- file.path(x$result_dir,paste0(gene,".rds"));cohort <- x$cohorts[[gene]]
  if(!file.exists(outfile)) {
    settings$max_iter <- max(5000L,settings$max_iter)
    w <- x$warm[x$warm$gene==gene,,drop=FALSE]
    if(nrow(w)!=1L) stop("Invalid warm-start assignment")
    previous <- NULL;reused <- FALSE
    if(nzchar(w$path)) {
      if(!file.exists(w$path) || !identical(mb_md5(w$path),w$md5)) stop("Warm-start checksum changed: ",gene)
      previous <- readRDS(w$path)
      old_priors <- mb_read(w$priors)
      sre_validate(previous,list(iteration=w$iteration,priors=old_priors,settings=cfg$settings),cohort)
      if(x$stage==1L) {
        if(!isTRUE(all.equal(old_priors[,c("tissue",spe_columns())],x$priors,check.attributes=FALSE,tolerance=1e-12)))
          stop("First-batch seed was fitted under a different prior")
        out <- previous;reused <- TRUE
      }
    }
    if(!reused) {
      if(!is.null(cohort$error) || !length(cohort)) out <- cohort else {
        map <- cfg$map[cfg$map$gene==gene,,drop=FALSE]
        args <- c(list(target_gene=if(nrow(map))map$expression_symbol else gene,
          tissue_priors=x$priors,project_dir=file.path(branch,"code"),datadir=cfg$datadir,
          previous_result=previous,frozen_cohort=cohort,temp_dir=file.path(d,"temp_plink",gene)),
          settings[setdiff(names(settings),c("schema","package_version","cohort_source"))])
        if(nrow(map))args$target_gene_id <- map$stable_id
        out <- do.call(run_gene,args)
        if(nrow(map))attr(out,"recovery_identity") <- as.list(map)
      }
    }
    attr(out,"em_iteration") <- x$iteration;attr(out,"online_stage") <- x$stage
    attr(out,"online_batch") <- x$batch;attr(out,"fit_max_iter") <- settings$max_iter
    attr(out,"reused_fixed_prior_fit") <- reused
    sre_validate(out,ctx,cohort,require_converged=TRUE)
    if(is.null(out$error))for(t in names(out))out[[t]]$fit_slide_prior$call <- NULL
    mb_save(out,outfile)
  }
  out <- readRDS(outfile)
  if(!identical(attr(out,"online_stage"),x$stage) || !identical(attr(out,"online_batch"),x$batch)) stop("Foreign online result")
  sre_validate(out,ctx,cohort,require_converged=TRUE)
  sm <- spe_summarize_gene(out,gene,x$priors);sf <- file.path(d,"summaries",paste0(gene,".rds"))
  mb_save(list(gene=gene,stage=x$stage,input_md5=mb_md5(file.path(d,"input.rds")),
    counts=sm$counts,audit=sm$audit,cohort=spp_cohort(out)),sf)
  mb_save(data.frame(gene=gene,stage=x$stage,input_md5=mb_md5(file.path(d,"input.rds")),
    result_md5=mb_md5(outfile),result_path=normalizePath(outfile,winslash="/",mustWork=TRUE),
    summary_md5=mb_md5(sf),n_fits=sum(sm$audit$issue=="fit")),file.path(d,"success",paste0(gene,".csv")),TRUE)
}
