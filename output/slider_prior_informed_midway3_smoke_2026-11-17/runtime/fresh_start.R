# Reset global-prior shape and gene fits; retain the old immutable cohort only.
mb_fresh_model <- function(branch) {
  if(file.exists(file.path(branch,"model.rds"))) return(invisible(NULL))
  old <- readRDS(file.path(branch,"source_model.rds"))
  required <- c("settings","packages","genes","datadir","cohorts","map","source_project")
  if(!all(required %in% names(old))) stop("Original frozen cohort model is incomplete")
  project <- normalizePath(file.path(branch,"../.."),winslash="/",mustWork=TRUE)
  if(normalizePath(old$source_project,winslash="/",mustWork=TRUE)!=project)
    stop("Cohort metadata belongs to another project")
  if(!identical(old$packages,mb_packages())) stop("Package versions differ from the original frozen cohort")
  if(!identical(spe_settings(),old$settings[names(spe_settings())])) stop("Scientific model settings differ")
  if(!length(old$genes) || anyDuplicated(old$genes) || !identical(names(old$cohorts),old$genes) ||
     any(!grepl("^[A-Za-z0-9_.-]+$",old$genes)) || any(old$genes %in% c(".",".."))) stop("Invalid frozen gene cohort")
  if(nrow(old$map) && !identical(old$map,mb_read(file.path(branch,"code/renamed_gene_map.csv"))))
    stop("Renamed-gene selection differs from frozen map")
  priors <- mb_read(file.path(branch,"source_priors.csv"))[,c("tissue",spe_columns())]
  spe_validate_priors(priors)
  for(g in old$genes) if(is.null(old$cohorts[[g]]$error) &&
      any(!names(old$cohorts[[g]]) %in% priors$tissue)) stop("Cohort tissue missing from prior table")
  cfg <- old[required];cfg$source_iteration <- -1L
  cfg$source_project <- project
  cfg$initial_fits <- sum(vapply(cfg$cohorts,function(x)if(is.null(x$error))length(x)else 0L,integer(1)))
  for(k in spe_columns())priors[[k]] <- .03
  priors[[spe_columns()[9]]] <- .52
  cfg$initial_priors <- priors
  mb_save(data.frame(gene=cfg$genes),file.path(branch,"genes.csv"),TRUE)
  mb_save(cfg,file.path(branch,"model.rds"))
  writeLines(capture.output(sessionInfo()),file.path(branch,"R_sessionInfo.txt"))
}
mb_fresh_initialize <- function(branch) {
  if(file.exists(file.path(branch,"state.rds"))) return(invisible(NULL))
  cfg <- readRDS(file.path(branch,"model.rds"));prior <- cfg$initial_priors
  S <- matrix(0,nrow(prior),17,dimnames=list(prior$tissue,spe_columns()))
  latest <- data.frame(gene=cfg$genes,path="",md5="",priors="",iteration=-1L,stringsAsFactors=FALSE)
  st <- list(stage=0L,S=S,priors=prior,latest=latest,seed=NULL)
  mb_save(data.frame(iteration=0L,stage=0L,phase="bootstrap",pass=0L,batch=0L,rho=0,
    n_genes=length(cfg$genes),source_iteration=-1L,checkpoint_iteration=-1L,prior_role="input",
    created_at=format(Sys.time(),tz="UTC",usetz=TRUE),prior),file.path(branch,"initial_priors.csv"),TRUE)
  mb_save(st,file.path(branch,"state.rds"))
}
mb_cold_worker <- function(branch,d,gene,run_gene=run_slide_prior_gene) {
  x <- readRDS(file.path(d,"input.rds"));cfg <- readRDS(file.path(branch,"model.rds"))
  if(!gene %in% x$genes || !identical(cfg$packages,mb_packages()) || x$phase!="bootstrap") stop("Invalid bootstrap worker")
  settings <- cfg$settings
  if(!identical(spe_settings(),settings[names(spe_settings())])) stop("Frozen model settings differ")
  ctx <- list(iteration=0L,priors=x$priors,settings=settings)
  outfile <- file.path(x$result_dir,paste0(gene,".rds"));cohort <- x$cohorts[[gene]]
  if(!file.exists(outfile)) {
    settings$max_iter <- max(5000L,settings$max_iter)
    if(!is.null(cohort$error) || !length(cohort)) out <- cohort else {
      map <- cfg$map[cfg$map$gene==gene,,drop=FALSE]
      args <- c(list(target_gene=if(nrow(map))map$expression_symbol else gene,
        tissue_priors=x$priors,project_dir=file.path(branch,"code"),datadir=cfg$datadir,
        previous_result=NULL,frozen_cohort=cohort,temp_dir=file.path(d,"temp_plink",gene)),
        settings[setdiff(names(settings),c("schema","package_version","cohort_source"))])
      if(nrow(map))args$target_gene_id <- map$stable_id
      out <- do.call(run_gene,args)
      if(nrow(map))attr(out,"recovery_identity") <- as.list(map)
    }
    attr(out,"em_iteration") <- 0L;attr(out,"online_stage") <- x$stage
    attr(out,"online_batch") <- x$batch;attr(out,"fit_max_iter") <- settings$max_iter
    sre_validate(out,ctx,cohort,require_converged=TRUE)
    if(is.null(out$error))for(t in names(out))out[[t]]$fit_slide_prior$call <- NULL
    mb_save(out,outfile)
  }
  out <- readRDS(outfile)
  if(!identical(attr(out,"online_stage"),x$stage) || !identical(attr(out,"online_batch"),x$batch))stop("Foreign bootstrap fit")
  sre_validate(out,ctx,cohort,require_converged=TRUE)
  sm <- spe_summarize_gene(out,gene,x$priors);sf <- file.path(d,"summaries",paste0(gene,".rds"))
  mb_save(list(gene=gene,stage=x$stage,input_md5=mb_md5(file.path(d,"input.rds")),
    counts=sm$counts,audit=sm$audit,cohort=spp_cohort(out)),sf)
  mb_save(data.frame(gene=gene,stage=x$stage,input_md5=mb_md5(file.path(d,"input.rds")),
    result_md5=mb_md5(outfile),result_path=normalizePath(outfile,winslash="/",mustWork=TRUE),
    summary_md5=mb_md5(sf),n_fits=sum(sm$audit$issue=="fit")),file.path(d,"success",paste0(gene,".csv")),TRUE)
}
