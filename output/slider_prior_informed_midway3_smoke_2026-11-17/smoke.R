# Uses the unchanged worker and validation functions from the deployed bundle.
smoke_paths <- function(bundle, work, branch) {
  bundle <- normalizePath(bundle, winslash="/", mustWork=TRUE)
  work <- normalizePath(work, winslash="/", mustWork=TRUE)
  branch <- normalizePath(branch, winslash="/", mustWork=TRUE)
  project <- normalizePath(file.path(branch,"../.."),winslash="/",mustWork=TRUE)
  if(work==project || startsWith(work,paste0(project,"/"))) stop("Smoke output overlaps the active project")
  list(bundle=bundle,work=work,branch=branch,code=file.path(bundle,"runtime"))
}

smoke_packages <- function(model, work) {
  packages <- names(model$packages)
  rows <- lapply(packages,function(p) {
    version <- tryCatch(as.character(packageVersion(p)),error=function(e) "MISSING")
    path <- tryCatch(find.package(p),error=function(e) "")
    loaded <- tryCatch({loadNamespace(p); "OK"},error=function(e) conditionMessage(e))
    data.frame(package=p,expected=unname(model$packages[p]),actual=version,path=path,load=loaded)
  })
  report <- do.call(rbind,rows)
  write.csv(report,file.path(work,"packages.csv"),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(work,"sessionInfo.txt"))
  print(report,row.names=FALSE)
  if(any(report$expected!=report$actual) || any(report$load!="OK")) {
    message <- paste("Frozen package versions are missing, different or unloadable on Midway3.",
      "No gene tasks submitted. See packages.csv and setup logs.",
      "Existing libraries were only read; no package was installed or changed.")
    writeLines(message,file.path(work,"PACKAGE_ERROR.txt"))
    stop(message)
  }
  invisible(report)
}

smoke_synthetic <- function() {
  set.seed(20261117)
  X <- matrix(rbinom(300*20,2,.35),300,20)
  colnames(X) <- paste0("snp",seq_len(ncol(X)))
  y <- scale(X[,1]+(X[,1]==1))[,1]+rnorm(300)
  prior <- rep(.03,17);prior[9] <- .52
  args <- list(X=X,y=y,L=10,delta_grid=spe_grid(),delta_prior=prior,min_obs=5,
               standardize=FALSE,estimate_prior_method="EM",max_iter=5000,tol=1e-5)
  first <- do.call(susieRSlidePrior::susie,args)
  spe_fit_counts(first,prior,require_converged=TRUE)
  args$model_init <- first
  second <- do.call(susieRSlidePrior::susie,args)
  spe_fit_counts(second,prior,require_converged=TRUE)
  if(any(!is.finite(second$alpha_delta))) stop("Synthetic warm-start posterior invalid")
  invisible(TRUE)
}

smoke_select <- function(genes,cohorts,files,n=3L) {
  valid <- vapply(cohorts,function(x)is.null(x$error)&&length(x)>0L,logical(1))
  sizes <- file.info(files)$size
  available <- which(valid & is.finite(sizes) & sizes>0)
  if(length(available)<n) stop("Fewer than three completed genes with fitted tissues in minibatch 1")
  ordered <- available[order(sizes[available],genes[available])]
  ordered[unique(round(seq(1,length(ordered),length.out=n)))]
}

smoke_setup <- function(paths) {
  work <- paths$work;branch <- paths$branch
  model <- readRDS(file.path(work,"model.rds"))
  smoke_packages(model,work)
  if(!identical(spe_settings(),model$settings[names(spe_settings())])) stop("Frozen settings differ")
  inputs <- file.path(model$datadir,c("plink2",
    "Homo_sapiens.GRCh38.103.chr.reformatted.collapse_only.gene.gtf.gz",
    "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt.gz",
    "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt.gz",
    "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz",
    paste0("GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv",c(".bed",".bim",".fam"))))
  info <- file.info(inputs)
  access <- data.frame(path=inputs,exists=file.exists(inputs),readable=file.access(inputs,4)==0,
                       bytes=info$size,mtime=as.character(info$mtime))
  write.csv(access,file.path(work,"data_access.csv"),row.names=FALSE)
  if(any(!access$exists | !access$readable)) stop("GTEx input inaccessible on Midway3; see data_access.csv")
  for(path in inputs) {
    con <- file(path,"rb");first <- tryCatch(readBin(con,"raw",n=1),finally=close(con))
    if(length(first)!=1) stop("Could not read input: ",path)
  }
  code <- system2(inputs[1],"--version",stdout=file.path(work,"plink_version.txt"),stderr=file.path(work,"plink_version.err"))
  if(code!=0L) stop("PLINK binary does not execute; see plink_version.err")
  smoke_synthetic()
  writeLines("PASS: cold and warm synthetic slider fits",file.path(work,"synthetic_PASS.txt"))
  plan <- read.csv(file.path(branch,"stages.csv"),stringsAsFactors=FALSE)
  first <- plan[plan$stage==1L,,drop=FALSE]
  if(nrow(first)!=1L || first$iteration!=0 || first$batch!=1L || first$phase!="minibatch") stop("Unexpected first stage")
  stage <- normalizePath(file.path(branch,first$directory),winslash="/",mustWork=TRUE)
  x <- readRDS(file.path(stage,"input.rds"))
  if(x$stage!=1L || x$iteration!=0L || x$batch!=1L) stop("Unexpected first-stage input")
  w <- as.matrix(x$priors[,spe_columns(),drop=FALSE])
  if(any(abs(w[,9]-.52)>1e-12) || any(abs(w[,-9]-.03)>1e-12)) stop("First-batch prior is not 52%/3%")
  receipts <- file.path(stage,"success",paste0(x$genes,".csv"))
  files <- file.path(x$result_dir,paste0(x$genes,".rds"))
  if(!all(file.exists(receipts))) stop("First minibatch receipts incomplete")
  selected <- smoke_select(x$genes,x$cohorts,files)
  genes <- x$genes[selected]
  dir.create(file.path(work,"references"),showWarnings=FALSE)
  records <- lapply(seq_along(genes),function(i) {
    gene <- genes[i];j <- selected[i]
    rec <- mb_read_success(receipts[j])
    digest <- mb_md5(files[j])
    if(rec$gene!=gene || rec$stage!=1L || rec$result_md5!=digest || rec$n_fits<1L) stop("Reference receipt invalid: ",gene)
    out <- readRDS(files[j])
    sre_validate(out,list(iteration=0L,priors=x$priors,settings=model$settings),x$cohorts[[gene]],TRUE)
    dest <- file.path(work,"references",paste0(gene,".rds"))
    if(!file.copy(files[j],dest,overwrite=FALSE)) stop("Reference already exists or copy failed; use a new smoke label")
    if(mb_md5(dest)!=digest) stop("Reference copy differs")
    data.frame(index=i,gene=gene,tissues=length(out),reference_bytes=file.info(dest)$size,
               original_result=files[j],reference=dest,reference_md5=digest,stringsAsFactors=FALSE)
  })
  model$genes <- genes;model$cohorts <- model$cohorts[genes]
  model$map <- model$map[model$map$gene %in% genes,,drop=FALSE]
  mb_save(model,file.path(work,"smoke_model.rds"))
  mb_save(list(genes=genes,priors=x$priors,cohorts=x$cohorts[genes],iteration=0L,stage=1L,batch=1L),file.path(work,"input.rds"))
  mb_save(do.call(rbind,records),file.path(work,"genes.csv"),TRUE)
  writeLines(capture.output(sessionInfo()),file.path(work,"sessionInfo.txt"))
  writeLines(c("PASS: frozen package versions loaded, PLINK executes, shared GTEx inputs readable,",
    "synthetic cold/warm fits validated; three first-batch references copied."),file.path(work,"ENVIRONMENT_PASS.txt"))
  cat("Environment check passed. Selected genes:\n");print(do.call(rbind,records)[,1:4],row.names=FALSE)
}

smoke_compare <- function(out,reference,priors) {
  if(!identical(names(out),names(reference))) stop("Reference tissue cohort differs")
  rows <- lapply(names(out),function(tissue) {
    a <- out[[tissue]]$fit_slide_prior;b <- reference[[tissue]]$fit_slide_prior
    if(!identical(dim(a$alpha),dim(b$alpha)) || !identical(colnames(a$alpha),colnames(b$alpha)) ||
       !identical(out[[tissue]]$sample_ids,reference[[tissue]]$sample_ids)) stop("Predictor/sample identity differs: ",tissue)
    pip <- function(fit)1-apply(1-fit$alpha,2,prod)
    prior <- spe_prior(priors,tissue)
    dc <- max(abs(colSums(spe_fit_counts(a,prior))-colSums(spe_fit_counts(b,prior))))
    dp <- max(abs(pip(a)-pip(b)))
    de <- abs(tail(a$elbo,1)-tail(b$elbo,1))
    data.frame(tissue=tissue,max_pip_difference=dp,max_count_difference=dc,elbo_difference=de,
               comparison=if(dp<=1e-4 && dc<=1e-4 && de<=1e-3)"MATCH" else "REVIEW")
  })
  do.call(rbind,rows)
}

smoke_fit <- function(paths,index,run_gene=run_slide_prior_gene,check_packages=TRUE) {
  work <- paths$work
  cfg <- readRDS(file.path(work,"smoke_model.rds"));x <- readRDS(file.path(work,"input.rds"))
  if(!index %in% 1:3) stop("Invalid smoke task index")
  if(check_packages && !identical(cfg$packages,mb_packages())) stop("Worker package versions changed")
  rows <- read.csv(file.path(work,"genes.csv"),stringsAsFactors=FALSE,colClasses=c(gene="character"))
  row <- rows[rows$index==index,,drop=FALSE]
  if(nrow(row)!=1L || !identical(row$gene,x$genes[index])) stop("Smoke gene selection differs")
  gene <- row$gene
  if(mb_md5(row$reference)!=row$reference_md5) stop("Smoke reference checksum differs")
  directory <- file.path(work,"genes",gene);dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  if(file.exists(file.path(work,paste0("summary_",index,".csv")))) {
    cat("Validated smoke gene already finished: ",gene,"\n",sep="");return(invisible(NULL))
  }
  settings <- cfg$settings;settings$max_iter <- max(5000L,settings$max_iter)
  cohort <- x$cohorts[[gene]]
  map <- cfg$map[cfg$map$gene==gene,,drop=FALSE]
  args <- c(list(target_gene=if(nrow(map))map$expression_symbol else gene,
    tissue_priors=x$priors,project_dir=paths$code,datadir=cfg$datadir,
    previous_result=NULL,frozen_cohort=cohort,temp_dir=file.path(directory,"temp_plink")),
    settings[setdiff(names(settings),c("schema","package_version","cohort_source"))])
  if(nrow(map))args$target_gene_id <- map$stable_id
  started <- proc.time();out <- do.call(run_gene,args);elapsed <- proc.time()-started
  if(nrow(map))attr(out,"recovery_identity") <- as.list(map)
  attr(out,"em_iteration") <- x$iteration
  attr(out,"smoke_only") <- TRUE
  sre_validate(out,list(iteration=x$iteration,priors=x$priors,settings=cfg$settings),cohort,TRUE)
  if(!length(out) || !is.null(out$error)) stop("Smoke gene produced no validated fits")
  for(tissue in names(out))out[[tissue]]$fit_slide_prior$call <- NULL
  mb_save(out,file.path(directory,"result.rds"))
  comparison <- smoke_compare(out,readRDS(row$reference),x$priors)
  mb_save(comparison,file.path(directory,"comparison.csv"),TRUE)
  sm <- spe_summarize_gene(out,gene,x$priors)
  mb_save(sm,file.path(directory,"summary.rds"))
  summary <- data.frame(gene=gene,tissues=length(out),validation="PASS",
    comparison=if(all(comparison$comparison=="MATCH"))"MATCH" else "REVIEW",
    elapsed_seconds=unname(elapsed["elapsed"]),cpu_seconds=unname(sum(elapsed[c("user.self","sys.self","user.child","sys.child")],na.rm=TRUE)),
    job=Sys.getenv("SLURM_JOB_ID"),node=Sys.info()["nodename"],account=Sys.getenv("SLURM_JOB_ACCOUNT"),
    memory_request=Sys.getenv("SLURM_MEM_PER_NODE"),stringsAsFactors=FALSE,row.names=NULL)
  mb_save(summary,file.path(work,paste0("summary_",index,".csv")),TRUE)
  print(summary,row.names=FALSE)
}

if(sys.nframe()==0L) {
  a <- commandArgs(TRUE)
  paths <- smoke_paths(a[2],a[3],a[4])
  source(file.path(paths$code,"engine.R"));mb_load(paths$code)
  if(a[1]=="setup")smoke_setup(paths)
  else if(a[1]=="fit")smoke_fit(paths,as.integer(a[5]))
  else stop("Unknown smoke action")
}
