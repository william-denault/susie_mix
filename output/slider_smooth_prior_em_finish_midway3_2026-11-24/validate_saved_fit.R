# Read-only validation. Never rewrites the fit or runs SuSiE/PLINK.
validate_saved_fit <- function(root, directory) {
  identity <- read.csv(file.path(directory,"expected_identity.csv"),stringsAsFactors=FALSE)
  expected <- read.csv(file.path(directory,"expected_counts.csv"),stringsAsFactors=FALSE)
  stopifnot(nrow(identity)==1L)
  id <- as.list(identity[1,])
  model <- readRDS(file.path(root,"model.rds"))
  settings <- model$settings;settings$max_iter <- 100L;settings$tol <- .001
  cp <- readRDS(file.path(root,sprintf("iteration_%03d",id$iteration),"results",sprintf("gene_%06d.rds",id$index)))
  prior <- read.csv(id$prior_file,stringsAsFactors=FALSE);spe_validate_priors(prior)
  stopifnot(isTRUE(cp$complete), identical(cp$config_sha256,id$config_sha256),
    cp$index==id$index,cp$iteration==id$iteration,cp$stage==id$stage,cp$batch==id$batch,
    identical(cp$fit_policy,"capped100"),identical(cp$settings,settings),
    identical(cp$numerical_policy_sha256,id$numerical_policy_sha256),
    cp$input_md5==ia_md5(id$input_file),cp$prior_md5==ia_md5(id$prior_file),
    identical(prior$tissue,model$tissues),identical(names(cp$tissues),model$tissues),
    identical(expected$tissue,model$tissues),all(expected$gene==cp$gene),
    all(expected$index==id$index),all(expected$stage==id$stage),
    all(expected$fit_policy=="capped100"),all(expected$inner_max_iter==100),all(expected$inner_tol==.001))
  input <- readRDS(id$input_file)
  stopifnot(cp$gene==input$metadata$gene,cp$index==input$metadata$index)
  previous <- readRDS(file.path(root,sprintf("iteration_%03d",id$iteration-1),"results",sprintf("gene_%06d.rds",id$index)))
  stopifnot(isTRUE(previous$complete),previous$index==cp$index,previous$input_md5==cp$input_md5,
    identical(previous$config_sha256,cp$config_sha256),identical(names(previous$tissues),model$tissues))
  same <- function(a,b,tolerance=1e-10) {
    stopifnot(length(a)==length(b),identical(unname(is.na(a)),unname(is.na(b))))
    ok <- !is.na(a)
    stopifnot(all(is.finite(a[ok])),all(is.finite(b[ok])),
              all(abs(a[ok]-b[ok])<=tolerance*pmax(1,abs(a[ok]),abs(b[ok]))))
  }
  skipped <- c("too_few_samples","zero_phenotype_variance","no_snps_after_global_qc",
    "no_snps_after_tissue_qc","expression_missing","annotation_missing","ambiguous_recovery_annotation")
  max_difference <- 0
  for(j in seq_along(model$tissues)) {
    tissue <- model$tissues[j];saved <- cp$tissues[[tissue]];z <- expected[j,]
    stopifnot(identical(saved$status,z$status))
    if(saved$status %in% c("ok","iteration_cap")) {
      fit <- saved$fit_slide_prior;w <- spe_prior(prior,tissue)
      stopifnot(identical(em_cap_status(fit,w),saved$status),
        identical(saved$sample_ids,previous$tissues[[tissue]]$sample_ids),
        identical(saved$snps,previous$tissues[[tissue]]$snps),
        identical(isTRUE(fit$converged),isTRUE(z$converged)))
      counts <- colSums(spe_fit_counts(fit,w,require_converged=FALSE))
      same(fit$niter,z$niter);same(tail(fit$elbo,1),z$elbo)
      same(sum(fit$V>0),z$active)
    } else {
      stopifnot(saved$status %in% skipped,is.null(saved$fit_slide_prior))
      counts <- rep(0,17)
    }
    same(saved$n,z$n);same(saved$n_snps,z$n_snps)
    target <- as.numeric(z[1,spe_columns()]);same(counts,target);same(sum(counts),z$free_mass)
    max_difference <- max(max_difference,max(abs(counts-target)))
  }
  data.frame(valid=TRUE,reason="Saved posterior counts, audits and frozen inputs match the original receipt",
             max_count_difference=max_difference,stringsAsFactors=FALSE)
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE);stopifnot(length(args)==2L)
  root <- args[1];directory <- args[2]
  for(n in c("scan_core.R","slide_prior_em_utils.R","load_slider.R"))source(file.path(root,"code",n))
  load_slider(root,file.path(root,"code"));data.table::setDTthreads(1L)
  source(file.path(root,"inner100_2026-11-23/code/engine_capped.R"))
  result <- tryCatch(validate_saved_fit(root,directory),error=function(e)
    data.frame(valid=FALSE,reason=conditionMessage(e),max_count_difference=NA_real_))
  write.csv(result,file.path(directory,"validation_result.csv"),row.names=FALSE)
  print(result,row.names=FALSE)
}
