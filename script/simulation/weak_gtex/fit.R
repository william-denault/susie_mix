# GTEx scan calls. Source fit_models.R for the tested RCC library resolver.
# The original additive driver is script/scan_tissue_attempt/workhorse.R
# at 664a9b1f7 (18 September). The RCC inventory dates all 18,468 baseline
# results to 18-22 September. Later workhorse revisions changed min_abs_corr.
# The fixed-prior Slider driver reads its settings and weights from the scan.
wg_fit_settings <- function(max_iter=100L, tol=1e-4) {
  stopifnot(length(max_iter)==1L, length(tol)==1L,
            (max_iter==100L && tol==1e-4) || (max_iter==1000L && tol==1e-5))
  list(L=10L, standardize=FALSE, estimate_prior_method="EM", min_obs=5L,
       min_abs_corr=.5, delta_grid=seq(-1,1,length.out=17L), seed=1L,
       max_iter=as.integer(max_iter), tol=as.numeric(tol))
}

wg_scan_profile <- function(root="slider_fit_npmle_unimod") {
  paths <- file.path(root, c("current/manifest.rds", "current/fit_provenance.csv",
      "current/npmle/priors.csv", "current/SCAN_COMPLETE.rds", "runtime/scan/fit_helpers.R"))
  if (!all(file.exists(paths))) stop("Missing GTEx scan inputs: ",
                                    paste(paths[!file.exists(paths)], collapse=", "))
  m <- readRDS(paths[1])
  done <- readRDS(paths[4])
  stopifnot(isTRUE(done$complete), identical(done$run_id,m$run_id),
            nrow(m$genes)==18263L, length(m$tissues)==27L,
            identical(m$environment$slider,"0.3.0"))
  helper <- "scan/fit_helpers.R"
  if (!(helper %in% names(m$code)) ||
      unname(tools::md5sum(paths[5])) != m$code[[helper]])
    stop("The GTEx fit helper differs from the frozen scan manifest.")
  expected <- c(wg_fit_settings(),list(min_n_rec=5L,min_maf=.05,hwe_thresh=1e-8,
                                     cis_window=500000))
  for (field in names(expected)) {
    if (!isTRUE(all.equal(m$settings[[field]],expected[[field]], tolerance=1e-12)))
      stop("Review deployment change in GTEx setting ", field, ".")
  }
  audit <- read.csv(paths[2],stringsAsFactors=FALSE)
  audit <- unique(audit[audit$method=="npmle",c("index","gene","fit_max_iter","fit_tol")])
  stopifnot(!anyNA(audit), !anyDuplicated(audit$index),
            setequal(audit$index,m$genes$index))
  audit <- audit[match(m$genes$index,audit$index),]
  stopifnot(all(audit$gene==m$genes$gene),!anyDuplicated(audit$gene),
            all(with(audit,(fit_max_iter==100L & fit_tol==1e-4) |
                           (fit_max_iter==1000L & fit_tol==1e-5))))
  # Verify the CSV but use the RDS vectors at their original precision.
  table <- m$priors$npmle
  disk <- read.csv(paths[3],stringsAsFactors=FALSE)
  cols <- sprintf("w_%02d",1:17)
  w <- as.matrix(table[cols])
  stopifnot(!anyDuplicated(table$tissue),identical(table$tissue,m$tissues),
            identical(disk$tissue,table$tissue),is.numeric(w),
            all(is.finite(w)),all(w>=0),all(w[,9L]>0),
            max(abs(rowSums(w)-1))<1e-8,max(abs(w-as.matrix(disk[cols])))<1e-12)
  rownames(w) <- table$tissue
  omit <- c("Kidney","Ovary","Prostate","Testis","Uterus","Vagina")
  stopifnot(all(omit %in% rownames(w)))
  list(genes=audit[c("gene","fit_max_iter","fit_tol")],
       priors=w[!rownames(w) %in% omit,,drop=FALSE],
       settings=m$settings, files=paths)
}

wg_load_models <- function(bundle=NULL, libraries=NULL, setup=FALSE) {
  versions <- sd_load_models(bundle=bundle, setup=setup, libraries=libraries,
                             need_data_table=TRUE)
  # The additive workhorse does not override these package defaults.
  defaults <- formals(susieR::susie)
  stopifnot(defaults$max_iter==100,defaults$tol==.001,defaults$coverage==.95,
            defaults$n_purity==100,formals(susieRSlidePrior::susie)$coverage==.95)
  versions
}

# Use the frozen GTEx helper unchanged. Evaluate it privately so it cannot
# override any other em_fit or extraction functions in an interactive session.
wg_em_fit <- local({
  path <- "slider_fit_npmle_unimod/runtime/scan/fit_helpers.R"
  e <- new.env(parent=baseenv())
  function(...) {
    if (!exists("em_fit",envir=e,inherits=FALSE)) sys.source(path,envir=e)
    e$em_fit(...)
  }
})

wg_fit <- function(X,y,w,settings=wg_fit_settings()) {
  stopifnot(is.matrix(X),is.numeric(X),ncol(X)>0L,nrow(X)==length(y),
            is.numeric(y),all(is.finite(y)),var(y)>0,is.numeric(w),
            length(w)==17L,all(is.finite(w)),all(w>=0),abs(sum(w)-1)<1e-8)
  if (is.null(colnames(X))) colnames(X) <- paste0("s",seq_len(ncol(X)))
  storage.mode(X) <- "double"
  y <- as.numeric(y)
  # Mirror the permutation before the first SuSiE call. This matters if
  # the package samples columns for purity in a large credible set.
  had_seed <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if (had_seed) saved <- .GlobalEnv$.Random.seed
  on.exit(if (had_seed) assign(".Random.seed",saved,envir=.GlobalEnv) else
    rm(list=".Random.seed",envir=.GlobalEnv),add=TRUE)
  set.seed(settings$seed)
  invisible(sample(y))
  # The September additive scan kept low-purity sets. Slider applied 0.50
  # internally. Both arms receive the same strict reporting cutoff in score.R.
  additive <- susieR::susie(X,y,L=settings$L,standardize=settings$standardize,
      estimate_prior_method=settings$estimate_prior_method,
      min_abs_corr=0,verbose=FALSE)
  additive$call <- NULL
  slider <- function(prior) {
    set.seed(settings$seed)
    f <- wg_em_fit(X,y,prior,settings,warm=NULL)
    stopifnot(isTRUE(all.equal(as.numeric(f$delta_prior),prior,tolerance=1e-10)),
      all(f$delta_grid==settings$delta_grid),
      identical(dim(f$alpha_delta),c(dim(f$alpha),17L)))
    f
  }
  # Only the weights change. Keep the entire grid, min_obs rule and engine.
  zero <- slider(as.numeric(settings$delta_grid==0))
  stopifnot(all(zero$delta==0))
  fits <- list(additive=additive, zero=zero, npmle=slider(as.numeric(w)))
  for (f in fits) {
    stopifnot(identical(colnames(f$alpha),colnames(X)),all(is.finite(f$elbo)),
              length(f$elbo)>0L,length(f$pip)==ncol(X),all(is.finite(f$pip)),
              is.finite(f$sigma2),f$sigma2>0)
  }
  fits
}
