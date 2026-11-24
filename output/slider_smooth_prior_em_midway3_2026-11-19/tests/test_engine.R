a <- commandArgs(TRUE)
code <- normalizePath(if(length(a))a[1]else"experiments/slider_smooth_prior_em/midway3_2026-11-19",winslash="/",mustWork=TRUE)
for(n in c("scan_core.R","slide_prior_em_utils.R","prepare.R","engine.R"))source(file.path(code,n))
reject <- function(expr)stopifnot(inherits(tryCatch({force(expr);NULL},error=identity),"error"))
invisible(loadNamespace("data.table"))
.libPaths(c("tmp/package_restore_source_20261116/library","tmp/slider_prior_impl/library",.libPaths()))
invisible(loadNamespace("susieRSlidePrior"))
cache <- normalizePath("tmp/l1_workflow_b494312d3c77/cache",winslash="/",mustWork=TRUE)
work <- tempfile("smooth_em_R_",tmpdir=normalizePath("tmp",winslash="/"));dir.create(work)
for(d in c("code","inputs","environment","scratch"))dir.create(file.path(work,d))
invisible(file.copy(list.files(code,pattern="[.]R$",full.names=TRUE),file.path(work,"code")))
writeLines(cache,file.path(work,"CACHE_ROOT"));writeLines("cache_config",file.path(work,"CACHE_CONFIG_SHA256"))
writeLines("test_config",file.path(work,"CONFIG_SHA256"))
writeLines(dirname(getNamespaceInfo("susieRSlidePrior","path")),file.path(work,"environment/library.path"))
ready <- readRDS(file.path(cache,"inputs/READY.rds"));tissues <- ready$tissues
mass <- dnorm(spe_grid(),.125,.2);mass <- mass/sum(mass)
comparison <- list(settings=list(p_cutoff=.01),diagnostics=data.frame(tissue=tissues,model="Smooth",accepted=TRUE),
  weights=do.call(rbind,lapply(tissues,function(t)data.frame(tissue=t,model="Smooth",delta=spe_grid(),
    fitted_mass=mass,starting_weight=.95*mass+.05/17))))
saveRDS(comparison,file.path(work,"inputs/source_comparison.rds"))
P <- make_initial_priors(comparison,tissues)
stopifnot(max(abs(as.numeric(P[1,spe_columns()])-(.8*mass+.2/17)))<1e-12,
  all(as.matrix(P[spe_columns()])>=1/85),all(abs(rowSums(P[spe_columns()])-1)<1e-12))
bad <- comparison;bad$settings$p_cutoff <- .001;reject(make_initial_priors(bad,tissues))
bad <- comparison;bad$diagnostics$accepted[1] <- FALSE;reject(make_initial_priors(bad,tissues))
cache_files <- list.files(file.path(cache,"inputs"),recursive=TRUE,full.names=TRUE)
before <- tools::md5sum(cache_files)
prepare_run(work)
model <- readRDS(file.path(work,"model.rds"))
stopifnot(model$settings$L==10L,model$settings$min_obs==5L,model$settings$max_iter==5000L)
set.seed(35);n <- 120L;G <- matrix(rbinom(n*12,2,.35),n,12)
colnames(G) <- sprintf("chr1_%d_A_C_b38_C",1:12*100);rownames(G) <- sprintf("GTEX-%05d",1:n)
extracts <- 0L
extractor <- function(meta,ready,settings,scratch) {
  extracts <<- extracts+1L
  qc <- ia_qc(G,settings$min_maf,settings$hwe_thresh)
  list(X=qc$X,audit=list(n_extracted=ncol(G),n_retained=ncol(qc$X)))
}
batch <- function(it,P) {
  d <- file.path(work,sprintf("iteration_%03d",it),"batches/batch_001")
  dir.create(d,recursive=TRUE);write.csv(P,file.path(d,"priors.csv"),row.names=FALSE)
}
batch(0,P)
reject(em_worker(work,1L,0L,1L,1L,file.path(work,"scratch"),extractor=function(...)stop("Simulated extraction failure")))
stopifnot(!file.exists(file.path(work,"iteration_000/results/gene_000001.rds")))
em_worker(work,1L,0L,1L,1L,file.path(work,"scratch"),extractor=extractor)
record <- readRDS(file.path(work,"iteration_000/results/gene_000001.rds"))
stopifnot(record$complete,all(vapply(record$tissues,function(x)x$fit_slide_prior$converged,logical(1))),
          all(vapply(record$tissues,function(x)nrow(x$fit_slide_prior$alpha)==10L,logical(1))))
calls <- extracts;em_worker(work,1L,0L,1L,1L,file.path(work,"scratch"),extractor=extractor)
stopifnot(extracts==calls)
fail_once <- TRUE;warm_seen <- FALSE
fit_fun <- function(...) {
  args <- list(...);warm_seen <<- warm_seen || !is.null(args$model_init)
  fit <- do.call(susieRSlidePrior::susie,args)
  if(fail_once) {fail_once <<- FALSE;fit$converged <- FALSE}
  fit
}
reject(em_worker(work,1L,0L,1L,2L,file.path(work,"scratch"),fit_fun,extractor))
cp <- readRDS(file.path(work,"iteration_000/results/gene_000002.rds"))
stopifnot(!cp$complete,cp$tissues[[1]]$status=="not_converged")
em_worker(work,1L,0L,1L,2L,file.path(work,"scratch"),fit_fun,extractor);stopifnot(warm_seen)
em_worker(work,1L,0L,1L,3L,file.path(work,"scratch"),extractor=extractor)
P2 <- P;P2[spe_columns()] <- .8*P[spe_columns()]+.2/17
batch(1,P2)
em_worker(work,2L,1L,1L,1L,file.path(work,"scratch"),extractor=extractor)
cp <- readRDS(file.path(work,"iteration_001/results/gene_000001.rds"))
stopifnot(cp$complete,all(vapply(cp$tissues,`[[`,logical(1),"em_warm_started")))
for(t in tissues) {
  count <- spe_fit_counts(cp$tissues[[t]]$fit_slide_prior,spe_prior(P2,t))
  stopifnot(identical(dim(count),c(10L,17L)))
}
# Forced-additive SNPs contribute no slider-prior mass, as in the previous EM.
X <- G;X[,1] <- c(rep(0,70),rep(2,49),1)
fit <- em_fit(X,rnorm(n)+G[,2],as.numeric(P[1,spe_columns()]),model$settings)
counts <- spe_fit_counts(fit,as.numeric(P[1,spe_columns()]))
stopifnot(fit$delta_forced[1],abs(sum(counts)-sum(fit$alpha[fit$V>0,!fit$delta_forced,drop=FALSE]))<1e-7)
stopifnot(identical(unname(tools::md5sum(cache_files)),unname(before)))
cat("PASS: exact 20% initialization; cached QC; actual native L=10 fits; same-stage resume; warm retry; changed-prior warm start; forced-SNP count exclusion; cache untouched.\n")
cat("Fixture:",work,"\n")
