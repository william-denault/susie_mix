# Native saved SuSiE posterior validation; no cluster data and no new fits.
args <- commandArgs(TRUE)
code <- normalizePath(args[1],winslash="/",mustWork=TRUE)
fixture <- normalizePath(args[2],winslash="/",mustWork=TRUE)
.libPaths(c(normalizePath("tmp/slider_prior_impl/library"),.libPaths()))
loadNamespace("susieRSlidePrior");loadNamespace("data.table")
source("output/slider_smooth_prior_em_midway3_2026-11-19/scan_core.R")
source("output/slider_smooth_prior_em_midway3_2026-11-19/slide_prior_em_utils.R")
source("output/slider_smooth_prior_em_inner100_midway3_2026-11-23/engine_capped.R")
source(file.path(code,"validate_saved_fit.R"))
work <- tempfile("finish_validation_",tmpdir="tmp");dir.create(work)
work <- normalizePath(work,winslash="/")
for(path in c("iteration_000/results","iteration_001/results","validation"))dir.create(file.path(work,path),recursive=TRUE)
file.copy(file.path(fixture,"model.rds"),file.path(work,"model.rds"))
for(it in 0:1)file.copy(file.path(fixture,sprintf("iteration_%03d/results/gene_000002.rds",it)),
                      file.path(work,sprintf("iteration_%03d/results/gene_000002.rds",it)))
cpfile <- file.path(work,"iteration_001/results/gene_000002.rds")
cp <- readRDS(cpfile)
cache <- readLines(file.path(fixture,"CACHE_ROOT"))
inputfile <- file.path(cache,"inputs/genes/gene_000002.rds")
priorfile <- file.path(fixture,"iteration_001/batches/batch_001/priors.csv")
stopifnot(ia_md5(priorfile)==cp$prior_md5,ia_md5(inputfile)==cp$input_md5)
directory <- file.path(work,"validation")
write.csv(data.frame(index=cp$index,iteration=cp$iteration,stage=cp$stage,batch=cp$batch,
  config_sha256=cp$config_sha256,numerical_policy_sha256=cp$numerical_policy_sha256,
  input_file=inputfile,prior_file=priorfile),file.path(directory,"expected_identity.csv"),row.names=FALSE)
prior <- read.csv(priorfile)
rows <- lapply(names(cp$tissues),function(tissue) {
  z <- cp$tissues[[tissue]];fit <- z$fit_slide_prior
  counts <- colSums(spe_fit_counts(fit,spe_prior(prior,tissue),require_converged=FALSE))
  data.frame(index=cp$index,gene=cp$gene,tissue=tissue,stage=cp$stage,status=z$status,
    fit_policy="capped100",inner_max_iter=100L,inner_tol=.001,n=z$n,n_snps=z$n_snps,
    converged=fit$converged,niter=fit$niter,elbo=tail(fit$elbo,1),active=sum(fit$V>0),
    free_mass=sum(counts),setNames(as.list(counts),spe_columns()),check.names=FALSE)
})
expected <- do.call(rbind,rows)
write.csv(expected,file.path(directory,"expected_counts.csv"),row.names=FALSE)
before <- tools::md5sum(cpfile)
stopifnot(validate_saved_fit(work,directory)$valid,identical(before,tools::md5sum(cpfile)))
# A serialization/irrelevant annotation change is reusable only if all scientific
# values, identities and counts still agree with the original receipt.
cp$annotation_for_test <- "changed bytes";saveRDS(cp,cpfile)
stopifnot(validate_saved_fit(work,directory)$valid)
reject <- function(expr)stopifnot(inherits(tryCatch({force(expr);NULL},error=identity),"error"))
bad <- expected;bad$w_09[1] <- bad$w_09[1]+.01
write.csv(bad,file.path(directory,"expected_counts.csv"),row.names=FALSE)
reject(validate_saved_fit(work,directory))
write.csv(expected,file.path(directory,"expected_counts.csv"),row.names=FALSE)
cp$complete <- FALSE;saveRDS(cp,cpfile);reject(validate_saved_fit(work,directory))
cp$complete <- TRUE;cp$prior_md5 <- "wrong";saveRDS(cp,cpfile);reject(validate_saved_fit(work,directory))
cat("PASS: native posterior validation; equivalent bytes accepted; changed counts, incomplete fits and wrong priors rejected.\n")
cat("Fixture:",work,"\n")
