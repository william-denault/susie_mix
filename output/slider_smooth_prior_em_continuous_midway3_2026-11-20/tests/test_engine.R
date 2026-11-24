# Run from the repository root. The baseline regression test uses native L=10 fits.
a <- commandArgs(TRUE)
base <- normalizePath(if(length(a)) a[1] else "output/slider_smooth_prior_em_midway3_2026-11-19",winslash="/",mustWork=TRUE)
adapter <- normalizePath(if(length(a)>1) a[2] else "experiments/slider_smooth_prior_em/continuous_2026-11-20",winslash="/",mustWork=TRUE)
Sys.unsetenv("SMOOTH_PRIOR_FILE")
source(file.path(base,"tests/test_engine.R"))
baseline_fit <- em_fit
source(file.path(adapter,"engine.R"))
stopifnot(identical(body(em_fit),body(baseline_fit)))

# The completed native fit is reused without touching its contents or refitting.
old_file <- file.path(work,"iteration_000/results/gene_000001.rds")
old_hash <- tools::md5sum(old_file)
old_prior <- file.path(work,"iteration_000/batches/batch_001/priors.csv")
Sys.setenv(SMOOTH_PRIOR_FILE=old_prior)
em_worker(work,1L,0L,1L,1L,file.path(work,"scratch"),
          fit_fun=function(...)stop("A completed fit was unnecessarily rerun"),
          extractor=function(...)stop("A completed fit was unnecessarily extracted"))
# em_worker republishes the completed checkpoint but it contains identical data.
stopifnot(identical(unname(tools::md5sum(old_file)),unname(old_hash)))

# Resume a partially checkpointed gene using exactly its frozen original prior.
partial_file <- file.path(work,"iteration_000/results/gene_000002.rds")
part <- readRDS(partial_file);part$complete <- FALSE
first_tissue <- names(part$tissues)[1]
kept_tissue <- part$tissues[[first_tissue]]
part$tissues <- part$tissues[1]
saveRDS(part,partial_file,compress="gzip")
em_worker(work,1L,0L,1L,2L,file.path(work,"scratch"),extractor=extractor)
resumed <- readRDS(partial_file)
stopifnot(resumed$complete,identical(resumed$tissues[[first_tissue]],kept_tissue))

# A later pass takes an external immutable prior snapshot, with no batch directory.
external <- file.path(work,"external_prior.csv")
write.csv(P2,external,row.names=FALSE)
Sys.setenv(SMOOTH_PRIOR_FILE=external)
stopifnot(!dir.exists(file.path(work,"iteration_002/batches/batch_099")))
em_worker(work,99L,2L,99L,1L,file.path(work,"scratch"),extractor=extractor)
fit <- readRDS(file.path(work,"iteration_002/results/gene_000001.rds"))
stopifnot(fit$complete,fit$stage==99L,fit$prior_md5==ia_md5(external),
          all(vapply(fit$tissues,function(z)z$fit_slide_prior$converged,logical(1))),
          all(vapply(fit$tissues,function(z)nrow(z$fit_slide_prior$alpha)==10L,logical(1))),
          all(vapply(fit$tissues,`[[`,logical(1),"em_warm_started")))
Sys.unsetenv("SMOOTH_PRIOR_FILE")
cat("PASS: identical L=10 fitter; completed-fit reuse; partial-checkpoint reuse; external frozen priors; prior-pass warm starts.\n")
