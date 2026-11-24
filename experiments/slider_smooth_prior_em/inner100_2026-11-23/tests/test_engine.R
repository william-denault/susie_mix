# Native L=10 regression checks on the existing synthetic cached-expression fixture.
a <- commandArgs(TRUE)
patchcode <- normalizePath(a[1],winslash="/",mustWork=TRUE)
baseline <- normalizePath("output/slider_smooth_prior_em_midway3_2026-11-19",winslash="/",mustWork=TRUE)
# The baseline script reads commandArgs()[1]; source with the correct code binding.
commandArgs <- function(trailingOnly=FALSE) if(trailingOnly)baseline else base::commandArgs(FALSE)
source(file.path(baseline,"tests/test_engine.R"))
rm(commandArgs)
cache_before <- tools::md5sum(cache_files)
source(file.path(patchcode,"engine_capped.R"))
f <- formals(susieRSlidePrior::susie)
stopifnot(as.numeric(f$max_iter)==100,as.numeric(f$tol)==.001)
Sys.setenv(SMOOTH_NUMERICAL_POLICY_SHA256=paste(rep("a",64),collapse=""))
Sys.setenv(SMOOTH_PRIOR_FILE=file.path(work,"iteration_001/batches/batch_001/priors.csv"))
old_files <- list.files(file.path(work,"iteration_000/results"),full.names=TRUE)
old_md5 <- tools::md5sum(old_files)

# A previous strict pass can warm-start a real fit with default tolerance and cap.
seen <- 0L
fit_checked <- function(...) {
  args <- list(...)
  stopifnot(args$L==10,args$max_iter==100,args$tol==.001,!is.null(args$model_init))
  seen <<- seen+1L
  do.call(susieRSlidePrior::susie,args)
}
em_worker(work,60L,1L,60L,2L,file.path(work,"scratch"),fit_checked,extractor)
cp <- readRDS(file.path(work,"iteration_001/results/gene_000002.rds"))
stopifnot(seen==length(tissues),cp$complete,cp$settings$max_iter==100L,cp$settings$tol==.001,
          all(vapply(cp$tissues,function(z)z$status %in% c("ok","iteration_cap"),logical(1))))
for(z in cp$tissues)stopifnot(z$fit_slide_prior$niter<=100)

# Simulate cap exhaustion on native posterior output; keep converged=FALSE and use valid counts.
force_cap <- function(...) {
  z <- fit_checked(...);z$converged <- FALSE;z$niter <- 100L;z
}
em_worker(work,61L,1L,61L,3L,file.path(work,"scratch"),force_cap,extractor)
capfile <- file.path(work,"iteration_001/results/gene_000003.rds")
cap <- readRDS(capfile)
stopifnot(all(vapply(cap$tissues,function(z)z$status=="iteration_cap" && !z$fit_slide_prior$converged,logical(1))))
csv <- read.csv(file.path(work,"scratch/counts.csv"))
stopifnot(all(csv$status=="iteration_cap"),all(!csv$converged),all(csv$niter==100),all(csv$inner_tol==.001))
samplefit <- cap$tissues[[1]]$fit_slide_prior
bad <- samplefit;bad$niter <- 99L;reject(em_cap_status(bad,bad$delta_prior))
bad <- samplefit;bad$sigma2 <- NA_real_;reject(em_cap_status(bad,bad$delta_prior))

# A retry after output failure reuses the capped tissue checkpoints without another fit.
before <- tools::md5sum(capfile)
em_worker(work,61L,1L,61L,3L,file.path(work,"scratch"),
  fit_fun=function(...)stop("Capped tissue was refitted"),extractor=function(...)stop("Unnecessary extraction"))
stopifnot(identical(unname(before),unname(tools::md5sum(capfile))))

# The next pass warm-starts a previously capped fit normally.
em_worker(work,62L,2L,62L,3L,file.path(work,"scratch"),fit_checked,extractor)
stopifnot(identical(unname(old_md5),unname(tools::md5sum(old_files))))
stopifnot(identical(unname(tools::md5sum(cache_files)),unname(cache_before)))
cat("PASS: native warm starts across numerical budgets; capped fits labelled and counted; cap retry reuse; old fits unchanged.\n")
