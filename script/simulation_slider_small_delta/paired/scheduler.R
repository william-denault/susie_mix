sd_submit <- function(plan,out) {
  if(!nzchar(Sys.which("sbatch"))) stop("Submit on RCC with Slurm available.")
  ids <- which(!file.exists(file.path(out,sprintf("rep_%04d/complete.rds",plan$loci$rep_id))))
  if(!length(ids)) return(sd_collect(plan,out))
  parallel <- as.integer(Sys.getenv("SD_PARALLEL","16"))
  stopifnot(is.finite(parallel),parallel>=1L)
  runner <- file.path(out,"run.sh")
  writeLines(c("#!/usr/bin/env bash","set -eo pipefail","umask 077",
    "module load R/4.2.0","module load gsl",
    "unset R_LIBS","export R_LIBS_USER=/nonexistent/slider_fixed_prior_library",
    "export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1",
    'if [[ -n "$SLURM_TMPDIR" ]]; then export TMPDIR="$SLURM_TMPDIR"; fi',
    paste("exec Rscript --vanilla",shQuote(script),'"$1"',shQuote(out))),runner)
  job <- function(stage,extra) {
    a <- c("--parsable",paste0("--account=",Sys.getenv("SD_ACCOUNT","pi-dfreedman")),
      "--partition=caslake","--qos=caslake","--cpus-per-task=1","--mem=24G",
      "--time=12:00:00",paste0("--job-name=","sdp_",stage),
      paste0("--chdir=",getwd()),
      paste0("--output=",out,"/",stage,"_%A_%a.log"),extra,runner,stage)
    r <- system2("sbatch",shQuote(a),stdout=TRUE)
    id <- sub(";.*","",tail(r,1))
    if (length(id)!=1L || !is.null(attr(r,"status")) || !grepl("^[0-9]+$",id))
      stop("Could not submit ",stage,". ",paste(r,collapse=" "))
    message(stage," job ",id)
    id
  }
  ranges <- split(ids,cumsum(c(TRUE,diff(ids)>1)))
  spec <- paste(vapply(ranges,function(i) if (length(i)>1) paste(range(i),collapse="-")
                  else as.character(i),""),collapse=",")
  id <- job("worker",sprintf("--array=%s%%%d",spec,min(length(ids),parallel)))
  job("report",paste0("--dependency=afterany:",id))
  invisible(out)
}
