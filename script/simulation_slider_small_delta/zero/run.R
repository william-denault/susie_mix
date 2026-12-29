#!/usr/bin/env Rscript
# Add exactly one new condition to the completed uniform-prior experiment.
# Run from the same susie_mix root as the original RCC submission.
options(stringsAsFactors = FALSE, warn = 1)
Sys.umask("0077")
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
folder <- dirname(script)
action <- commandArgs(TRUE)[1]
if (!action %in% c("preflight", "full", "worker", "report", "test"))
  stop("Use preflight, full, report or test. Only full submits jobs.")
engine <- "delta_uniform"
if (action == "test" && !dir.exists(engine)) engine <- dirname(folder)
previous <- "output/slider_small_delta/uniform_full"
previous_summary <- file.path(previous, "summary")
out <- if (action == "test") tempfile("zero_test_") else "output/slider_small_delta/uniform_zero"
parts <- paste0(c("design","genotypes","fit_models","metrics","summaries","uniform"), ".R")
for (f in parts) source(file.path(engine, f))

# sd_cell() calls sd_simulate() in this process. Keep the archived engine intact.
# Each genotype column is standardized exactly as in the nonzero experiment.
sd_simulate <- function(X, draw, cell) {
  stopifnot(cell$magnitude == 0, cell$scenario == "0.00")
  i <- seq_len(cell$k)
  j <- draw$snps[i]
  G <- X[, j, drop = FALSE]
  u <- drop(scale(G) %*% draw$b[i])
  v <- var(u)
  if (!is.finite(v) || v < 1e-12) return(NULL)  # exact cancellation in LD
  signal <- sqrt(cell$pve / v) * u
  stopifnot(abs(var(signal) - cell$pve) < 1e-8)
  list(y = signal + sqrt(1-cell$pve)*draw$noise, truth = j, delta = rep(0,cell$k),
       beta_sign = draw$b[i], maf = pmin(colMeans(G)/2, 1-colMeans(G)/2))
}

hash <- function(path) unname(tools::md5sum(path))
zero_plan <- function() {
  p <- readRDS(file.path(previous,"plan.rds"))
  stopifnot(identical(p$settings, sd_settings("full","uniform")),
            identical(p$design, sd_design(p$settings)), identical(p$priors, sd_uniform_prior()),
            identical(p$loci$rep_id, 1:400))
  # Recheck the archived simulation inputs against the uniform run itself.
  file <- file.path(previous_summary,"replicates.rds")
  a <- readRDS(file)
  stopifnot(nrow(a$performance)==148800L)
  e <- subset(a$effects, method=="additive" & k==4 & pve==.10 & scenario=="mixed")
  truth <- e[order(e$rep_id,e$causal),c("rep_id","causal","delta","beta_sign","maf")]
  qc <- read.csv(file.path(previous_summary,"loci_qc.csv"))
  stopifnot(identical(truth$rep_id, rep(1:400, each=4)), identical(qc$rep_id, 1:400))
  p$reference <- list(qc=qc, truth=truth, md5=hash(file))
  d <- subset(p$design, scenario=="0.05")
  d$matched_cell <- d$cell
  d$cell <- 125:140
  d$magnitude <- 0
  d$scenario <- "0.00"
  p$design <- d
  p$launcher <- hash(script)
  p
}

check_fit <- function(p) {
  stopifnot(identical(hash(script),p$launcher),
            identical(hash(file.path(engine,parts)),unname(p$hashes[parts])),
            identical(p$r_version,as.character(getRversion())),
            identical(p$versions,sd_load_models(libraries=p$libraries)))
  fi <- file.info(p$source$files$path)
  stopifnot(all(fi$size == p$source$files$bytes), all(as.numeric(fi$mtime) == p$source$files$mtime))
  data.table::setDTthreads(1L)
}

save_atomic <- function(x,path) {
  tmp <- tempfile(tmpdir=dirname(path))
  on.exit(unlink(tmp))
  saveRDS(x,tmp)
  if (!file.rename(tmp,path)) stop("Could not write ",path)
}

checkpoint <- function(ids) file.path(out,sprintf("rep_%04d.rds",ids))
fit_zero <- function(p,id,g) {
  draw <- sd_draw(g,id,p$settings)
  if (action!="test") sd_validate_draw(p$reference,id,g,draw)
  ans <- lapply(seq_len(nrow(p$design)),function(i) {
    row <- p$design[i,]
    # Retain the fit RNG seed of the corresponding |delta| = 0.05 cell.
    cell <- row$cell
    row$cell <- row$matched_cell
    message("Replicate ",id,", K ",row$k,", PVE ",row$pve,", delta 0")
    t0 <- proc.time()[3]
    z <- sd_cell(g,draw,row,p$loci[id,],p$priors,p$settings)
    if (is.null(z$skipped)) z$performance$cell <- z$effects$cell <- cell
    z$timing <- data.frame(rep_id=id,cell=cell,seconds=unname(proc.time()[3]-t0),
                           status=if (is.null(z$skipped)) "ok" else z$skipped)
    z
  })
  save_atomic(ans,checkpoint(id))
}

collect <- function(p) {
  paths <- checkpoint(p$loci$rep_id)
  if (any(!file.exists(paths))) stop("Missing workers: ",paste(which(!file.exists(paths)),collapse=", "))
  fits <- do.call(c,lapply(paths,readRDS))
  join <- function(key) sd_bind(Filter(Negate(is.null),lapply(fits,"[[",key)))
  timing <- join("timing")
  a <- join("performance")
  e <- join("effects")
  ids <- function(x) paste(x$rep_id,x$cell)
  stopifnot(nrow(timing)==length(paths)*nrow(p$design), !anyDuplicated(ids(timing)),
            all(a$scenario=="0.00"),all(e$delta==0),sum(a$k)==nrow(e),
            sum(a$recovered)==sum(e$recovered),all(a$cell %in% p$design$cell))
  for (m in c("additive","slider","mix"))
    stopifnot(identical(ids(a[a$method==m,]),ids(timing[timing$status=="ok",])))
  zero_summary <- file.path(out,"summary")
  dir.create(zero_summary,showWarnings=FALSE)
  save_atomic(list(performance=a,effects=e),file.path(zero_summary,"replicates.rds"))
  csv <- function(x,file) write.csv(x,file.path(zero_summary,file),row.names=FALSE)
  csv(timing,"timing.csv")
  csv(sd_performance(a,TRUE),"pooled.csv")
  csv(sd_performance(a),"by_causal_count_and_pve.csv")
  message(nrow(a)," completed fits, ",sum(timing$status!="ok")," zero-variance phenotypes omitted.")
  if (action!="test" && file.exists(file.path(folder,"combine.R"))) {
    stopifnot(identical(hash(file.path(previous_summary,"replicates.rds")),p$reference$md5))
    source(file.path(folder,"combine.R"),local=TRUE)
    combine_zero(previous_summary,zero_summary,folder)
  }
  message("Results in ",zero_summary)
}

submit <- function(p) {
  ids <- which(!file.exists(checkpoint(p$loci$rep_id)))
  if (!length(ids)) return(collect(p))
  runner <- file.path(out,"run.sh")
  writeLines(c("#!/usr/bin/env bash","set -eo pipefail","umask 077",
    "module load R/4.2.0","module load gsl","unset R_LIBS",
    "export R_LIBS_USER=/nonexistent/slider_fixed_prior_library",
    "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1",
    'if [[ -n "$SLURM_TMPDIR" ]]; then export TMPDIR="$SLURM_TMPDIR"; fi',
    paste("exec Rscript --vanilla",shQuote(script),'"$1"')),runner)
  job <- function(stage,dependency) {
    args <- c("--parsable",paste0("--account=",Sys.getenv("SD_ACCOUNT","pi-dfreedman")),
      "--partition=caslake","--qos=caslake","--cpus-per-task=1","--mem=24G",
      "--time=04:00:00",paste0("--job-name=zero_",stage),paste0("--chdir=",getwd()),
      paste0("--output=",normalizePath(out),"/",stage,"_%A_%a.log"),dependency,runner,stage)
    log <- system2("sbatch",shQuote(args),stdout=TRUE)
    id <- sub(";.*","",tail(log,1))
    if (!is.null(attr(log,"status")) || length(id)!=1L || !grepl("^[0-9]+$",id))
      stop("Could not submit ",stage)
    message(stage," job ",id)
    id
  }
  cap <- as.integer(Sys.getenv("SD_PARALLEL","16"))
  stopifnot(cap>0)
  spec <- if (length(ids)==400L) "1-400" else paste(ids,collapse=",")
  id <- job("worker",sprintf("--array=%s%%%d",spec,min(cap,length(ids))))
  invisible(job("report",paste0("--dependency=afterany:",id)))
}

if (action %in% c("preflight","full","test")) {
  p <- zero_plan()
  if (action=="test") {
    print(sd_load_models(bundle=engine))
    dir.create(out)
    p$loci <- p$loci[1:2,]
    p$design <- subset(p$design,pve==.2 & k %in% c(1,4))
    for (id in 1:2) {
      set.seed(200+id)
      x <- matrix(rbinom(500*25,2,.3),500)
      colnames(x) <- paste0("s",seq_len(ncol(x)))
      fit_zero(p,id,list(X=x,eligible=seq_len(ncol(x))))
    }
    collect(p)
    message("Synthetic checks passed. No jobs submitted.")
  } else {
    check_fit(p)
    message("400 matched GTEx loci x 16 additive phenotypes = 6,400 datasets, 19,200 fits.")
    if (action=="preflight") {
      message("Preflight passed. No jobs submitted.")
    } else {
      dir.create(out,recursive=TRUE,showWarnings=FALSE)
      path <- file.path(out,"plan.rds")
      if (file.exists(path)) stopifnot(identical(p,readRDS(path))) else save_atomic(p,path)
      write.csv(p$design,file.path(out,"design.csv"),row.names=FALSE)
      submit(p)
    }
  }
} else {
  p <- readRDS(file.path(out,"plan.rds"))
  if (action=="report") {
    collect(p)
  } else {
    id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
    stopifnot(id %in% p$loci$rep_id)
    if (!file.exists(checkpoint(id))) {
      check_fit(p)
      fit_zero(p,id,sd_load_genotypes(p$source,p$loci[id,],p$settings$n,p$settings$min_obs))
    }
  }
}
