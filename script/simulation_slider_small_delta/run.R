#!/usr/bin/env Rscript
# Run from susie_mix, e.g. Rscript --vanilla small_delta/run.R pilot
# The only scheduler submissions are the explicit pilot and full commands.
options(stringsAsFactors=FALSE, warn=1)
Sys.umask("0077")
args <- commandArgs(TRUE)
script <- normalizePath(sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1]))
folder <- dirname(script)
for (f in c("design","genotypes","fit_models","metrics","summaries","plot"))
  source(file.path(folder,paste0(f,".R")))
profile_file <- file.path(folder,"profile.txt")
fixed_profile <- if (file.exists(profile_file)) readLines(profile_file,n=1L) else NULL
if (file.exists(file.path(folder,"uniform.R"))) source(file.path(folder,"uniform.R"))
action <- if(length(args)) args[1] else "help"
if (action=="help") {
  cat("Rscript --vanilla",script,"preflight|pilot|full|test",
      if (is.null(fixed_profile)) "[previous|gtex|uniform]" else "(uniform priors)",
      "\nUse report RUN_DIRECTORY to rebuild the summaries.\n")
  quit(status=0)
}

sd_save <- function(object,path) {
  tmp <- tempfile("pending-",tmpdir=dirname(path))
  on.exit(unlink(tmp))
  saveRDS(object,tmp)
  if (!file.rename(tmp,path)) stop("Could not save ",path)
}

sd_generate_plan <- function(mode,profile) {
  s <- sd_settings(mode,profile)
  versions <- sd_load_models(bundle=folder,setup=TRUE,need_data_table=mode!="test")
  print(versions)
  uniform <- identical(profile,"uniform")
  w <- if (uniform) sd_uniform_prior() else sd_priors(file.path(folder,"npmle.csv"))
  if (mode=="test") {
    src <- NULL
    loci <- data.frame(rep_id=1:2,geno_seed=1:2,gene="synthetic")
  } else {
    if (!requireNamespace("data.table",quietly=TRUE)) stop("data.table is required on RCC")
    data.table::setDTthreads(1L)
    genes <- file.path(folder,"genes_protein_coding.txt")
    if (!file.exists(genes)) genes <- file.path("data","genes_protein_coding.txt")
    src <- sd_genotype_source(gene_file=genes)
    loci <- sd_locus_plan(src,s$n_rep,s$seed)
  }
  if (uniform) {
    loci$prior_tissue <- "uniform"
    message("Slider: 1/17 per delta grid point. MIX: equal weight per retained SNP-coding column.")
  } else {
    set.seed(s$seed+50000L)
    loci$prior_tissue <- sample(rownames(w),nrow(loci),replace=TRUE)
  }
  design <- sd_design(s)
  files <- list.files(folder,pattern="[.](R|csv)$|^profile[.]txt$",full.names=TRUE)
  hashes <- setNames(unname(tools::md5sum(files)),basename(files))
  message(nrow(loci)," replicates x ",nrow(design)," phenotypes = ",
          nrow(loci)*nrow(design)," data sets, ",nrow(loci)*nrow(design)*(2+s$mix)," fits")
  plan <- list(settings=s, source=src, loci=loci, priors=w, design=design, versions=versions,
       libraries=.libPaths(), r_version=as.character(getRversion()), hashes=hashes)
  if (uniform && mode!="test") plan$reference <- sd_uniform_reference(plan)
  plan
}

# Test mode has a separate path, a synthetic label and no route to production.
sd_test_input <- function(id,s) {
  set.seed(3340+id)
  x <- matrix(rbinom(560*36,2,.31),560,36)
  x[,2] <- x[,1]
  colnames(x) <- paste0("sim_",1:ncol(x))
  sd_filter_genotypes(x,id,s$n,s$min_obs)
}

sd_check <- function(plan) {
  h <- plan$hashes
  if (!identical(unname(tools::md5sum(file.path(folder,names(h)))),unname(h)))
    stop("The code has changed since submission. Restore the original bundle for these jobs.")
  stopifnot(identical(plan$r_version,as.character(getRversion())),
            identical(plan$versions,sd_load_models(libraries=plan$libraries)))
  if (plan$settings$mode!="test") data.table::setDTthreads(1L)
}

sd_do_one <- function(plan,id,out) {
  sd_check(plan)
  s <- plan$settings
  locus <- plan$loci[id,]
  stopifnot(nrow(locus)==1L,locus$rep_id==id)
  dir <- file.path(out,sprintf("rep_%04d",id))
  dir.create(dir,showWarnings=FALSE,recursive=TRUE)
  complete <- file.path(dir,"complete.rds")
  if (file.exists(complete)) return(invisible(NULL))
  start <- proc.time()[3]
  g <- if(s$mode=="test") sd_test_input(id,s) else
    sd_load_genotypes(plan$source,locus,s$n,s$min_obs)
  message(locus$gene,"   ",nrow(g$X)," donors, ",ncol(g$X)," SNPs, ",
          length(g$eligible)," candidate causal SNPs. Prior from ",locus$prior_tissue)
  draw <- sd_draw(g,id,s)
  if (!is.null(plan$reference)) sd_validate_draw(plan$reference,id,g,draw)
  groups <- split(seq_len(nrow(plan$design)),ceiling(seq_len(nrow(plan$design))/8))
  res <- list()
  for (b in seq_along(groups)) {
    path <- file.path(dir,sprintf("block_%03d.rds",b))
    if(!file.exists(path)) {
      rows <- lapply(groups[[b]],function(i) {
        cell <- plan$design[i,]
        message("Replicate ",id,", cell ",cell$cell,", K ",cell$k,", |delta| ",cell$scenario,
                ", PVE ",cell$pve)
        t0 <- proc.time()[3]
        z <- sd_cell(g,draw,cell,locus,plan$priors,s)
        z$timing <- data.frame(rep_id=id,cell=cell$cell,seconds=unname(proc.time()[3]-t0),
          status=if(is.null(z$skipped)) "ok" else z$skipped)
        z
      })
      sd_save(rows,path)
    }
    res <- c(res,readRDS(path))
  }
  combined <- lapply(c("performance","effects","timing"),function(nm)
    sd_bind(Filter(Negate(is.null),lapply(res,"[[",nm))))
  names(combined) <- c("performance","effects","timing")
  combined$qc <- cbind(locus,g$qc)
  stopifnot(identical(combined$timing$cell,plan$design$cell))
  sd_save(combined,complete)
  message("Finished ",id," in ",round(proc.time()[3]-start,1)," seconds.")
}

sd_collect <- function(plan,out) {
  parts <- file.path(out,sprintf("rep_%04d/complete.rds",plan$loci$rep_id))
  missing <- which(!file.exists(parts))
  if (length(missing)) stop("Incomplete run. Missing replicate IDs: ",paste(missing,collapse=","),
                            ". Inspect logs, then rerun the same submission command to resume.")
  all <- lapply(parts,readRDS)
  join <- function(key) sd_bind(lapply(all,"[[",key))
  timing <- join("timing")
  perf <- join("performance")
  effects <- join("effects")
  methods <- c("additive","slider",if(plan$settings$mix)"mix")
  key <- function(x) paste(x$rep_id,x$cell)
  stopifnot(!anyDuplicated(key(timing)),nrow(timing)==length(parts)*nrow(plan$design),
    setequal(unique(perf$method),methods),!anyDuplicated(perf[c("rep_id","cell","method")]))
  for (m in methods)
    stopifnot(identical(key(perf[perf$method==m,]),key(timing[timing$status=="ok",])))
  output <- file.path(out,"summary")
  dir.create(output,showWarnings=FALSE)
  write.csv(timing,file.path(output,"timing.csv"),row.names=FALSE)
  write.csv(join("qc"),file.path(output,"loci_qc.csv"),row.names=FALSE)
  sd_save(list(performance=perf,effects=effects),file.path(output,"replicates.rds"))
  sd_report(perf,effects,output)
  if (plan$settings$profile=="uniform" && plan$settings$mode=="full")
    sd_uniform_report(folder,output,plan,perf,effects)
  message(sum(timing$status!="ok")," zero-variance phenotypes omitted across all methods.")
  message("Results in ",normalizePath(output))
  if(plan$settings$mode=="pilot") {
    groups <- split(timing$seconds, timing$rep_id)
    message("Median time per phenotype across all methods: ",round(median(timing$seconds),2),
            " s. Approximate full CPU-hours at this pilot mean: ",
            round(mean(timing$seconds)*nrow(sd_design(sd_settings("full",plan$settings$profile)))*
                  sd_settings("full",plan$settings$profile)$n_rep/3600,1),
            ". Loci vary in SNP count. Pilot data are for timing and checks only.")
  }
}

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
      "--time=12:00:00",paste0("--job-name=",if(plan$settings$profile=="uniform") "sdu_" else "sd_",stage),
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

if (action %in% c("worker","report")) {
  out <- normalizePath(args[2],mustWork=TRUE)
  plan <- readRDS(file.path(out,"plan.rds"))
  if (action=="worker") sd_do_one(plan,as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID")),out) else
    sd_collect(plan,out)
} else {
  stopifnot(action %in% c("test","preflight","pilot","full"))
  if (!is.null(fixed_profile) && (fixed_profile!="uniform" || length(args)>1L))
    stop("This archive is fixed to uniform priors. Use only preflight, pilot, full or test.")
  profile <- if(!is.null(fixed_profile)) fixed_profile else if(length(args)>1L) args[2] else "previous"
  plan <- sd_generate_plan(if(action=="preflight")"full" else action,profile)
  if(action=="preflight") {
    message("Preflight passed. No jobs submitted.")
    quit(status=0)
  }
  root <- Sys.getenv("SD_OUT","output/slider_small_delta")
  out <- file.path(root,paste(profile,action,sep="_"))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  out <- normalizePath(out,mustWork=TRUE)
  message("Run directory ",out)
  path <- file.path(out,"plan.rds")
  if(file.exists(path)) {
    if(!identical(readRDS(path),plan))
      stop("A different plan is already in this folder. Set SD_OUT for a new run.")
  } else {
    sd_save(plan,path)
    write.csv(plan$design,file.path(out,"design.csv"),row.names=FALSE)
    write.csv(plan$loci,file.path(out,"loci.csv"),row.names=FALSE)
    if (profile=="uniform") write.csv(data.frame(delta=seq(-1,1,length.out=17),
      probability=as.numeric(plan$priors)),file.path(out,"slider_prior.csv"),row.names=FALSE)
    capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
  }
  if(action=="test") {
    for(i in plan$loci$rep_id) sd_do_one(plan,i,out)
    sd_collect(plan,out)
  } else sd_submit(plan,out)
}
