#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE,warn=1)
Sys.umask("0077")
script <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]),winslash="/")
folder <- dirname(script)
bundled <- file.exists(file.path(folder,"fit_models.R"))
engine <- if(bundled) folder else "script/simulation_slider_small_delta"
launcher <- if(bundled) file.path(folder,"run.sh") else "job/simulation/weak_gtex.sh"
gene_file <- if(bundled) file.path(folder,"genes_protein_coding.txt") else "data/genes_protein_coding.txt"
plot_file <- if(bundled) file.path(folder,"purity_plot.R") else "script/plot/functions/weak_gtex.R"
scan_core <- "slider_fit_npmle_unimod/runtime/scan/scan_core.R"
files <- c(file.path(engine,"fit_models.R"),file.path(folder,paste0(
   c("grid","fit","genotypes","design","score","worker","report"),".R")),scan_core,plot_file)
for(path in files) source(path)
wg_hashes <- function(folder) tools::md5sum(c(script,files,gene_file,launcher))
wg_submit <- function(plan,out,mode,tag) {
  if(!nzchar(Sys.which("sbatch"))) stop("Use an RCC login node for submission.")
  slots <- as.integer(Sys.getenv("WG_PARALLEL","16"))
  stopifnot(is.finite(slots),slots>0L,slots<=400L)
  ids <- plan$loci$rep_id[!file.exists(wg_paths(plan,out))]
  job <- function(stage,flags) {
    args <- c("--parsable",paste0("--account=",Sys.getenv("WG_ACCOUNT","pi-dfreedman")),
      "--partition=caslake","--qos=caslake","--cpus-per-task=1","--mem=24G","--time=12:00:00",
      paste0("--job-name=wg_",stage),paste0("--chdir=",getwd()),
      paste0("--output=",out,"/",stage,"_%A_%a.log"),flags,launcher,"--bundle",folder,stage,mode,tag)
    answer <- system2("sbatch",vapply(args,shQuote,""),stdout=TRUE)
    id <- sub(";.*","",tail(answer,1L))
    if(length(id)!=1L || !is.null(attr(answer,"status")) || !grepl("^[0-9]+$",id))
      stop("Submission failed: ",paste(answer,collapse=" "))
    message(stage," job ",id)
    cat(format(Sys.time(),tz="UTC"),stage,id,"\n",file=file.path(out,"jobs.log"),append=TRUE)
    id
  }
  dependency <- character()
  if(length(ids)) {
    chunks <- split(ids,cumsum(c(TRUE,diff(ids)>1L)))
    ranges <- vapply(chunks,function(j) paste(unique(range(j)),collapse="-"),"")
    spec <- sprintf("--array=%s%%%d",paste(ranges,collapse=","),min(slots,length(ids)))
    worker <- job("worker",spec)
    dependency <- paste0("--dependency=afterany:",worker)
  }
  job("report",dependency)
  invisible(NULL)
}

wg_main <- function(args) {
  help <- paste("Use bash",launcher,"preflight, pilot, full, test,",
    "status [pilot|full], resume [pilot|full] or report [pilot|full].")
  if(!length(args)) stop(help)
  action <- args[1]
  if(action=="test") {
    source(file.path(folder,"tests/test_pipeline.R"))
    return(invisible(NULL))
  }
  if(!action %in% c("pilot","full","preflight","worker","status","resume","report")) stop(help)
  mode <- if(action=="preflight") "full" else if(action %in% c("pilot","full")) action else args[2]
  tag <- if(length(args)>2L) args[3] else Sys.getenv("WG_ID",wg_default_id)
  if(!mode %in% c("pilot","full") || !grepl("^[a-zA-Z0-9][a-zA-Z0-9_-]{0,50}$",tag)) stop(help)
  out <- file.path("simulation","weak_gtex",paste(tag,mode,sep="_"))
  dest <- file.path("summary","simulation",paste("weak_gtex",tag,mode,sep="_"))
  file <- file.path(out,"plan.rds")
  if(action=="status") {
    p <- readRDS(file)
    cat(sum(file.exists(wg_paths(p,out))),"of",nrow(p$loci),"replicates complete\n")
    if(file.exists(file.path(out,"jobs.log"))) cat(readLines(file.path(out,"jobs.log")),sep="\n")
    if(file.exists(file.path(dest,"COMPLETE"))) cat(readLines(file.path(dest,"COMPLETE")),sep="\n")
    cat("Logs",out,"\nReport",dest,"\n")
    return(invisible(NULL))
  }
  if(action %in% c("preflight","pilot","full")) {
    scale_mode <- Sys.getenv("WG_SCALE","gaussian")
    stopifnot(scale_mode %in% c("gaussian","rank"))
    if(action!="preflight" && (dir.exists(out) || dir.exists(dest)))
      stop("Existing run. Use status, then resume after jobs finish, or set a fresh WG_ID.")
    plan <- wg_plan(mode,folder,scale_mode)
    message("Non-null PVE (%) ",paste(100*wg_pve,collapse=", "),". Run ",tag)
    if(action=="preflight") {
      message("Preflight passed. No jobs submitted.")
      return(invisible(NULL))
    }
    stopifnot(dir.create(out,recursive=TRUE))
    wg_save(plan,file)
    for(n in c("loci","design")) write.csv(plan[[n]],file.path(out,paste0(n,".csv")),row.names=FALSE)
    write.csv(plan$priors,file.path(out,"priors.csv"))
    writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
    message("Output ",out," and ",dest)
    return(wg_submit(plan,out,mode,tag))
  }
  plan <- readRDS(file)
  stopifnot(identical(plan$mode,mode),identical(plan$scripts,wg_hashes(folder)),
    identical(plan$r_version,as.character(getRversion())))
  .libPaths(plan$libraries,include.site=FALSE)
  data.table::setDTthreads(1L)
  if(action=="report") return(wg_collect(plan,out,dest))
  if(action=="worker") {
    stopifnot(identical(plan$versions,wg_load_models(libraries=plan$libraries)))
    helper <- "slider_fit_npmle_unimod/runtime/scan/fit_helpers.R"
    stopifnot(unname(tools::md5sum(helper))==plan$proof[[helper]])
    return(wg_worker(plan,as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID")),out))
  }
  stopifnot(identical(plan$proof,tools::md5sum(names(plan$proof))))
  if(file.exists(file.path(dest,"COMPLETE"))) {message("Already complete at ",dest);return(invisible(NULL))}
  wg_submit(plan,out,mode,tag)
}
wg_main(commandArgs(TRUE))
