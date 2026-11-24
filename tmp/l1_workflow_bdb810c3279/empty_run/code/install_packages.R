# Build only into this smoke test's private library; no remote downloads.
ip_plan <- function(bundle, model) {
  wanted <- c(susieR="0.16.6",susieRSlidePrior="0.3.0",data.table="1.18.6.1",matrixStats="1.5.0")
  if(!identical(model$packages[names(wanted)],wanted)) stop("Frozen package requirements differ from this repair")
  plan <- read.csv(file.path(bundle,"install_sources.csv"),stringsAsFactors=FALSE,colClasses="character")
  if(anyDuplicated(plan$package) || any(!grepl("^[A-Za-z][A-Za-z0-9.]+$",plan$package))) stop("Invalid source manifest")
  if(!identical(setNames(plan$version,plan$package)[names(wanted)],wanted)) stop("Source manifest does not match frozen versions")
  bundle <- normalizePath(bundle,winslash="/",mustWork=TRUE)
  plan$file <- vapply(file.path(bundle,plan$file),normalizePath,character(1),winslash="/",mustWork=TRUE)
  if(any(!startsWith(plan$file,paste0(bundle,"/")))) stop("Source archive outside bundle")
  if(any(unname(tools::md5sum(plan$file))!=plan$md5)) stop("Source archive checksum differs")
  plan
}

ip_install <- function(bundle,work,runner=system2) {
  work <- normalizePath(work,winslash="/",mustWork=TRUE)
  model <- readRDS(file.path(work,"model.rds"))
  plan <- ip_plan(bundle,model)
  lib <- file.path(work,"r_library")
  dir.create(lib,recursive=TRUE,showWarnings=FALSE)
  if(normalizePath(lib,winslash="/",mustWork=TRUE)!=lib) stop("Private library must not be a symlink")
  dir.create(file.path(work,"package_logs"),showWarnings=FALSE)
  if(length(list.files(lib,pattern="^00LOCK"))) stop("An interrupted private installation lock exists; use a new smoke label")
  for(i in seq_len(nrow(plan))) {
    p <- plan$package[i]; version <- plan$version[i]
    log <- file.path(work,"package_logs",paste0(sprintf("%02d",i),"_",p,".log"))
    writeLines(paste("Building",i,"of",nrow(plan),":",p,version),file.path(work,"package_build_status.txt"))
    cat("Building ",p," ",version," into ",lib,"\n",sep="",file=stdout());flush.console()
    code <- runner(file.path(R.home("bin"),"R"),
      c("CMD","INSTALL","--no-multiarch",paste0("--library=",shQuote(lib)),shQuote(plan$file[i])),stdout=log,stderr=log)
    description <- file.path(lib,p,"DESCRIPTION")
    if(code!=0L || !file.exists(description)) stop("Installation failed: ",p,"; see ",log)
    actual <- read.dcf(description,fields=c("Package","Version"))
    if(actual[1,"Package"]!=p || actual[1,"Version"]!=version) stop("Installed package identity differs: ",p)
  }
  write.csv(plan,file.path(work,"installed_sources.csv"),row.names=FALSE)
  writeLines("All private package builds finished; validating loads and synthetic fits.",file.path(work,"package_build_status.txt"))
  cat("Private package builds completed; the next fresh R process validates loads and fits.\n")
  invisible(plan)
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  if(length(args)!=2L) stop("Expected bundle and smoke workspace")
  ip_install(args[1],args[2])
}
