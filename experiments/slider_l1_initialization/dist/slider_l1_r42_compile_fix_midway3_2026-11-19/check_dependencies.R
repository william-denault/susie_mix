args <- commandArgs(TRUE);stopifnot(length(args)==1L)
root <- args[1];lib <- file.path(root,"environment/r_library")
plan <- read.csv(file.path(root,"code/install_sources.csv"),colClasses="character")
plan <- plan[plan$package!="susieRSlidePrior",,drop=FALSE]
for(i in seq_len(nrow(plan))) {
  d <- read.dcf(file.path(lib,plan$package[i],"DESCRIPTION"),fields=c("Package","Version"))
  stopifnot(d[1,"Package"]==plan$package[i],d[1,"Version"]==plan$version[i])
}
if(length(list.files(lib,pattern="^00LOCK")))stop("An installation lock remains; inspect before retry")
cat("Verified the ten already-installed dependencies; rebuilding only susieRSlidePrior.\n")
