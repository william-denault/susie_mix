a <- commandArgs(TRUE);stopifnot(length(a)==2L)
bundle <- normalizePath(a[1],winslash="/",mustWork=TRUE)
work <- normalizePath(a[2],winslash="/",mustWork=TRUE)
model <- readRDS(file.path(work,"model.rds"))
lib <- normalizePath(file.path(work,"r_library"),winslash="/",mustWork=TRUE)
plan <- read.csv(file.path(work,"installed_sources.csv"),stringsAsFactors=FALSE,colClasses="character")
rows <- lapply(seq_len(nrow(plan)),function(i) {
  package <- plan$package[i]
  path <- tryCatch(normalizePath(find.package(package),winslash="/",mustWork=TRUE),error=function(e)"")
  loaded <- tryCatch({loadNamespace(package);"OK"},error=function(e)conditionMessage(e))
  version <- tryCatch(as.character(packageVersion(package)),error=function(e)"MISSING")
  data.frame(package=package,expected=plan$version[i],actual=version,path=path,load=loaded,
             private=identical(path,paste0(lib,"/",package)),stringsAsFactors=FALSE)
})
report <- do.call(rbind,rows)
write.csv(report,file.path(work,"private_packages.csv"),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(work,"package_sessionInfo.txt"))
print(report,row.names=FALSE)
if(any(report$actual!=report$expected | report$load!="OK" | !report$private))
  stop("Private package validation failed; see private_packages.csv")
# The system Rfast used by the original R module must now load against the
# privately rebuilt RcppZiggurat/GSL pair; never fabricate a GSL ABI symlink.
if(!requireNamespace("Rfast",quietly=TRUE))stop("Rfast still cannot load; inspect setup log before retrying")
writeLines("PASS: exact primary versions and private source builds loaded with GSL",file.path(work,"PRIVATE_PACKAGES_PASS.txt"))
