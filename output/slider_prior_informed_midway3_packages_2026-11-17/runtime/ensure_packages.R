a <- commandArgs(TRUE);branch <- normalizePath(a[1],winslash="/",mustWork=TRUE)
model <- readRDS(file.path(branch,"source_model.rds"))
private <- file.path(branch,"r_library")
dir.create(private,showWarnings=FALSE)
.libPaths(c(private,.libPaths()))
expected <- model$packages
if(!identical(unname(expected["susieR"]),"0.16.6"))stop("Unexpected frozen susieR version")
have <- tryCatch(as.character(packageVersion("susieR")),error=function(e)"")
if(have!=expected[["susieR"]]) {
  install.packages(file.path(branch,"code/source/susieR_0.16.6.tar.gz"),lib=private,repos=NULL,type="source")
}
for(p in names(expected)) {
  if(!requireNamespace(p,quietly=TRUE) || as.character(packageVersion(p))!=expected[[p]])
    stop("Frozen dependency missing/different: ",p,"; expected ",expected[[p]])
}
cat("Validated frozen packages in private/user libraries.\n")
