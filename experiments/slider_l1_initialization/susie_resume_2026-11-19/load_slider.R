load_slider <- function(root,repair_code,lib=NULL) {
  # Load the original R-module data.table FIRST to preserve cached preprocessing.
  loadNamespace("data.table")
  ready <- readRDS(file.path(readLines(file.path(root,"CACHE_ROOT"),warn=FALSE),"inputs/READY.rds"))
  if(as.character(getNamespaceVersion("data.table"))!=ready$data_table_version)
    stop("R module data.table differs from the expression cache")
  if(is.null(lib))lib <- readLines(file.path(repair_code,"environment/library.path"),warn=FALSE)
  if(length(lib)!=1L||!dir.exists(lib))stop("Private slider library unavailable")
  lib <- normalizePath(lib,winslash="/",mustWork=TRUE)
  .libPaths(c(lib,.libPaths()))
  loadNamespace("susieRSlidePrior")
  if(as.character(getNamespaceVersion("susieRSlidePrior"))!="0.3.0"||
     normalizePath(getNamespaceInfo("susieRSlidePrior","path"),winslash="/")!=paste0(lib,"/susieRSlidePrior"))
    stop("Expected private susieRSlidePrior 0.3.0")
  invisible(lib)
}
