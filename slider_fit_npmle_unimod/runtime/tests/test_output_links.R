source("slider_fit_npmle_unimod/runtime/scan/migrate.R")
paths<-c("existing_source","missing_destination")
stopifnot(nzchar(NA_character_)) # Exact cause of the old guard's false positive.
for(targets in list(c("",NA_character_),c(NA_character_,""),c("",""),c(NA_character_,NA_character_)))
  stopifnot(isTRUE(ns_check_output_links(paths,readlink=function(x)targets)))
for(targets in list(c("/real/source",NA_character_),c("","/real/destination"),c(NA_character_,"/dangling/target"))) {
  err<-tryCatch(ns_check_output_links(paths,readlink=function(x)targets),error=identity)
  stopifnot(inherits(err,"error"),grepl("not links",conditionMessage(err)))
}
cat("PASS: missing/unsupported readlink values allowed; real and dangling link targets rejected.\n")
