# Keep the original namespace error (including the missing shared object, if any).
cat(R.version.string, "\nR library search order\n", sep = "")
writeLines(.libPaths())
versions <- vapply(c("data.table", "susieR"), function(pkg) {
  ns <- loadNamespace(pkg)
  v <- as.character(getNamespaceVersion(ns))
  cat(pkg, v, getNamespaceInfo(ns, "path"), "\n")
  v
}, "")
missing <- setdiff(c("susie_rss", "estimate_s_rss"), getNamespaceExports("susieR"))
if (length(missing)) stop("Missing susieR exports: ", paste(missing, collapse = ", "))
args <- commandArgs(TRUE)
if (length(args) && file.exists(args[1L])) {
  frozen <- readRDS(args[1L])$plan$packages
  if (!identical(versions, frozen))
    stop("Package versions differ from the existing GWAS plan. Expected ",
         paste(names(frozen), frozen, collapse = ", "))
}
