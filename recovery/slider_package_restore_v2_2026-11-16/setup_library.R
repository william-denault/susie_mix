a <- commandArgs(TRUE)
stopifnot(length(a) == 3L, getRversion() == "4.2.0")
branch <- a[1]; bundle <- a[2]; destination <- a[3]
lib <- file.path(branch, "r_library", "susieR_0.16.6_R4.2")
dir.create(lib, recursive=TRUE, showWarnings=FALSE)
.libPaths(c(lib, .libPaths()))
description <- file.path(lib, "susieR", "DESCRIPTION")
if (!file.exists(description)) {
  if (length(list.files(lib, pattern="^00LOCK"))) stop("Interrupted package installation lock exists; inspect it before retrying")
  install.packages(file.path(bundle,"source","susieR_0.16.6.tar.gz"), lib=lib,
                   repos=NULL, type="source", dependencies=FALSE)
}
if (!file.exists(description) || read.dcf(description)[1,"Version"] != "0.16.6")
  stop("Private susieR 0.16.6 installation did not complete")
m <- readRDS(file.path(branch,"model.rds"))
packages <- names(m$packages)
actual <- setNames(vapply(packages, function(p) as.character(packageVersion(p)), character(1)),packages)
print(data.frame(package=packages, frozen=unname(m$packages), actual=unname(actual)),row.names=FALSE)
stopifnot(identical(m$packages, actual),
          normalizePath(find.package("susieR")) == normalizePath(file.path(lib,"susieR")))
for (p in packages) loadNamespace(p)
st <- readRDS(file.path(branch,"state.rds"))
stopifnot(st$stage == 197L)
x <- readRDS(file.path(branch,"../../results_slide_prior_em/iteration_025/batches/batch_44/input.rds"))
stopifnot(x$stage == 198L, x$iteration == 25L, x$batch == 44L, x$rho == .8,
          length(x$genes) == 299L, "NPS" %in% x$genes,
          identical(x$previous_state_md5,unname(tools::md5sum(file.path(branch,"state.rds")))) ,
          all(file.exists(x$warm$path)), all(file.exists(x$warm$priors)))
write.csv(data.frame(package=packages,version=unname(actual),
                    path=vapply(packages,find.package,character(1))),
          file.path(destination,"package_check.csv"),row.names=FALSE)
cat("Private package environment matches frozen versions; batch 44 and warm-start paths verified.\n")
