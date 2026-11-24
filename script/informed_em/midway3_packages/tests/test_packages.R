args <- commandArgs(TRUE)
bundle <- normalizePath(if(length(args))args[1]else"output/slider_prior_informed_midway3_packages_2026-11-17",winslash="/",mustWork=TRUE)
source(file.path(bundle,"install_packages.R"))
model <- list(packages=c(susieR="0.16.6",susieRSlidePrior="0.3.0",data.table="1.18.6.1",matrixStats="1.5.0"))
plan <- ip_plan(bundle,model)
stopifnot(nrow(plan)==11L)
before <- tools::md5sum(list.files(file.path(bundle,"runtime"),recursive=TRUE,full.names=TRUE))
work <- tempfile("private_build_test_");dir.create(work)
saveRDS(model,file.path(work,"model.rds"))
calls <- list()
mock_install <- function(command,args,stdout,stderr) {
  i <- length(calls)+1L
  stopifnot(basename(command)=="R",identical(args[1:3],c("CMD","INSTALL","--no-multiarch")),
            identical(args[4],paste0("--library=",shQuote(file.path(normalizePath(work,winslash="/"),"r_library")))),
            identical(args[5],shQuote(plan$file[i])),identical(stdout,stderr))
  calls[[i]] <<- args
  package_dir <- file.path(work,"r_library",plan$package[i]);dir.create(package_dir,recursive=TRUE)
  writeLines(c(paste("Package:",plan$package[i]),paste("Version:",plan$version[i])),file.path(package_dir,"DESCRIPTION"))
  writeLines("mock compilation; native builds are tested on Midway3",stdout)
  0L
}
ip_install(bundle,work,mock_install)
stopifnot(length(calls)==nrow(plan),file.exists(file.path(work,"installed_sources.csv")),
          identical(before,tools::md5sum(names(before))))
bad <- model;bad$packages["susieRSlidePrior"] <- "99.0"
stopifnot(inherits(try(ip_plan(bundle,bad),silent=TRUE),"try-error"))

# Installation failure stops immediately, never produces a success manifest.
failed <- tempfile("private_fail_");dir.create(failed);saveRDS(model,file.path(failed,"model.rds"))
n <- 0L
stopifnot(inherits(try(ip_install(bundle,failed,function(...) {n <<- n+1L;1L}),silent=TRUE),"try-error"),
          n==1L,!file.exists(file.path(failed,"installed_sources.csv")))
dir.create(file.path(failed,"r_library/00LOCK-test"))
stopifnot(inherits(try(ip_install(bundle,failed,function(...)stop("must not execute")),silent=TRUE),"try-error"))

# Validate archive containment and checksum before any install command executes.
mini <- tempfile("manifest_test_");dir.create(mini)
fake <- plan;fake$file <- basename(plan$file)
for(i in seq_len(nrow(fake)))writeLines(fake$package[i],file.path(mini,fake$file[i]))
fake$md5 <- unname(tools::md5sum(file.path(mini,fake$file)))
write.csv(fake,file.path(mini,"install_sources.csv"),row.names=FALSE)
stopifnot(nrow(ip_plan(mini,model))==11L)
writeLines("corrupt",file.path(mini,fake$file[1]))
stopifnot(inherits(try(ip_plan(mini,model),silent=TRUE),"try-error"))
outside <- tempfile("outside_");writeLines("outside",outside)
fake$file[1] <- paste0("../",basename(outside))
fake$md5[1] <- unname(tools::md5sum(outside))
write.csv(fake,file.path(mini,"install_sources.csv"),row.names=FALSE)
stopifnot(inherits(try(ip_plan(mini,model),silent=TRUE),"try-error"))
for(f in c("install_packages.R","verify_packages.R","smoke.R"))parse(file.path(bundle,f))
# Exercise the fresh-process verifier with controlled package resolution.
# A matching version in the module library must not masquerade as a private build.
verify_case <- function(mode) {
  checked <- tempfile("private_verify_");dir.create(checked)
  lib <- file.path(checked,"r_library");dir.create(lib)
  saveRDS(model,file.path(checked,"model.rds"))
  write.csv(plan,file.path(checked,"installed_sources.csv"),row.names=FALSE)
  for(p in plan$package)dir.create(file.path(lib,p))
  e <- new.env(parent=globalenv())
  e$commandArgs <- function(...)c(bundle,checked)
  e$find.package <- function(p)if(mode=="wrong_library")file.path(work,"r_library",p)else file.path(lib,p)
  e$loadNamespace <- function(p)if(mode=="load_error" && p=="RcppZiggurat")stop("missing libgsl.so.25")else NULL
  e$packageVersion <- function(p)if(mode=="wrong_version" && p=="susieRSlidePrior")"99.0"else plan$version[match(p,plan$package)]
  e$requireNamespace <- function(...)TRUE
  answer <- try(sys.source(file.path(bundle,"verify_packages.R"),e),silent=TRUE)
  stopifnot(file.exists(file.path(checked,"private_packages.csv")))
  if(mode=="pass")stopifnot(!inherits(answer,"try-error"),file.exists(file.path(checked,"PRIVATE_PACKAGES_PASS.txt")))
  else stopifnot(inherits(answer,"try-error"),!file.exists(file.path(checked,"PRIVATE_PACKAGES_PASS.txt")))
}
for(mode in c("pass","wrong_library","load_error","wrong_version"))invisible(capture.output(verify_case(mode)))
cat("Private installer tests PASS: fixed versions, private destination, ordering, failure/lock stops, containment/checksums.\n")
cat("Fresh-process verifier tests PASS: exact private builds required; system fallback, wrong version and load failure rejected.\n")
