args <- commandArgs(TRUE)
stopifnot(length(args)==4L)
mode <- args[1];root <- args[2];code <- args[3];lib <- args[4]
envdir <- file.path(code,"environment");dir.create(envdir,showWarnings=FALSE)
if(mode=="model") {
  saveRDS(list(packages=c(susieR="0.16.6",susieRSlidePrior="0.3.0",data.table="1.18.6.1",matrixStats="1.5.0")),file.path(envdir,"model.rds"))
} else if(mode=="probe") {
  source(file.path(code,"load_slider.R"))
  lib <- load_slider(root,code,lib)
  source(file.path(root,"code/l1_core.R"))
  source(file.path(code,"susie_fit.R"))
  set.seed(20261119);X <- matrix(rbinom(100*10,2,.3),100,10);colnames(X) <- paste0("test",1:10)
  fit <- l1_scan(X,X[,1]+.25*(X[,1]==1)+rnorm(100))
  stopifnot(isTRUE(fit$row$fit_converged),all(is.finite(unlist(fit$row[l1_columns("log_BF_")]))))
  writeLines(lib,file.path(envdir,"library.path"))
  write.csv(fit$row,file.path(envdir,"synthetic_fit.csv"),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(envdir,"sessionInfo.txt"))
  cat("PASS: actual SuSiE slider L=1 converged and exported 17 likelihoods.\n")
} else stop("Unknown environment action")
