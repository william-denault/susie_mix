# Reproduce the manuscript values from the archived component scores.
library(data.table)
source("script/analysis/credible_sets/tissue_dnase/estimates.R")
pooled_check <- function(dest) {
  root <- "enrichment/comparison/mix18_segdup/e1997c7d83caa2c6e82a0fcef191cbf6/tables"
  folder <- "enrichment/comparison/lead_dnase_65958480_02"
  files <- c(file.path(folder,c("changed.csv","mass.csv")),
             file.path(root,c("all","no_segdup"),"cs_scores.csv"))
  z <- fread(files[1],data.table=FALSE)
  z$id <- seq_len(nrow(z))
  ref <- fread(files[2],data.table=FALSE)
  key <- function(g,t,m,cs) paste(g,t,m,cs,sep="|")
  ans <- test <- list()
  for(i in 1:2) {
    scope <- c("primary","no_segdup")[i]
    raw <- fread(files[i+2])[annotation=="dnase_cluster_pooled"]
    k <- key(raw$gene,raw$tissue,raw$model,raw$cs)
    stopifnot(!anyDuplicated(k))
    for(prior in c("npmle","unimodal")) {
      x <- z[z$method==prior & (i==1L | z$clean),]
      x$a <- raw$full_A[match(key(x$gene,x$tissue,"additive",x$additive_cs),k)]
      x$b <- raw$full_A[match(key(x$gene,x$tissue,prior,x$slider_cs),k)]
      if(i==1) stopifnot(max(abs(x$a-x$additive_full_A),abs(x$b-x$slider_full_A))<1e-8)
      nm <- paste(prior,scope)
      val <- summary_rows(x)
      ans[[nm]] <- data.frame(prior,scope,val)
      test[[nm]] <- data.frame(prior,scope,contrast_rows(x))
      old <- ref[ref$method==prior & ref$scope==scope,]
      new <- val[match(old$stratum,val$stratum),]
      stopifnot(nrow(old)==4L,all(new$pairs==old$sets),
        max(abs(new$delta_pp-old$estimate_pp),abs(new$lo-old$low95_pp),
            abs(new$hi-old$high95_pp),abs(new$slider_pct-100*old$mean_slider),
            abs(new$additive_pct-100*old$mean_baseline))<1e-6)
    }
  }
  if(!dir.create(dest,recursive=TRUE,showWarnings=FALSE)) stop("Use a fresh output folder")
  out <- do.call(rbind,ans)
  diff <- do.call(rbind,test)
  fwrite(out,file.path(dest,"pooled.csv"))
  fwrite(diff,file.path(dest,"interaction.csv"))
  fwrite(data.frame(file=files,md5=unname(tools::md5sum(files))),file.path(dest,"inputs.csv"))
  print(out[out$stratum=="lfsr05",])
  print(diff)
}
if(sys.nframe()==0L) pooled_check(commandArgs(TRUE)[1])
