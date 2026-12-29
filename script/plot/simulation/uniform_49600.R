#!/usr/bin/env Rscript
# Rebuild from susie_mix with a fresh output ID. No genotype or fit access.
source("script/analysis/credible_sets/uniform_49600.R")
source("script/plot/functions/uniform_49600.R")
u49_run <- function(id) {
  stopifnot(length(id)==1,grepl("^[a-zA-Z0-9][a-zA-Z0-9_-]+$",id))
  fig <- file.path("plot/simulation/small_delta",id)
  out <- file.path("summary/simulation",id)
  if(file.exists(fig)||file.exists(out))stop("Use a fresh output ID.")
  z <- u49_summary()
  stopifnot(nrow(z)==350,all(z$recovered<=z$causal),all(z$covered<=z$sets))
  group <- function(x) paste(x$purity_gt,x$method,x$reference)
  pooled <- subset(z,k=="pooled")
  parts <- subset(z,k!="pooled")
  counts <- c("datasets","recovered","causal","covered","sets")
  totals <- rowsum(as.matrix(parts[counts]),group(parts))
  stopifnot(all(totals[group(pooled),]==as.matrix(pooled[counts])))
  dir.create(fig,recursive=TRUE)
  dir.create(out,recursive=TRUE)
  write.csv(z,file.path(out,"contrasts.csv"),row.names=FALSE)
  write.csv(subset(pooled,reference=="susie"),file.path(out,"pooled.csv"),row.names=FALSE)
  u49_pdf(z,file.path(fig,"uniform_49600.pdf"))
  capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
  paths <- c(u49_paths,"script/simulation_slider_small_delta/summaries.R",
    "script/analysis/credible_sets/uniform_49600.R","script/plot/functions/uniform_49600.R",
    "script/plot/simulation/uniform_49600.R",list.files(fig,full.names=TRUE),list.files(out,full.names=TRUE))
  stopifnot(all(file.exists(paths)))
  write.csv(data.frame(file=paths,md5=unname(tools::md5sum(paths))),
            file.path(out,"manifest.csv"),row.names=FALSE)
  message("Verified pooled counts against all K. Report under ",fig)
}
if(sys.nframe()==0L)u49_run(commandArgs(TRUE))
