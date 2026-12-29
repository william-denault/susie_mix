#!/usr/bin/env Rscript
# Run at the susie_mix root with a fresh analysis ID.
source("script/analysis/credible_sets/check_historical_purity.R")
hp_template <- "script/plot/functions/historical_purity.html"

hp_html <- function(y,file) {
  template <- readLines(hp_template,encoding="UTF-8")
  j <- which(template=="@@DATA@@")
  stopifnot(length(j)==1L)
  con <- file(file,"wt")
  on.exit(close(con))
  writeLines(template[seq_len(j-1)],con,useBytes=TRUE)
  write.table(y,con,sep="\t",quote=FALSE,row.names=FALSE,dec=".")
  writeLines(template[(j+1):length(template)],con,useBytes=TRUE)
}

hp_run <- function(id) {
  stopifnot(length(id)==1L,grepl("^[A-Za-z0-9][A-Za-z0-9_-]+$",id))
  out <- file.path("summary/simulation",id)
  fig <- file.path("plot/simulation/small_delta",id)
  if(file.exists(out)||file.exists(fig))stop("Choose a new run ID.")
  y <- hp_summary(hp_inputs())
  hp_check(y)
  dir.create(out,recursive=TRUE)
  dir.create(fig,recursive=TRUE)
  write.csv(y,file.path(out,"estimates.csv"),row.names=FALSE)
  write.csv(subset(y,scenario=="0.00"&k=="all"&pve=="all"),
            file.path(out,"additive.csv"),row.names=FALSE)
  hp_html(y,file.path(fig,"historical_purity.html"))
  capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
  f <- c(hp_files,"script/simulation_slider_small_delta/summaries.R",
         "script/analysis/credible_sets/historical_purity.R",
         "script/analysis/credible_sets/check_historical_purity.R",
         "script/plot/simulation/historical_purity.R",hp_template,
         list.files(out,full.names=TRUE),list.files(fig,full.names=TRUE))
  stopifnot(all(file.exists(f)))
  write.csv(data.frame(file=f,md5=unname(tools::md5sum(f))),file.path(out,"manifest.csv"),row.names=FALSE)
  message(nrow(y)," estimates. Interactive report in ",fig)
}
if(sys.nframe()==0L) hp_run(commandArgs(TRUE))
