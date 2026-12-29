#!/usr/bin/env Rscript
# Run from susie_mix. Use a new output ID for every analysis.
source("script/analysis/credible_sets/k1_purity.R")
source("script/plot/functions/k1_purity.R")

k1_html <- function(z,path) {
  template <- readLines("script/plot/functions/k1_purity.html",encoding="UTF-8")
  split <- which(template=="@@K1@@")
  stopifnot(length(split)==1)
  # Embed aggregate estimates only. Additional MIX sensitivity rows stay in CSV.
  z <- subset(z,method %in% names(k1_marks) & !(study=="paired" & method=="mix_old"))
  # Keep the template's UTF-8 bytes intact even in a C-locale R session.
  # All the embedded TSV fields are ASCII.
  con <- file(path,open="wt")
  on.exit(close(con))
  writeLines(template[seq_len(split-1)],con,useBytes=TRUE)
  write.table(z,con,sep="\t",quote=FALSE,row.names=FALSE,dec=".")
  writeLines(template[(split+1):length(template)],con,useBytes=TRUE)
}

run_k1_purity <- function(id) {
  stopifnot(length(id)==1,grepl("^[A-Za-z0-9][A-Za-z0-9_-]+$",id))
  out <- file.path("summary/simulation",id)
  fig <- file.path("plot/simulation/small_delta",id)
  cache <- file.path(out,"archive_cs.rds")
  if (file.exists(fig) || file.exists(file.path(out,"estimates.csv")))
    stop("Choose a new run ID to preserve existing outputs.")
  z <- k1_analysis(cache)
  dir.create(fig,showWarnings=FALSE,recursive=TRUE)
  files <- c(names(readRDS(cache)$hash),k1_reference,
    file.path(k1_dir,c("replicates.rds","mix_comparison.rds","mix_dosage_by_k_pve.csv",
      "npmle/by_causal_count_and_pve.csv","uniform/by_causal_count_and_pve.csv")),
    "script/simulation_slider_small_delta/summaries.R","script/analysis/credible_sets/k1_purity.R",
    "script/plot/functions/k1_purity.R","script/plot/functions/k1_purity.html",
    "script/plot/simulation/k1_purity.R")
  manifest <- function(files,name) {
    stopifnot(all(file.exists(files)))
    write.csv(data.frame(file=files,md5=unname(tools::md5sum(files))),
              file.path(out,name),row.names=FALSE)
  }
  manifest(files,"inputs.csv")
  write.csv(z,file.path(out,"estimates.csv"),row.names=FALSE)
  write.csv(subset(z,view=="magnitude" & delta==.5 & cut %in% c(.5,.95) &
      method %in% c("uniform","npmle","additive")),file.path(out,"half_delta.csv"),row.names=FALSE)
  k1_html(z,file.path(fig,"k1_purity.html"))
  plan <- k1_pdf(z,file.path(fig,"k1_purity.pdf"))
  index <- do.call(rbind,lapply(seq_along(plan),function(i) {
    p <- plan[[i]]
    data.frame(page=i,study=p[[1]],rule=p[[2]],pve=p[[3]],deltas=paste(p[[4]],collapse=", "))
  }))
  write.csv(index,file.path(out,"pages.csv"),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
  manifest(c(list.files(out,full.names=TRUE),list.files(fig,full.names=TRUE)),"outputs.csv")
  message("Saved ",nrow(z)," estimates, ",length(plan)," PDF pages and interactive plots under ",fig)
  invisible(z)
}
if(sys.nframe()==0L) run_k1_purity(commandArgs(trailingOnly=TRUE))
