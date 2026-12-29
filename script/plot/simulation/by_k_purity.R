#!/usr/bin/env Rscript
# From the project root: Rscript --vanilla script/plot/simulation/by_k_purity.R <new-id> [workers]
source("script/analysis/credible_sets/by_k_checks.R")
source("script/plot/functions/by_k_purity.R")

bk_html <- function(z,path) {
  template <- readLines("script/plot/functions/by_k_purity.html",encoding="UTF-8")
  split <- which(template=="@@BYK@@")
  stopifnot(length(split)==1L)
  cols <- c("study","rule","view","effect","k","pve","method","cut","replicates","causal",
     "recovered","covered","sets","power","coverage","power_gain","gain_lo","gain_hi",
     "gain_change","change_lo","change_hi","retained")
  z <- z[z$method %in% names(k1_marks) & !(z$study=="paired" & z$method=="mix_old"),cols]
  con <- file(path,open="wt")
  on.exit(close(con))
  writeLines(template[seq_len(split-1)],con,useBytes=TRUE)
  write.table(z,con,sep="\t",quote=FALSE,row.names=FALSE,dec=".")
  writeLines(template[(split+1):length(template)],con,useBytes=TRUE)
}

bk_run <- function(id,workers=1L) {
  stopifnot(length(id)==1,grepl("^[a-zA-Z0-9][a-zA-Z0-9_-]+$",id))
  out <- file.path("summary/simulation",id)
  fig <- file.path("plot/simulation/small_delta",id)
  if(file.exists(fig)||file.exists(file.path(out,"estimates.csv")))
    stop("Choose a new run ID to preserve prior results.")
  bk_extract(file.path(out,"archive"),workers)
  hist <- bk_historical(out)
  new <- bk_paired()
  z <- rbind(bk_summarize(hist$meta,hist$arms,"original","native"),
             bk_summarize(new$meta,new$dosage,"paired","dosage"),
             bk_summarize(new$meta,new$native,"paired","native"))
  bk_verify(z)
  dir.create(fig,showWarnings=FALSE,recursive=TRUE)
  z <- z[order(z$study,z$rule,z$view,z$effect,z$k,z$pve,z$method,z$cut),]
  files <- c(bk_audit,bk_file,bk_k1,bk_reference,"script/simulatio_script_plot/simulation_design.R",
      "script/analysis/credible_sets/by_k_purity.R","script/analysis/credible_sets/by_k_checks.R",
      "script/plot/functions/k1_purity.R","script/plot/functions/by_k_purity.R",
      "script/plot/functions/by_k_purity.html","script/plot/simulation/by_k_purity.R",
      file.path(bk_dir,c("replicates.rds","mix_comparison.rds","mix_dosage_by_k_pve.csv",
        "mix_dosage_pooled.csv","npmle/by_causal_count_and_pve.csv","uniform/by_causal_count_and_pve.csv")))
  hashes <- function(f) {
    stopifnot(all(file.exists(f)))
    data.frame(file=f,md5=unname(tools::md5sum(f)))
  }
  save <- function(x,name) write.csv(x,file.path(out,name),row.names=FALSE)
  save(rbind(hist$raw,hashes(files)),"inputs.csv")
  save(z,"estimates.csv")
  save(subset(z,view=="magnitude" & effect=="0.50" & cut %in% c(.5,.95) &
           ((study=="original" & method %in% c("uniform","additive","mix_old")) |
           (rule=="dosage" & method %in% c("additive","npmle","uniform","mix_snp")))),"half_delta.csv")
  save(subset(z,pve=="pooled" & k=="pooled" & view %in% c("magnitude","all")),"pooled.csv")
  a <- bk_files()
  save(a[a$included!=a$requested_reps,c("file","K","configuration","pve","requested_reps",
             "saved","errors","included")],"incomplete_cells.csv")
  bk_html(z,file.path(fig,"by_k_purity.html"))
  plan <- bk_pdf(z,file.path(fig,"by_k_purity.pdf"))
  save(plan,"pages.csv")
  capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
  save(hashes(c(list.files(out,full.names=TRUE,recursive=TRUE),
         list.files(fig,full.names=TRUE))),"outputs.csv")
  message(nrow(z)," estimates and ",nrow(plan)," PDF pages. See ",fig)
  invisible(z)
}
if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args) %in% 1:2)
  bk_run(args[1],if(length(args)==2) as.integer(args[2]) else 1L)
}
