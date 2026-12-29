#!/usr/bin/env Rscript
# Run locally from the project root. No RCC fits or jobs required.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
source("script/enrichment/mix18/analysis.R")
source("script/enrichment/mix18/recovery/recovery.R")
source("script/generate_summary/susie_mix/run_iteration18.R")
run <- readLines("slider_fit_npmle_unimod/summaries/followup/enrichment/latest_verified.txt")[1]
support <- e18_support(run)
setkey(support,gene)
it <- "results_em/iteration_018"
ctx <- list(manifest=read.csv(file.path(it,"manifest.csv")),iteration_dir=it)
m <- rc_manifest(ctx,run,support)
print(m[,.(genes=.N,pairs=sum(pairs)),by=reason])
assert_error <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
stopifnot(rc_record(list(gene="A",error="PLINK stopped"),"A","Additive gene error")=="PLINK stopped")
stopifnot(rc_record(list(),"B","No additive tissues")=="Empty tissue list")
assert_error(rc_record(list(gene="A",error="bad"),"B","Additive gene error"))
assert_error(rc_record(list(gene="A",error="bad",Brain=list()),"A","Additive gene error"))
assert_error(rc_record(NULL,"G","No additive tissues"))
assert_error(rc_record(list(gene="A",error="bad"),"A","eligible"))
assert_error(rc_record("invalid","B","No additive tissues"))

# Reproduce the failure and checkpoint pattern independently using the
# archived 18,468-row manifest. Logs, RDS payloads and checksums are fixtures.
root <- tempfile("mix_recovery_")
dir.create(root)
logs <- file.path(root,"logs")
dir.create(logs)
old_root <- file.path(root,rc_parent,"chunks")
dir.create(old_root,recursive=TRUE)
new_root <- file.path(root,"new")
result <- file.path(root,"new_enrichment")
prev <- c("old","stamp")
next_stamp <- c(prev,"repair")
saved <- integer()
for (i in 1:64) {
  tasks <- seq(i,298,64)
  broken <- m[chunk %in% tasks & reason %chin% c("Additive gene error","Incompatible samples and predictor maps")]
  path <- file.path(logs,sprintf("mx18_65717572_%d.log",i))
  if (nrow(broken)) {
    first <- broken$gene[1L]
    msg <- if (first=="ENY2") "Original and EM predictor maps differ: ENY2 / Adipose Tissue" else
       paste("Original gene result is unavailable for comparison:",first)
    writeLines(c(paste("Processing chunk",broken$chunk[1L]),"Error in em_join_gene(...) : ",
                 paste0("  ",msg),"Execution halted"),path)
    saved <- c(saved,tasks[tasks<broken$chunk[1L]])
  } else {
    saved <- c(saved,tasks)
    writeLines(paste("Finished worker",i),path)
  }
}
stopifnot(length(saved)==100L,nrow(rc_logs(m,logs))==58L)
block <- function(genes) {
  p <- support[gene %chin% genes]
  list(regions=p[,.(gene,tissue,n_ind=n_samples_additive,n_snps=n_common_snps)],
       sd_regions=p[,.(gene,tissue,tested=n_common_snps)])
}
for (i in saved) {
  ids <- m[chunk==i,gene]
  a <- list(genes=ids,stamp=prev,tables=block(ids))
  saveRDS(a,file.path(old_root,sprintf("chunk_%03d.rds",i)))
}
src <- tools::md5sum(list.files(old_root,full.names=TRUE))
assert_error(rc_migrate(a,"wrong",next_stamp,ids,support,"sum"))
assert_error(rc_migrate(a,prev,next_stamp,rev(ids),support,"sum"))
assert_error(rc_check(list(),m[chunk==1,gene],support))
mistake <- block(m[chunk==1,gene])
mistake$regions$n_ind[1] <- 0L
assert_error(rc_check(mistake,m[chunk==1,gene],support))

# Isolate the real audit from synthetic record contents. The deployed
# code still performs all record checks, including matching gene IDs.
ctx$baseline_dir <- file.path(root,"baseline")
mock <- new.env(parent=globalenv())
mock$readRDS <- function(file) {
  id <- sub("[.]rds$","",basename(file))
  if (m[gene==id,reason]=="No additive tissues") list() else list(gene=id,error="mock diagnostic")
}
mock$em_join_gene <- function(path,context) stop("Original and EM predictor maps differ: ENY2 / Adipose Tissue")
environment(rc_verify_records) <- mock
rc_audit(ctx,run,support,next_stamp,prev,new_root,result)
stopifnot(identical(src,tools::md5sum(names(src))))
plan <- rc_read(new_root,next_stamp,ctx$manifest,support)
target <- list.files(file.path(new_root,"chunks"),full.names=TRUE)
stopifnot(length(target)==100L,length(plan$keep)==14802L,
          length(plan$excluded)==3666L,identical(readRDS(target[1])$stamp,next_stamp))
for (k in c("DDX46","ENY2","AMIGO3","ABCB7")) {
  r <- rc_process(k,plan,function(x) stop("should not evaluate"))
  stopifnot(nrow(r$exclusions)==1L,is.null(r$regions))
}
assert_error(rc_process(plan$keep[1L],plan,function(x) stop("deliberate error")))
assert_error(rc_process("UNKNOWN_GENE",plan,identity))
assert_error(rc_read(new_root,"other",ctx$manifest,support))
# Confirm that audit retries keep valid checkpoints and downstream order.
hash <- tools::md5sum(target)
rc_audit(ctx,run,support,next_stamp,prev,new_root,result)
stopifnot(identical(hash,tools::md5sum(target)))
mock$em_join_gene <- function(path,context) stop("Unrelated problem")
assert_error(rc_verify_records(m[gene=="ENY2"],ctx))
message("Archived support, log classification, migration, retry and failure checks passed.")
