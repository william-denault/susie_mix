#!/usr/bin/env Rscript
# Run from susie_mix. Historical, coding-first MIX only. No genotype data needed.
audit_native <- function(input="output/slider_small_delta/uniform_full/summary/replicates.rds",
                         out="summary/simulation/native_purity") {
  source("script/simulation_slider_small_delta/summaries.R", local=TRUE)
  d <- readRDS(input)$performance
  stopifnot(nrow(d)==148800,identical(sort(unique(d$method)),c("additive","mix","slider")),
            !anyDuplicated(d[c("method","rep_id","cell")]),all(d$block==ceiling(d$rep_id/2)))
  arms <- lapply(split(d,d$method),function(x) x[order(x$rep_id,x$cell),])
  a <- arms$additive
  for (x in arms) for (k in c("rep_id","block","cell","scenario","k","pve","n_truth"))
    stopifnot(identical(x[[k]],a[[k]]))
  # The 124 cells include the twelve mixed-magnitude settings. A causal SNP
  # is counted once if a retained CS contains it. Group complementary signs.
  tab <- function(i) {
    do.call(rbind,lapply(c("","60","70","80","90","95","99"),function(s) {
      fit <- function(x) {
        n <- x[[paste0("n_cs",s)]][i]
        list(power=sd_ratio(x[[paste0("recovered",s)]][i],x$n_truth[i],x$block[i]),
             coverage=sd_ratio(x[[paste0("covered",s)]][i],n,x$block[i]))
      }
      rates <- lapply(arms,fit)
      do.call(rbind,lapply(names(rates),function(m) {
        r <- rates[[m]]
        gain <- 100*sd_interval(r$power,rates$additive$power)
        data.frame(method=m,purity_gt=if (nzchar(s)) as.numeric(s)/100 else .5,
                   datasets=length(i),n_cs=r$coverage$b,covered=r$coverage$a,
                   recovered=r$power$a,n_truth=r$power$b,power_pct=100*r$power$value,
                   coverage_pct=100*r$coverage$value,gain_pp=gain[1],
                   lo95_pp=gain[3],hi95_pp=gain[4],row.names=NULL)
      }))
    }))
  }
  dir.create(out,showWarnings=FALSE,recursive=TRUE)
  pooled <- tab(seq_len(nrow(a)))
  write.csv(pooled,file.path(out,"pooled.csv"),row.names=FALSE)
  for (keys in list("scenario",c("scenario","k","pve"))) {
    rows <- lapply(split(seq_len(nrow(a)),interaction(a[keys],drop=TRUE)),function(i) {
      z <- tab(i)
      cbind(a[rep(i[1],nrow(z)),keys,drop=FALSE],z)
    })
    write.csv(do.call(rbind,rows),file.path(out,paste0("by_",paste(keys,collapse="_"),".csv")),
              row.names=FALSE)
  }
  writeLines(c("Historical uniform-prior study, 400 GTEx LD draws and 124 cells per draw.",
               "No zero-delta condition. The pooled table weights each true causal SNP equally for power.",
               "The MIX CSs and LD screen use coding columns before mapping to distinct biological SNPs.",
               "Coverage divides covered CSs by retained CSs. Power divides recovered causal SNPs by all causal SNPs.",
               "Gains are percentage points relative to additive SuSiE. Paired 95% intervals use 200 sign-paired blocks.",
               paste("Input",input),paste("MD5",unname(tools::md5sum(input)))),file.path(out,"README.txt"))
  pooled
}
if (sys.nframe()==0L) print(audit_native(),digits=4,row.names=FALSE)
