# Run at the project root. Summarize agreement with revision 05, without using it to draw.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
folder <- args[1]; out <- args[2]
stopifnot(!dir.exists(out))
source("script/analysis/case_studies/paired_inputs_06.R")
previous <- "summary/analysis/paired_panels_66277124_05"
ref <- "summary/analysis/paired_panels_66323625_06"
d <- load_case_export(folder,ref)
old <- function(k) read.csv(file.path(previous,paste0(k,".csv")),stringsAsFactors=FALSE)
id <- function(x,cols) do.call(paste,c(x[cols],list(sep="|")))
keys <- c("gene","tissue","model","cs","snp")
m <- old("members")
m$lead <- as.logical(m$lead)
ix <- match(id(d$members,keys),id(m,keys))
stopifnot(!anyNA(ix),!anyDuplicated(ix),length(ix)==nrow(m),
          all(m$lead[ix]==d$members$lead),all(m$bp[ix]==d$members$bp))
dp <- abs(m$pip[ix]-d$members$pip)
stopifnot(max(dp[d$members$lead])<1e-8)
group_keys <- c("gene","tissue","cs","lead_snp","genotype")
values <- function(x) lapply(split(x$expression,id(x,group_keys)),sort)
a <- values(d$points); b <- values(old("points"))
stopifnot(setequal(names(a),names(b)),all(lengths(a)==lengths(b[names(a)])))
err <- unlist(Map(function(u,v) max(abs(u-v)),a,b[names(a)]))
audit <- d$audit
audit$slider_leads <- audit$n_points/audit$n
audit$max_group_difference <- vapply(id(audit,c("gene","tissue")),
  function(k) max(err[startsWith(names(err),paste0(k,"|"))]),numeric(1))
audit$max_member_PIP_difference <- vapply(id(audit,c("gene","tissue")),
  function(k) max(dp[id(d$members,c("gene","tissue"))==k]),numeric(1))
ld <- old("dosage_r2")
ldkey <- function(x) paste(x$gene,x$tissue,pmin(x$snp1,x$snp2),pmax(x$snp1,x$snp2),sep="|")
j <- match(ldkey(d$ld),ldkey(ld))
stopifnot(!anyDuplicated(ldkey(d$ld)),all(abs(ld$r2[j]-d$ld$r2)<1e-7,na.rm=TRUE))
dir.create(out,recursive=TRUE)
write.csv(audit,file.path(out,"region_check.csv"),row.names=FALSE)
write.csv(d$ld,file.path(out,"lead_r2.csv"),row.names=FALSE)
writeLines(c(readLines(file.path(folder,"COMPLETE"),n=1),
   paste("Expression marks",nrow(d$points)),paste("Genotype groups",length(a)),
   paste("Member rows",length(ix)),paste("Lead flags",sum(d$members$lead)),
   paste("Maximum group order-statistic change",max(err)),
   paste("Maximum lead PIP change",max(dp[d$members$lead])),
   paste("Maximum member PIP change",max(dp)),
   paste("Maximum discrepancy in recomputed box summaries",d$box_error),
   capture.output(sessionInfo())),file.path(out,"check.txt"))

