# Base R only. Exercise paired differences, zero calls and row alignment.
file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
root <- dirname(dirname(normalizePath(file)))
engine <- if (file.exists(file.path(root,"metrics.R"))) root else dirname(root)
for (f in c("metrics.R","summaries.R")) source(file.path(engine,f))
source(file.path(root,"report.R"))

data <- expand.grid(rep_id=1:4,cell=1:2,method=c("additive","mix","uniform","slider"),
                    KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
data <- transform(data,k=1L,block=ceiling(rep_id/2),pve=.1,scenario=ifelse(cell==1,"0.00","0.50"))
hit <- with(data,rep_id==1 | (method=="slider" & rep_id==2))
p <- transform(data,n_truth=1L,recovered=as.integer(hit),n_cs=1L,covered=as.integer(hit),
               size_sum=2,purity_sum=.87,pip80=0L,tp80=0L)
for (suffix in c("60","70","80","90","95","99"))
  for (name in c("n_cs","covered","recovered")) p[[paste0(name,suffix)]] <- p[[name]]
e <- transform(data,causal=1L,delta=ifelse(cell==1,0,.5),beta_sign=1,maf=.22,
               recovered=hit,cs_lfsr=.02,snp_lfsr=.02,snp_sign=1,cs_n_truth=as.integer(hit))
out <- tempfile("paired-check-")
set.seed(47)
sd_paired_report(p[sample.int(nrow(p)),],e[sample.int(nrow(e)),],out,engine,FALSE)
r <- read.csv(file.path(out,"paired_power_coverage.csv"))
c <- read.csv(file.path(out,"paired_delta_calls.csv"))
z <- read.csv(file.path(out,"npmle","delta_detection.csv"))
d <- read.csv(file.path(out,"uniform","delta_by_sign.csv"))
stopifnot(all(r$npmle_minus_uniform_pp==25),all(r$npmle_minus_uniform_se_pp==25),
          all(c$npmle_minus_uniform_pp==25),all(c$type[c$magnitude==0]=="false_call"),
          all(is.na(z$snp_correct[z$magnitude==0])),all(d$magnitude==.5))
e$delta[1] <- 1
stopifnot(inherits(try(sd_paired_align(e,TRUE),silent=TRUE),"try-error"))
message("Paired reporting, false calls and alignment checks passed.")
