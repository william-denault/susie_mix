#!/usr/bin/env Rscript
# Rerender archived comparisons independently of the new weak-signal jobs.
source("script/plot/functions/weak_gtex.R")
source("script/simulation_slider_small_delta/summaries.R")
root <- "output/slider_small_delta/paired_snp_full/summary"
files <- c(file.path(root,c("replicates.rds","mix_comparison.rds","archived_uniform_checks.csv")),
           "summary/simulation/native_purity/pooled.csv",
           "script/plot/functions/weak_gtex.R","script/plot/simulation/weak_gtex_reference.R")
id <- commandArgs(TRUE)
stopifnot(length(id)==1L,grepl("^[a-zA-Z0-9_-]+$",id))
dest <- file.path("plot/simulation/weak_gtex",id)
stopifnot(!dir.exists(dest))
p <- readRDS(files[1])$performance
mix <- readRDS(files[2])
replay <- read.csv(files[3])
stopifnot(all(replay$paired_datasets==49600),all(replay[,3:6]==0))
arms <- split(p,p$method)
arms$mix_snp <- arms$mix
arms$mix <- mix$coding_first
names(arms)[names(arms)=="slider"] <- "npmle"
arms <- arms[c("additive","npmle","uniform","mix","mix_snp")]
a <- arms$additive
stopifnot(nrow(a)==56000L,!anyDuplicated(a[c("rep_id","cell")]))
for(x in arms) for(n in c("rep_id","cell","k","scenario","block","pve"))
  stopifnot(all(a[[n]]==x[[n]]))
sets <- list(nonzero=which(a$scenario!="0.00"),full=seq_len(nrow(a)),
  overlap=which(a$pve==.10 & a$k<=3L & a$scenario %in% c("0.00","0.10","0.50")),
  additive=which(a$scenario=="0.00"))
stopifnot(all(lengths(sets)==c(49600,56000,3600,6400)))
rows <- list()
for(s in names(sets)) for(cut in c(50,60,70,80,90,95,99)) for(m in names(arms)) {
  i <- sets[[s]]
  col <- function(x,f) x[[paste0(f,if(cut==50) "" else cut)]][i]
  x <- arms[[m]]
  n <- col(x,"n_cs")
  recovered <- col(x,"recovered")
  h <- col(x,"covered")
  gain <- 100*sd_interval(sd_ratio(recovered-col(a,"recovered"),a$k[i],a$block[i]))
  rows[[length(rows)+1L]] <- data.frame(n="all",pve="all",k="all",scenario=s,rule="native",cut=cut/100,
    method=m,datasets=length(i),causal=sum(a$k[i]),sets=sum(n),recovered=sum(recovered),
    power=100*sum(recovered)/sum(a$k[i]),coverage=100*sum(h)/sum(n),any_cs_pct=100*mean(n>0),
    gain_pp=unname(gain[1]),gain_pp_lo=unname(gain[3]),gain_pp_hi=unname(gain[4]))
}
z <- do.call(rbind,rows)
check <- read.csv(files[4])
check$method[check$method=="slider"] <- "uniform"
j <- match(paste(check$method,check$purity_gt),
           ifelse(z$scenario=="nonzero",paste(z$method,z$cut),""))
stopifnot(length(j)==21L,all(z$sets[j]==check$n_cs),all(z$recovered[j]==check$recovered),
          max(abs(z$gain_pp[j]-check$gain_pp))<1e-9)
stopifnot(dir.create(dest,recursive=TRUE))
wg_plot(z,file.path(dest,"purity.html"),"Paired simulation / RCC 65717571",TRUE)
write.csv(z,file.path(dest,"reference.csv"),row.names=FALSE)
write.csv(data.frame(file=files,md5=unname(tools::md5sum(files))),file.path(dest,"inputs.csv"),row.names=FALSE)
print(subset(z,cut %in% c(.5,.9) & scenario=="overlap",select=c(method,cut,power,gain_pp,gain_pp_lo,gain_pp_hi)))
message("All seven archived thresholds matched for all three historical methods. ",dest)
