#!/usr/bin/env Rscript
# Check an existing report against the synced original and RCC summaries.
source("script/analysis/credible_sets/k1_purity.R")
id <- commandArgs(trailingOnly=TRUE)
stopifnot(length(id)==1L,grepl("^[A-Za-z0-9][A-Za-z0-9_-]+$",id))
out <- file.path("summary/simulation",id)
for (path in c("inputs.csv","outputs.csv")) {
  f <- read.csv(file.path(out,path))
  stopifnot(all(file.exists(f$file)),all(tools::md5sum(f$file)==f$md5))
}
z <- read.csv(file.path(out,"estimates.csv"))
k1_verify(z)
stopifnot(nrow(z)==9058L,nrow(read.csv(file.path(out,"pages.csv")))==27L,
          all(z$gained_already_additive_at_50<=z$gained),
          all(z$lost_already_method_at_50<=z$lost),
          max(abs(z$power-100*z$recovered/z$replicates))<1e-9,
          max(abs(z$coverage-100*z$covered/z$sets))<1e-9)

# Pool the four PVE levels by raw counts. At fixed magnitude the constituent
# signs must also recover exactly the counts shown in the explorer.
counts <- c("replicates","no_cs","sets","covered","recovered","gained","lost",
            "gained_already_additive_at_50","lost_already_method_at_50")
check_pool <- function(parts,pooled,by) {
  id <- function(x) do.call(paste,x[by])
  totals <- rowsum(as.matrix(parts[counts]),id(parts))
  stopifnot(!anyDuplicated(id(pooled)),setequal(rownames(totals),id(pooled)),
            all(totals[id(pooled),]==as.matrix(pooled[counts])))
}
keys <- c("study","rule","method","delta","cut")
check_pool(subset(z,pve %in% c("10","20","30","40")),subset(z,pve=="pooled"),c(keys,"view"))
check_pool(transform(subset(z,view=="signed"),delta=abs(delta)),subset(z,view=="magnitude"),c(keys,"pve"))

half <- subset(z,view=="magnitude" & pve=="pooled" & delta==.5 & cut==.95)
paired <- subset(half,study=="paired" & rule=="dosage" & method=="npmle")
old <- subset(half,study=="original" & method=="uniform")
stopifnot(nrow(paired)==1L,nrow(old)==1L,paired$replicates==1600,old$replicates==3200,
          paired$gained==76,paired$lost==22,paired$gained_already_additive_at_50==66,
          abs(paired$gain_change-100*(54-7)/1600)<1e-9,
          old$gained==205,old$lost==84,old$gained_already_additive_at_50==173)
message("Verified hashes, pooled counts, signs, retention and gains for ",id)
