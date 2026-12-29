#!/usr/bin/env Rscript
# Regression checks for RCC report 65717571. Pass --checkpoints for the complete sync.
source("script/analysis/credible_sets/paired_snp_review.R")
z <- paired_review()
x <- z$cs_ledger
g <- subset(x,source=="GTEx")
v <- subset(x,source=="Simulation" & group=="all")
w <- subset(z$k1,scenario=="0.50" & pve=="0.4" & method=="mix")
r <- subset(z$recovery,scenario=="0.35")
stopifnot(g$baseline==23895,g$slider==25875,g$calls==1307,g$low_only_regions==27851,
          g$low_overlap_cs==1631,g$no_call_low_overlap_cs==1601,g$no_call_net==1743,
          v$low_only_regions==4277,v$no_call_low_overlap_cs==312,v$covered==276,
          w$multiple==130,w$sets==545,w$recovered==396,w$covered==526,
          r$gained==335,r$lost==114,r$gain_in_no_call_fit==184,r$loss_in_no_call_fit==66,
          all(z$rates$num<=z$rates$den),sum(z$mix_codings$datasets)==462,
          sum(z$cs_by_pve$covered)==v$covered,sum(z$cs_by_k$covered)==v$covered)
# A loss where Slider reports nothing still counts in the no-call net.
check <- cs_ledger("test","all",c(0,2,1),c(2,0,3),c(1,2,1),c(0,0,1),c(1,0,0))
stopifnot(check$no_call_net==0,check$net==2,check$no_call_low_overlap_cs==1,
          check$low_only_regions==1,check$no_call_zero_gain==2,check$no_call_positive_net== -2)
message("Paired contrasts, set counts, region categories and MIX coverage passed.")
if ("--checkpoints" %in% commandArgs(trailingOnly=TRUE)) {
  path <- "output/slider_small_delta/paired_snp_full"
  records <- lapply(file.path(path,sprintf("rep_%04d/complete.rds",1:400)),readRDS)
  join <- function(field) sd_bind(lapply(records,"[[",field))
  get_summary <- function(f) readRDS(file.path(path,"summary",f))
  r <- get_summary("replicates.rds")
  m <- get_summary("mix_comparison.rds")
  for (f in names(r)) stopifnot(identical(join(f),r[[f]]))
  stopifnot(identical(join("dosage"),m$dosage),identical(join("coding"),m$cs),
            identical(join("legacy_p"),m$coding_first))
  message("All six summary tables agree exactly with 400 completed replicate records.")
}
