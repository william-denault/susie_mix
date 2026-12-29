#!/usr/bin/env Rscript
# Small four-method run, including a tied lead, an all-duplicated region,
# no active effects, missing MIX coverage, and a duplicated SNP outside a CS.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
engine <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
driver <- file.path(engine,"run_iteration18.R")
if (!file.exists(driver)) driver <- "script/generate_summary/susie_mix/run_iteration18.R"
source(driver)
for (f in c("analysis.R","summaries.R","slider_reader.R","mpra.R","segdup.R","segdup_report.R"))
  source(file.path(engine,f))
snps <- paste0("chr1_",1:4,"_A_C_b38_A")
cols <- rep(c("additive","recessive","dominant"),each=4L)
X <- matrix(rep(rep(0:2,20),4),ncol=4,dimnames=list(NULL,snps))
mix18_genotypes <- function(...) function(...) X
add <- data.frame(predictor_index=1:4,predictor_name=snps,snp=snps,coding="additive")
map <- data.frame(predictor_index=1:12,predictor_name=paste(rep(snps,3),cols,sep="__"),
                  snp=rep(snps,3),coding=cols)
toy <- function(q,members,active=TRUE) {
  a <- rbind(rep(.25,4),q)
  colnames(a) <- snps
  sets <- if(active) list(cs=list(L2=members),cs_index=2L,
     purity=data.frame(min.abs.corr=.97,row.names="L2")) else list(cs=NULL)
  list(alpha=a,pip=if(active) q else rep(0,4),V=c(0,as.numeric(active)),sets=sets)
}
em_join_gene <- function(file,context) {
  active <- context$active
  m <- list(alpha=matrix(c(.44,0,.01,0,.52,.03,0,0,0,0,0,0),1),V=as.numeric(active))
  list(Blood=list(n_ind=60L,susie_add=toy(c(.92,.07,.01,0),1:2,active),
          weighted_fit_mix=m,add_predictor_map=add,mix_predictor_map=map))
}
e18_slider_gene <- function(ctx,gene,method) {
  q <- if (method=="npmle") toy(c(.96,.03,.01,0),1L,ctx$active) else
                           toy(c(.5,0,.5,0),c(1L,3L),ctx$active)
  list(Blood=e18_slider_reduce(q,snps,as.character(1:60),"ok"))
}
mpra <- function(snps,tissue) matrix(c(1L,0L,0L,NA,1L,1L,0L,NA),4,dimnames=list(snps,NULL))
support <- data.table(gene=LETTERS[1:5],tissue="Blood",locus=paste0("chr1_",1:5),
        n_common_snps=4L,n_samples_additive=60L,sample_check="counts_match_ids_unavailable")
setkey(support,gene)
# Different coordinates for independent windows are unnecessary for BED tests.
# Keep MPRA on a single window here so repeated assay IDs stay consistent.
one <- function(gene,dup,active=TRUE) {
  ann <- function(s) matrix(c(TRUE,TRUE,FALSE,FALSE,FALSE,TRUE,TRUE,FALSE,dup),4,
                            dimnames=list(snps,e18_tracks))
  ct <- list(active=active,iteration_dir=".")
  sd_gene(gene,NULL,ct,".",ann,ct,support,mpra)
}
a <- one("A",c(FALSE,TRUE,FALSE,FALSE))
stopifnot(a$sd_sets$n_dup[a$sd_sets$model=="additive"]==1L,
          all(a$sd_sets$n_dup[a$sd_sets$model!="additive"]==0L),
          a$sd_sets$lead_tied[a$sd_sets$model=="unimodal"],
          nrow(a$members)==1L,a$members$alpha[1]==.96,a$mix_cs$n_snps[1]==1L)
# Ensure the tested SNP masks agree for the assayed SNPs across regions.
b <- one("B",c(FALSE,TRUE,FALSE,TRUE),FALSE)
c1 <- one("C",c(FALSE,TRUE,FALSE,FALSE))
d <- one("D",rep(TRUE,4))
stopifnot(!NROW(b$sd_sets),sum(b$sd_bins$clean)==8L,sum(d$sd_bins$clean)==0L)
# The other windows are in different, non-assayed tissues.
for (k in c("b","c1","d")) {
  z <- get(k)
  i <- match(toupper(substr(k,1,1)),support$gene)
  support[i,tissue:="Brain"]
  z <- z[!startsWith(names(z),"mpra_")]
  assign(k,lapply(z,function(y) { y$tissue <- rep("Brain",nrow(y)); y }))
}
rows <- mix18_bind(list(mix18_bind(list(a,b)),mix18_bind(list(c1,d))))
out <- tempfile()
counts <- sd_report("",support,rows,out,check_archive=FALSE)
stopifnot(counts[cutoff==.5 & rule=="any_member" & model=="npmle",sets]==2L,
          counts[cutoff==.5 & rule=="any_member" & model=="additive",sets]==0L,
          counts[cutoff==.5 & rule=="lead" & model=="additive",sets]==2L,
          all(counts[rule=="joint_region" & cutoff==.5,sets]==0L),
          counts[rule=="joint_region" & cutoff==.99 & model=="mix",sets]==2L)
raw <- fread(file.path(out,"all","pip_four_models.csv"))
clean <- fread(file.path(out,"no_segdup","pip_four_models.csv"))
cs <- fread(file.path(out,"no_segdup","cs_scores.csv"))
stopifnot(all(raw$n_total==16L),all(clean$n_total==8L),
          all(clean$annotation %in% sd_tracks),nrow(cs)==12L,
          !any(cs$model=="additive"),all(is.na(cs[model=="unimodal",lead_A])),
          all(abs(cs[annotation==sd_tracks[1] & model=="mix",full_A]-.96/.97)<1e-9),
          all(abs(cs[annotation==sd_tracks[1],background]-1/3)<1e-9),
          all(clean[bin==6 & model=="mix",n]==2L))
message("Four-model masking test passed.")
