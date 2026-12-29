#!/usr/bin/env Rscript
# Run with Rscript --vanilla script/enrichment/stratified/assay_test.R.
suppressPackageStartupMessages(library(data.table))
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(here,"assay.R"))
src <- c(file.path(here,"mpra.R"),"script/enrichment/mix18/mpra.R")
source(src[file.exists(src)][1])
test_sx_mpra <- function() {
  # SNP 2 is the only member in a duplicated region. Remove its entire CS,
  # even though the lead SNP 1 is clean. SNP 3 occurs in two CSs.
  v <- paste0("chr1_",1:6,"_A_G_b38")
  snps <- list(1:3,3,4,5,6,1)
  d <- data.table(method="npmle",gene=LETTERS[1:6],cs="L1",locus=1:6,
                  tissue=c(rep("Blood",4),"Liver","Brain"),n_snps=lengths(snps),
                  lead_snp=v[c(1,3:6,1)],lead_tied=c(FALSE,TRUE,rep(FALSE,4)),
                  cs_lfsr=c(.009,.01,.05,.1,.009,.01),
                  direction=c("positive","negative","negative","tie","positive","negative"),
                  paper_class=c("shared","additional","new","other_unmatched","new","shared"),
                  n_dup=c(1L,rep(0L,5)))
  d <- rbind(d,copy(d)[,method:="unimodal"])
  x <- data.table(i=rep(seq_len(nrow(d)),d$n_snps),snp=v[unlist(rep(snps,2))])
  x[,':='(method=d$method[i],tissue=d$tissue[i],gene=d$gene[i])]
  assay <- function(ids,t) {
    y <- if (t=="Blood") cbind(c(1,0,0,NA,1,NA),c(1,1,0,NA,1,NA)) else matrix(NA_integer_,6,2)
    dimnames(y) <- list(v,e18_mpra_tracks(t))
    y[ids,,drop=FALSE]
  }
  base <- rbindlist(lapply(c("Blood","Liver"),function(t) {
    rbindlist(lapply(c("all","no_segdup"),function(m) {
      a <- assay(if(m=="all") v else v[-2],t)
      data.table(tissue=t,annotation=colnames(a),mask=m,hits=colSums(a,na.rm=TRUE),
                 measured_variants=colSums(!is.na(a)),background=colMeans(a,na.rm=TRUE))
    }))
  }))
  ans <- sx_mpra(d,x,assay,base[.N:1])
  stopifnot(!anyDuplicated(ans,by=c("method","tissue","mask","track","estimand",
                                    "cutoff","group","stratum")),
            all(ans[tissue=="Liver",is.na(fraction) & is.na(fold) & assayed_sets==0L]),
            !any(ans$tissue=="Brain"),all(ans[assayed_sets==0L,is.na(fraction)]),
            all(ans$eligible==ans$sets+ans$excluded_ties),
            all(ans$sets==ans$assayed_sets+ans$unassayed_sets))
  g <- ans[method=="npmle" & tissue=="Blood" & track=="mpra_k562_tier1" &
           cutoff==.05 & group=="called" & stratum=="all"]
  full <- g[mask=="all" & estimand=="member"]
  clean <- g[mask=="no_segdup" & estimand=="member"]
  stopifnot(nrow(full)==1L,full$sets==2L,full$assayed_sets==2L,
            full$assayed_occurrences==4L,full$assayed_unique_snps==3L,full$hit_occurrences==1L,
            full$fraction==1/6,full$background==1/2,full$fold==1/3,
            clean$assayed_sets==1L,clean$background==2/3,clean$fraction==0,
            g[mask=="all" & estimand=="lead",excluded_ties]==1L,
            g[mask=="all" & estimand=="lead",fraction]==1,
            g[mask=="no_segdup" & estimand=="lead",is.na(fraction)])
  p <- ans[method=="unimodal" & mask=="all" & track=="mpra_k562_tier12" &
           estimand=="member" & stratum=="all"]
  stopifnot(p[group=="all",pct_assayed_sets]==75,p[group=="all",hit_sets]==2L,
            identical(p[group=="called",sets],1:3),
            p[cutoff==.05 & group=="positive",fraction]==2/3,
            p[cutoff==.05 & group=="negative",fraction]==0,
            p[cutoff==.05 & group=="other",fraction]==1)
  stopifnot(inherits(try(sx_mpra(d,x[-1],assay,base),silent=TRUE),"try-error"),
            inherits(try(sx_mpra(d,x,assay,base[-1]),silent=TRUE),"try-error"))
  message("CS-level MPRA tests passed.")
}
test_sx_mpra()
