#!/usr/bin/env Rscript
# Rscript --vanilla script/enrichment/stratified/extras_test.R
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
for (src in c("cs.R","extras.R")) source(file.path(here,src))
a <- c("slider_fit_npmle_unimod/runtime/agreement_functions.R",
       "script/analysis_slider_npmle_unimod/agreement_functions.R")
source(a[file.exists(a)][1])
test_extras <- function() {
  # In A, pairing the strongest overlap first would leave Slider L2
  # unmatched. In B, two MIX sets intersect Slider, but the closest contains
  # a duplication. The clean analysis must drop the pair, not reassign it.
  snp <- function(i) paste0("chr1_",i,"_A_T_b38")
  sl <- list(1:6,7,10:11,20:21,30:31,40,50)
  mx <- list(c(1:5,7),6,10,10:12,20,30:31,40,51)
  s <- data.table(method="npmle",gene=c("A","A",LETTERS[2:6]),tissue="Blood",
                  cs=c("L1","L2",rep("L1",5)),locus=c("a","a",letters[2:6]),
                  n_snps=lengths(sl),lead_snp=snp(c(1,7,10,20,30,40,50)),
                  lead_tied=FALSE,n_dup=as.integer(1:7==4),purity=.8,
                  cs_lfsr=c(.009,.01,.02,.049,.05,.08,.002),
                  direction=c("positive","negative","positive","negative","negative","positive","negative"),
                  paper_class=c("shared","additional","new","other_unmatched","shared","shared","shared"))
  m <- rbind(s,copy(s)[,method:="unimodal"][gene=="A",direction:=ifelse(cs=="L1","negative","positive")])
  x <- s[,.(gene,tissue,cs,model="slider",n_snps,purity)]
  x[,members:=vapply(sl,function(i) paste(paste0(snp(i),"_A"),collapse=";"),"")]
  paths <- setNames(c(tempfile(),tempfile()),cs_priors)
  for (p in paths) fwrite(rbind(x[.N:1],copy(x)[,model:="additive"],
                                 copy(x[1])[,':='(cs="L3",purity=.50)]),p)
  members <- sx_members(m,paths)
  stopifnot(nrow(members)==sum(m$n_snps),all(members$snp %chin% snp(unlist(sl))))
  q <- data.table(gene=c("A","A","B","B",LETTERS[3:6]),cs=c("L1","L2","L1","L2",rep("L1",4)),
                  tissue="Blood",purity=.9,retained=TRUE,n_snps=lengths(mx),
                  lead=paste0(snp(c(7,6,10,11,20,30,40,51)),"_T"),
                  additive_share=1-(1:8)/10,dominant_share=(1:8)/40,
                  recessive_share=3*(1:8)/40,nonadditive_share=(1:8)/10)
  mm <- q[rep(1:8,lengths(mx)),..sx_ids]
  mm[,snp:=paste0(snp(unlist(mx)),"_T")]
  sets <- rbind(m[,.(gene,tissue,cs,model=method,n_snps,lead=paste0(lead_snp,"_A"),lead_tied,purity,n_dup)],
                q[,.(gene,tissue,cs,model="mix",n_snps,lead,lead_tied=gene=="D",purity,
                     n_dup=as.integer(gene=="B" & cs=="L2"))])[.N:1]
  for (t in cs_tracks[1:2]) {
    sets[,(t):=fcase(model=="mix",.3,model=="npmle",.5,default=.6)]
    sets[,paste0("lead_",t):=ifelse(lead_tied,NA_real_,as.numeric(model!="mix"))]
    sets[,paste0("clean_",t):=ifelse(n_dup>0,NA_real_,get(t)+.1*(model!="mix"))]
  }
  e <- sx_match(m,sets,members,mm,q)
  stopifnot(nrow(e)==12L,!any(e$gene=="F"),all(e[gene=="A",slider_cs]!=e[gene=="A",mix_cs]),
            all(e[gene=="B",mix_cs]=="L2"),all(e[gene=="B",jaccard]==2/3),
            all(e[gene=="A" & slider_cs=="L1",nonadditive_share]==.2),
            all(e[gene=="A" & slider_cs=="L2",nonadditive_share]==.1),
            all(e[gene=="B",dominant_share]==.1),all(e[gene=="B",recessive_share]==.3),
            all(e[gene=="B",additive_share]==.6),
            all(e$both_clean==!e$gene %chin% c("B","C")),
            all(e[gene=="A" & slider_cs=="L1",changed_lead]),
            all(!e[gene=="A" & slider_cs=="L2",changed_lead]),all(is.na(e[gene=="D",changed_lead])))
  z <- sx_compare(e,sets,m)
  stopifnot(!anyDuplicated(z,by=c("method","mask","track","estimand","cutoff","group","stratum")))
  v <- z[estimand=="full" & track==cs_tracks[1] & stratum=="all" & method=="npmle"]
  u <- v[mask=="all" & cutoff==.05]
  stopifnot(nrow(u)==4L,u[group=="called",sets]==4L,u[group=="other",sets]==2L,
            u[group=="positive",sets]==2L,u[group=="negative",sets]==2L,
            abs(u[group=="called",mean_mix_nonadditive_share]-.3)<1e-10,
            abs(u[group=="called",estimate_pp]-20)<1e-10,u[group=="called",blocks]==3L,
            v[mask=="no_segdup" & cutoff==.05 & group=="called",sets]==2L,
            abs(v[mask=="no_segdup" & cutoff==.05 & group=="called",estimate_pp]-30)<1e-10,
            v[mask=="all" & cutoff==.10 & group=="called",sets]==6L,
            v[mask=="all" & cutoff==.01 & group=="called",sets]==1L,
            v[mask=="all" & cutoff==.01 & group=="positive",sets]==1L,
            !any(z[method=="unimodal" & cutoff==.01,group]=="positive"),
            !any(z[mask=="no_segdup",stratum] %chin% c("new","other_unmatched")),
            !any(z[estimand=="lead",stratum]=="tie"),
            all(z[estimand=="lead" & stratum=="all" & cutoff==.10 & mask=="all" &
                    group=="called",sets]==5L))
  invalid <- copy(q)[1,nonadditive_share:=.9]
  missing <- copy(sets)[model=="mix" & gene=="A",dnase_cluster_pooled:=NA_real_]
  stopifnot(inherits(try(sx_match(m,sets,members,mm[-1],q),silent=TRUE),"try-error"),
            inherits(try(sx_match(m,sets,members,mm,invalid),silent=TRUE),"try-error"),
            inherits(try(sx_compare(e,missing,m),silent=TRUE),"try-error"))
  message("Matched Slider and collapsed MIX tests passed.")
}
test_extras()
