#!/usr/bin/env Rscript
# Run with Rscript --vanilla script/enrichment/stratified/member_test.R.
# --local also checks the original paired archive before adding MIX.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(here,"member.R"))
source(file.path(here,"cs.R"))
ids <- paste0("chr1_",1:7,"_A_G_b38_A")
bed <- function(snps) {
  lookup <- cbind(phastcons_100way_element=1:7==3L,dnase_cluster_pooled=1:7<=3L,
                  segmental_duplication=1:7==2L)
  rownames(lookup) <- ids
  lookup[snps,,drop=FALSE]
}
assay <- function(snps,t) {
  score <- ifelse(snps==ids[3],NA_real_,as.numeric(snps==ids[2]))
  cbind(tier1=setNames(score,snps),tier12=score)
}
# SNP 1 has clean position but belongs to a CS touching duplicated SNP 2.
# SNP 3 is a tied lead. SNP 4 is forced in Liver. SNP 5 has one lfsr exactly
# 0.05. SNP 6 is absent from matched Liver. SNP 7 also belongs to gene B.
pair <- function(gene,j,cs,pip,lfsr,lead,sign="positive") {
  data.table(gene,tissue=c("Blood","Liver"),snp=ids[j],cs,purity=.8,
             lead,pip,status=ifelse(is.na(lfsr),"forced_delta_zero","ok"),lfsr,
             direction=sign,method="npmle")
}
d <- rbind(pair("A",1,"L1",.9,.005,TRUE),
           pair("A",2,"L1",.05,.005,FALSE,c("positive","negative")),
           pair("B",3,"L2",.45,.02,TRUE),
           pair("B",7,"L2",.45,.3,FALSE),
           pair("C",4,"L1",.9,c(.02,NA),TRUE),
           pair("D",5,"L1",.95,c(.02,.05),TRUE),
           pair("E",6,"L1",.9,.02,TRUE),
           pair("F",7,"L1",.9,.3,TRUE))
s <- d[lead==TRUE & !(gene=="E" & tissue=="Liver"),.(gene,tissue,model=method,cs,purity,
       n_dup=as.integer(gene=="A"),lead_tied=gene=="B",lead=snp,
       bg_phastcons_100way_element=.1,bg_dnase_cluster_pooled=.3,
       bg_segmental_duplication=as.integer(gene=="A")*.25,
       bg_clean_phastcons_100way_element=.2,bg_clean_dnase_cluster_pooled=.4)]
f <- tempfile()
out <- tempfile()
fwrite(d,f)
n <- member_report(s,out,c(npmle=f),bed,assay)
z <- n[support=="member" & mask=="all"]
stopifnot(z[cutoff==.01 & group=="recurrent",pairs]==2L,
          z[cutoff==.05 & group=="recurrent",pairs]==3L,
          z[cutoff==.10 & group=="recurrent",pairs]==4L,
          z[cutoff==.05 & group=="eligible",pairs]==6L,
          z[cutoff==.05 & group=="eligible",unique_snps]==5L,
          z[cutoff==.05 & group=="mixed",pairs]==1L,
          z[cutoff==.05 & group=="concordant",pairs]==2L,
          n[cutoff==.05 & support=="member" & mask=="no_segdup_snp" & group=="recurrent",pairs]==2L,
          n[cutoff==.05 & support=="member" & mask=="no_segdup_cs" & group=="recurrent",pairs]==1L,
          n[cutoff==.05 & support=="untied_lead" & mask=="all" & group=="recurrent",pairs]==1L,
          n[cutoff==.05 & support=="untied_lead" & mask=="no_segdup_cs" & group=="recurrent",pairs]==0L)
e <- fread(file.path(out,"member_enrichment.csv"))
e <- e[cutoff==.05 & group=="recurrent" & annotation==member_tracks[1] & support=="member"]
stopifnot(abs(e[mask=="all" & weighting=="gene_snp",fraction]-1/3)<1e-10,
          e[mask=="all" & weighting=="equal_gene",fraction]==.5,
          e[mask=="no_segdup_cs" & weighting=="equal_gene",fold_vs_tested]==5)
q <- fread(file.path(out,"member_mpra.csv"))
q <- q[cutoff==.05 & mask=="all" & support=="member" & annotation=="tier1" & tissue=="Blood"]
stopifnot(q[group=="recurrent",assayed]==2L,q[group=="recurrent",unique_snps]==3L,
          q[group=="recurrent",hits]==1L,q[group=="other",unique_snps]==2L,
          q[group=="mixed",hits]==1L)
fixture <- rbind(s,copy(s)[,model:="unimodal"])
delta <- fixture[,.(gene,tissue,cs,method=model,lead_snp=lead,cs_lfsr=ifelse(gene=="D",.05,.02),
             lead_pip=ifelse(gene=="C",.65,.95),cs_p_dominant_like=as.numeric(tissue=="Blood"),
             cs_p_recessive_like=as.numeric(tissue=="Liver"))]
member_cs_leads(fixture,delta,out,assay,bed)
rec <- fread(file.path(out,"cs_lead_stats.csv"))
rec <- rec[method=="unimodal" & annotation==member_tracks[1] & weighting=="gene_snp" & group=="mixed"]
stopifnot(rec[cutoff==.05 & mask=="all" & min_pip==0,pairs]==3L,
          rec[cutoff==.05 & mask=="no_segdup_cs" & min_pip==.90,pairs]==1L,
          rec[cutoff==.10 & mask=="all" & min_pip==.50,pairs]==4L)
fwrite(rbind(d,d[1]),f)
stopifnot(inherits(try(member_input(f,"npmle",s,bed,NULL),silent=TRUE),"try-error"))
message("Member recurrence fixtures passed.")

if ("--local" %in% commandArgs(TRUE)) {
  source("script/generate_summary/susie_mix/mix_tracks.R")
  source("script/enrichment/mix18/slider_reader.R")
  source("script/enrichment/mix18/mpra.R")
  run <- readLines("slider_fit_npmle_unimod/summaries/followup/enrichment/latest_verified.txt")[1]
  flags <- fread("enrichment/comparison/mix18/segdup_local/cs_flags.csv")
  k <- fread(file.path(run,"purity_gt_0.5","enrichment_signals.csv"),
     select=c("method","gene","tissue","cs","model","annotation","lead_tied","background"))
  k <- k[model=="slider" & annotation %in% member_tracks]
  k[,annotation:=paste0("bg_",annotation)]
  k <- dcast(k,method+gene+tissue+cs+lead_tied~annotation,value.var="background")
  k <- merge(k,flags[method!="additive"],by=c("method","gene","tissue","cs"))
  k[,model:=method]
  k[,lead:=lead_snp]
  k[,n_dup:=n_members_segdup]
  # Only unmasked windows are known locally. Keep unknown intersections NA.
  for (j in member_tracks[1:2])
    k[,paste0("bg_clean_",j):=ifelse(bg_segmental_duplication==0,get(paste0("bg_",j)),NA_real_)]
  local_out <- tempfile()
  n <- member_report(k,local_out,mpra=e18_mpra_reader(e18_mpra_spec(run)))
  q <- fread(file.path(local_out,"member_qc.csv"))
  stopifnot(identical(q$original_recurrent_005,c(3935L,3289L)),
            identical(n[cutoff==.05 & support=="member" & group=="recurrent",pairs],
                      c(3098L,2616L,1882L,2504L,2109L,1799L)))
  print(n[cutoff==.05 & support=="member" & group=="recurrent"])
  e <- fread(file.path(local_out,"member_enrichment.csv"))
  print(e[cutoff==.05 & group=="recurrent" & support=="member",
          .(method,mask,weighting,annotation,fraction,other_fraction)])
  message("Original three-method membership counts checked. These are not four-method estimates.")
}
