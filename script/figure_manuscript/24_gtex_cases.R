#!/usr/bin/env Rscript
# Run from the susie_mix root. Optional argument is a new output directory.
# Figure 3 uses the original verified RCC export for TSKS and MYLK4.
# No genotype files or refitting are needed.
source("script/plot/functions/gtex_cases.R")

make_gtex_cases <- function(out) {
  priors <- c("npmle", "unimodal")
  src <- file.path("slider_fit_npmle_unimod/summaries", priors,
                   "vs_susie1.0/plot/multi_tissue_slider/high_purity_members.csv")
  bf_file <- "summary/analysis/validated_lbf_66127123_01/evidence.csv"
  gains_file <- "summary/analysis/gtex_gain_examples_65958480_01/gain_regions.csv"
  focal <- "summary/analysis/focal_loci_66173564_01/l1td1_shared.csv"
  keep <- c("gene","tissue","snp","cs","lead","n0","n1","n2","delta_mean",
            "delta_lo","delta_hi","lfsr","method","status","pip")
  leads <- do.call(rbind, lapply(src, function(file) {
    z <- as.data.frame(data.table::fread(file, select=keep))
    subset(z, lead & status=="ok" & ((gene=="L1TD1" & snp=="chr1_62195833_G_A_b38_G") |
           (gene=="TSKS" & tissue=="Skin" & method=="npmle")))
  }))
  a <- subset(leads, gene=="L1TD1")
  ref <- read.csv(focal)
  key <- function(tissue,prior) paste(tissue,prior)
  j <- match(key(a$tissue,a$method), key(ref$tissue,ref$model))
  stopifnot(nrow(a)==18, nrow(ref)==18, !anyNA(j), !anyDuplicated(j),
            all(ref$n_snps[j]==1L), all(ref$lead_snp[j]==a$snp),
            max(abs(ref$lead_delta_mean[j]-a$delta_mean))<1e-8,
            all(a$delta_mean > 0), all(table(a$tissue,a$method)==1),
            all((a$lfsr<0.05)==(a$tissue %in% c("Skin","Adipose Tissue","Breast","Blood Vessel"))))
  bf <- read.csv(bf_file)
  b <- merge(subset(leads,gene=="TSKS"),
             subset(bf, gene=="TSKS" & tissue=="Skin" & model=="npmle",
                    select=c(cs,lead_snp,n_snps,component_lbf,lead_lbf)),
             by.x=c("cs","snp"),by.y=c("cs","lead_snp"))
  b <- b[order(b$cs),]
  cset <- subset(bf,gene=="MYLK4" & tissue=="Lung" & cs=="L2" & model!="unimodal")
  cset <- cset[match(c("additive","npmle"),cset$model),]
  stopifnot(nrow(b)==2, all(b$n_snps==1), all(round(b$component_lbf,2)==c(88.71,8.26)),
            all(b$snp==c("chr19_49762292_T_G_b38_T","chr19_49761973_C_T_b38_C")),
            all(cset$lead_snp=="chr6_2671160_G_A_b38_G"),
            all(round(cset$purity,3)==c(0.350,0.863)),all(cset$n_snps==c(3,2)))
  gains <- subset(read.csv(gains_file), threshold==0.05)
  tally <- function(z) c(pairs=nrow(z), extra=sum(z$slider_hp-z$susie_hp),
                         no_call=sum(z$called_sets=="neither"),
                         eligible=sum(z$forced_mass=="none"),
                         eligible_no_call=sum(z$called_sets=="neither" & z$forced_mass=="none"))
  counts <- t(vapply(split(gains,gains$method),tally,numeric(5)))
  stopifnot(all(counts["npmle",]==c(2279,2491,2059,1235,1072)),
            all(counts["unimodal",]==c(2257,2467,2071,1221,1087)))
  if (dir.exists(out)) stop("Choose a fresh output directory")
  stopifnot(dir.create(out,recursive=TRUE))
  inputs <- c(src,bf_file,gains_file,focal,"script/figure_manuscript/24_gtex_cases.R",
              "script/plot/functions/gtex_cases.R")
  tables <- list(l1td1=a,tsks=b,mylk4=cset,regional_counts=data.frame(prior=rownames(counts),counts),
                 inputs=data.frame(file=inputs,md5=unname(tools::md5sum(inputs))))
  for (name in names(tables))
    write.csv(tables[[name]], file.path(out,paste0(name,".csv")),row.names=FALSE)
  grDevices::cairo_pdf(file.path(out,"gtex_cases.pdf"),width=7.1,height=6.15,family="Arial")
  on.exit(grDevices::dev.off(),add=TRUE)
  plot_gtex_cases(a,b,cset)
  print(counts)
  message("Figure and source tables in ",out)
}

if (sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  stopifnot(length(args)<=1L)
  make_gtex_cases(if(length(args)) args[1L] else "plot/analysis/gtex_loci_66173564_01")
}
