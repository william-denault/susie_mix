#!/usr/bin/env Rscript
# Run from the project root or alongside cs.R in the standalone release.
suppressPackageStartupMessages(library(data.table))
if (!exists("cs_stratified",mode="function")) {
  here <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
  path <- file.path(dirname(here),"cs.R")
  if (!file.exists(path)) path <- "script/enrichment/stratified/cs.R"
  source(path)
}
test_cs <- function() {
  top <- tempfile("strata-cs-")
  review <- file.path(top,"review")
  dir.create(review,recursive=TRUE)
  g <- seq_len(8L)
  v <- function(j) paste0("chr1_",100+j,"_A_T_b38")
  # 1,2,3,4 are shared. 2 loses its additive partner. 4 has a tied Slider
  # lead. 5 overlaps a discarded additive set. 6 is new. 7 is removed.
  # 8 has no high-purity overlap in a region with another additive CS.
  s <- data.table(gene=paste0("G",g),tissue=ifelse(g==7,"Ovary","Brain"),
                  locus=paste0("chr1_",c(1,2,3,4,1,2,4,5)),component=1L,cs="L1",
                  method="npmle",model="slider",n_snps=3L,purity=.85,
                  lead_snp=v(g),lead_tied=g==4L,
                  class=c(rep("shared",4),rep("new",3),"non_overlapping"),
                  additional=g %in% 5:7,pair=ifelse(g<=4L,1L,NA_integer_),
                  degree=as.integer(g<=4L),changed_lead=c(FALSE,TRUE,TRUE,rep(NA,5)))
  a <- copy(s[c(1:4,8)])
  a[,':='(model="additive",lead_snp=v(c(1,12,13,14,18)),lead_tied=FALSE)]
  hp <- rbind(s,a)
  orig <- copy(hp)
  orig[gene=="G5",':='(degree=1L,pair=1L,class="shared",additional=FALSE)]
  orig <- rbind(orig,copy(orig[gene=="G5"])[,':='(model="additive",purity=.2,n_snps=30L)])
  both <- function(x) rbind(x,copy(x)[,method:="unimodal"])
  for (name in c("purity_gt_0.5","all_reported")) {
    dir.create(file.path(top,name))
    p <- both(if (name=="purity_gt_0.5") hp else orig)
    all_ann <- rbindlist(lapply(cs_tracks,function(k) {
      a <- copy(p)
      a[,':='(annotation=k,background=.2,full_A=ifelse(model=="slider",.6,.4),
              lead_A=ifelse(lead_tied,NA_real_,1))]
      if (k==cs_tracks[3]) a[,full_A:=.25]
      a
    }))
    fwrite(all_ann,file.path(top,name,"enrichment_signals.csv"))
  }
  x <- both(hp)[method=="npmle" | model=="slider"]
  x[model=="slider",model:=method]
  z <- x[,.(gene,tissue,locus,model,cs,n_snps,purity,lead=paste0(lead_snp,"_A"),
             lead_tied,lead_dup=FALSE,mass_clean=.75,
             n_dup=as.integer(gene=="G7" | (gene=="G2" & model=="additive")))]
  fwrite(z,file.path(review,"cs_mask.csv"))
  for (scope in c("all","no_segdup")) {
    dir.create(file.path(review,scope))
    mask <- scope!="all"
    tab <- rbindlist(lapply(if (mask) cs_tracks[1:2] else cs_tracks,function(k) {
      a <- z[!mask | n_dup==0,.(gene,tissue,locus,model,cs,n_snps,purity,
                        full_A=ifelse(model=="additive",.4,.6),
                        lead_A=ifelse(lead_tied,NA_real_,1),annotation=k,background=.2)]
      if (mask) a[,':='(full_A=ifelse(model=="additive",.30/.75,.51/.75),background=.25)]
      if (k==cs_tracks[3]) a[,full_A:=.25]
      a
    }))
    fwrite(tab,file.path(review,scope,"cs_scores.csv"))
  }
  p <- c(.009,.01,.049,.05,.099,.10,1,.2)
  delta <- both(s[,.(gene,tissue,cs,component,method,lead_snp,
                    cs_lfsr=p,cs_p_dominant_like=ifelse(g%%2==1,1-p,0),
                    cs_p_recessive_like=ifelse(g%%2==0,1-p,0),
                    cs_delta_mean=c(.5,-.4,.32,-.2,.35,-.09,0,-.02))])
  ans <- cs_stratified(review,delta,top,file.path(top,"out"))
  a <- ans$estimates[method=="npmle" & annotation==cs_tracks[1] & subset=="all"]
  u <- a[score=="full" & group=="all" & comparison=="slider_vs_local"]
  stopifnot(nrow(u)==2L, u[mask=="all",sets]==8L,u[mask=="no_segdup",sets]==7L,
            abs(u[mask=="all",estimate_pp]-40)<1e-9,
            abs(u[mask=="no_segdup",estimate_pp]-43)<1e-9)
  b <- a[mask=="no_segdup" & comparison=="slider_vs_matched_additive" & group=="all"]
  stopifnot(nrow(b)==2L,b[score=="full",sets]==3L,b[score=="lead",sets]==2L,
            b[score=="lead",excluded_ties]==1L,abs(b[score=="full",estimate_pp]-28)<1e-9)
  h <- a[score=="full" & mask=="all" & comparison=="slider_vs_local"]
  stopifnot(identical(h[group=="low",sets],c(1L,3L,5L)),
            identical(h[group=="positive",sets],c(1L,2L,3L)),
            sum(h[stratification=="lfsr_bin",sets])==8L,
            sum(h[stratification=="abs_mean_delta_bin",sets])==8L,
            h[group=="low" & cutoff==.01,is.na(se_pp)],
            all(ans$membership[gene=="G5",paper_class]=="additional"),
            all(ans$membership[gene=="G6",paper_class]=="new"),
            all(ans$membership[gene=="G8",paper_class]=="other_unmatched"),
            all(a[comparison=="slider_vs_low_purity_additive",mask]=="all"),
            !any(ans$estimates[mask=="no_segdup",annotation]==cs_tracks[3]),
            any(ans$contrasts$subset=="changed_lead" & ans$contrasts$ref_subset=="same_lead"),
            nrow(ans$by_tissue[tissue=="Ovary" & mask=="no_segdup"])==0L)
  # Correlated contrasts on identical blocks have zero variance when the
  # score vectors differ by a constant. Independently estimated SEs would
  # make this example fail.
  d <- data.table(gene=letters[1:4],tissue="A",locus=c("1","2","1","2"),region=1:4)
  scores <- matrix(c(.3,.6,.2,.5),4)
  st <- function(i) cs_stat(i,d,scores,matrix(0,4),rep(FALSE,4))
  ci <- cs_interval(st(1:2),st(3:4))
  stopifnot(abs(ci$estimate_pp-10)<1e-10,ci$se_pp<1e-10,ci$joint_blocks==2L)
  zs <- cs_read_sets(review)
  archive <- cs_archive(top)
  stopifnot(inherits(try(cs_metadata(zs,delta[-1],archive),silent=TRUE),"try-error"),
            inherits(try(cs_metadata(zs,rbind(delta,delta[1]),archive),silent=TRUE),"try-error"))
  message("CS stratification tests passed.")
}
test_cs()
