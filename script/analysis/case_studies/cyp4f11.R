#!/usr/bin/env Rscript
# One locus, two Slider priors and two comparators. Run from the project root.
suppressPackageStartupMessages(library(data.table))
a <- "chr19_15934939_G_A_b38_G"
b <- "chr19_15917047_A_T_b38_A"
partner <- "chr19_15941423_C_T_b38_C"
tissues <- c("Thyroid","Adrenal Gland","Small Intestine")
priors <- c("npmle","unimodal")
scan <- "e1997c7d83caa2c6e82a0fcef191cbf6"
mix <- file.path("summary/susie_mix/iteration_018_snp",scan,"tables")
cmp <- function(m,file) file.path("slider_fit_npmle_unimod/summaries",m,"vs_susie1.0",file)
input <- list(
  cs=cmp(priors,"agreement_cs.csv"),
  members=cmp(priors,"plot/multi_tissue_slider/high_purity_members.csv"),
  mask=file.path("enrichment/comparison/mix18_segdup",scan,"tables/cs_mask.csv"),
  mixcs=file.path(mix,"mix_cs.csv"),mixsnps=file.path(mix,"snps.csv"),
  mixmembers=file.path(mix,"members.csv"),
  comp="summary/analysis/gtex_case_extensions_65958480_02/components.csv",
  ell="summary/analysis/validated_lbf_66173564_01/regions.csv",
  lbf="summary/analysis/validated_lbf_66173564_01/evidence.csv",
  prior="output/figure_manuscript/priors/prior_ranked.csv",
  beta="output/figure_manuscript/s40_npmle/slider_lead_effects_npmle.rds")
# Only parse records for this gene. The archived CSVs have one line per record.
gene_rows <- function(p) {
  f <- file(p,"rb")
  on.exit(close(f))
  head <- readLines(f,1L)
  hits <- character()
  repeat {
    rows <- readLines(f,2000L,warn=FALSE)
    if(!length(rows)) break
    hits <- c(hits,grep("CYP4F11",rows,value=TRUE,fixed=TRUE))
  }
  fread(text=paste(c(head,hits),collapse="\n"),na.strings=c("","NA"))[gene=="CYP4F11"]
}
as_members <- function(s) strsplit(s,";",fixed=TRUE)[[1]]
extract <- function() {
  both <- lapply(input$cs,gene_rows)
  cols <- c("tissue","cs","members","lead_snp","purity","lead_pip")
  stopifnot(identical(both[[1]][model=="additive",..cols],both[[2]][model=="additive",..cols]))
  sets <- rbindlist(list(both[[1]][model=="additive"],
      both[[1]][model=="slider"][,model:="npmle"],both[[2]][model=="slider"][,model:="unimodal"]))
  sets <- sets[,.(model,tissue,cs,lead_snp,lead_pip,n_snps,purity,members)]
  mx <- gene_rows(input$mixcs)[retained==TRUE]
  mm <- gene_rows(input$mixmembers)[retained==TRUE,.(members=paste(snp,collapse=";")),by=.(tissue,cs)]
  sets <- rbind(sets,merge(mx,mm,by=c("tissue","cs"))[,.(model="mix",tissue,cs,lead_snp=lead,
       lead_pip,n_snps,purity,members)])
  mask <- gene_rows(input$mask)
  sets <- merge(sets,mask[,.(tissue,model,cs,n_dup,lead_tied)],by=c("tissue","model","cs"),all.x=TRUE)
  stopifnot(!anyDuplicated(sets,by=c("model","tissue","cs")),
       all(lengths(strsplit(sets$members,";",fixed=TRUE))==sets$n_snps),
       all(mapply(function(l,s)l %in% as_members(s),sets$lead_snp,sets$members)))
  for (target in c(a,b,partner)) {
    nm <- paste0("contains_",strsplit(target,"_",fixed=TRUE)[[1]][2])
    sets[,(nm):=vapply(members,function(s)target %in% as_members(s),logical(1))]
  }
  site <- function(m,t,c) {
    z <- sets[model==m & tissue==t & cs==c]
    stopifnot(nrow(z)==1L)
    z
  }
  # Compare adrenal L2 against all additive CSs (any purity), both Slider
  # priors and the retained SNP-first MIX CSs. Labels do not define overlap.
  overlaps <- rbindlist(lapply(c(priors,"mix"),function(m) {
    ref <- site(m,"Adrenal Gland","L2")
    s <- as_members(ref$members)
    u <- copy(sets)
    common <- lapply(strsplit(u$members,";",fixed=TRUE),intersect,y=s)
    u[,':='(adrenal_model=m,adrenal_n=length(s),common=lengths(common),
           shared_snps=vapply(common,paste,character(1),collapse=";"),
           jaccard=lengths(common)/(n_snps+length(s)-lengths(common)),
           same_lead=lead_snp==ref$lead_snp)]
    u[,members:=NULL][]
  }))
  for (m in priors) {
    q <- overlaps[adrenal_model==m & tissue=="Thyroid"]
    stopifnot(q[model=="additive",.N]==2,q[model=="additive",sum(common)]==0,
       q[model==m & cs=="L3",common]==2,site(m,"Thyroid","L3")$lead_snp==b,
       setequal(as_members(site(m,"Thyroid","L3")$members),c(b,partner)),
       site(m,"Adrenal Gland","L2")$lead_snp==b,
       site(m,"Thyroid","L2")$lead_snp==a,site(m,"Thyroid","L2")$n_snps==1,
       all(as_members(site(m,"Small Intestine","L1")$members) %in%
           as_members(site("additive","Small Intestine","L1")$members)))
  }
  stopifnot(overlaps[adrenal_model=="mix" & tissue=="Thyroid" &
            model=="additive" & cs=="L1",same_lead & common==10])
  # Keep the SNP-level calls separate from the credible-set summaries.
  mem <- rbindlist(lapply(input$members,gene_rows))
  leads <- mem[snp==a & lead==TRUE & purity>.5,
       .(method,tissue,cs,snp,n0,n1,n2,pip,delta_mean,delta_lo,delta_hi,lfsr)]
  bb <- as.data.table(readRDS(input$beta)$data)[gene=="CYP4F11" & lead_snp==a,
       .(tissue,beta,lead_delta_mean)]
  leads <- merge(leads,bb,by="tissue",all.x=TRUE)
  leads <- merge(leads,fread(input$prior)[,.(tissue,donors,npmle_pct,unimodal_pct)],by="tissue",all.x=TRUE)
  stopifnot(!anyDuplicated(leads,by=c("method","tissue")),nrow(leads)==40,
      leads[method=="npmle" & lfsr<.05,.N]==13,leads[method=="unimodal" & lfsr<.05,.N]==14,
      all(leads$beta<0),all(leads$delta_mean<0),all(leads$n0+leads$n1+leads$n2==leads$donors),
      leads[method=="npmle",max(abs(lead_delta_mean-delta_mean))]<1e-6)
  setnames(leads,"beta","npmle_beta")
  leads[,lead_delta_mean:=NULL]
  comp <- gene_rows(input$comp)[tissue %in% tissues]
  ev <- gene_rows(input$lbf)
  detail <- merge(sets[tissue %in% tissues],comp[,.(tissue,model,cs,lead_snp,
     lead_delta_mean,lead_lfsr,lead_delta_forced,lead_n2,cs_delta_mean,cs_lfsr)],
     by=c("tissue","model","cs","lead_snp"),all.x=TRUE)
  detail <- merge(detail,ev[,.(tissue,model,cs,lead_snp,component_lbf,lead_lbf)],
      by=c("tissue","model","cs","lead_snp"),all.x=TRUE)
  stopifnot(detail[model %in% priors,all(is.finite(cs_lfsr))],
            detail[model!="mix",all(is.finite(component_lbf))],
            detail[model %in% priors & tissue=="Adrenal Gland" & cs=="L2",all(lead_delta_forced & lead_n2==4)])
  scores <- gene_rows(input$ell)[tissue %in% tissues]
  stopifnot(nrow(scores)==6,all(scores$status=="comparable"))
  list(sets=sets,adrenal_L2_overlaps=overlaps,shared_lead=leads,focus=detail,
       fit_scores=scores,other_model_pips=gene_rows(input$mixsnps)[tissue %in% tissues])
}
run <- function(id="cyp4f11_65958480_01") {
  stopifnot(grepl("^[a-z0-9_]+$",id))
  dest <- file.path("summary/analysis",id)
  if (file.exists(dest)) stop("Choose a fresh ID")
  out <- extract()
  paths <- c("script/analysis/case_studies/cyp4f11.R",unlist(input))
  manifest <- data.table(file=paths,sha256=vapply(paths,function(p)
    digest::digest(file=p,algo="sha256"),character(1)))
  dir.create(dest,recursive=TRUE)
  fwrite(manifest,file.path(dest,"inputs.csv"))
  for(n in names(out)) fwrite(out[[n]],file.path(dest,paste0(n,".csv")))
  writeLines(capture.output(sessionInfo()),file.path(dest,"session.txt"))
  print(out$adrenal_L2_overlaps[tissue=="Thyroid" & (model=="additive"|model==adrenal_model),
              .(adrenal_model,adrenal_n,model,cs,n_snps,common,same_lead)])
  print(out$shared_lead[,.(tissues=.N,negative=sum(delta_mean<0),called=sum(lfsr<.05)),by=method])
  invisible(out)
}
if (sys.nframe()==0L) do.call(run,as.list(commandArgs(TRUE)))
