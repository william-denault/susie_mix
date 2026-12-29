#!/usr/bin/env Rscript
# From susie_mix, run with a tab-separated panel/trait/path manifest and fresh destination.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
cr_home <- "script/analysis/slider/coloc_report"
source(file.path(cr_home,"tables.R"))

cr_read <- function(file,select=NULL) {
  # Explicit types also handle small batches whose entire column is missing.
  ids <- c(cr_key,"cs","top_snp","additive_top_snp","slider_top_snp","additive_cs","slider_cs")
  nums <- c("H3","H4","additive_H4","slider_H4","delta_H4","top_pp","runner_up_pp",
            "slider_top_pp","additive_top_pp","slider_top_pp_under_additive",
            "additive_top_pp_under_slider","gwas_bf_mass","eqtl_bf_mass","alpha_mass")
  fields <- if(is.null(select)) names(fread(file,nrows=0)) else select
  types <- c(setNames(rep("character",length(ids)),ids),setNames(rep("numeric",length(nums)),nums))
  fread(file,select=select,na.strings="NA",colClasses=types[intersect(names(types),fields)])
}

cr_chunk <- function(idx,cfg,delta) {
  root <- idx$path[1]
  panel_name <- idx$panel[1]
  stopifnot(uniqueN(idx$panel)==1L)
  message("Reading ",panel_name," / ",basename(root),"   ",nrow(idx)," traits")
  path <- function(...) file.path(root,...)
  files <- path(c("settings.csv","run_summary.csv","gwas.csv"))
  config <- fread(files[1])
  stopifnot(nrow(config)==1L,identical(unname(as.numeric(config[,names(cfg),with=FALSE])),unname(unlist(cfg))))
  totals <- fread(files[2])
  gw <- cr_read(files[3],c("trait","gene"))
  stopifnot(setequal(totals$scope,cr_scopes),nrow(totals)==2L,!anyDuplicated(gw,by=c("trait","gene")))
  if (!any(idx$trait %chin% gw$trait)) stop("No listed trait in ",files[3])
  original <- NULL
  if (totals[scope=="all_reported",signals]>0) {
    fname <- path("all_reported","signals.csv")
    files <- c(files,fname)
    original <- cr_read(fname,c(cr_cs,"degree"))
    stopifnot(nrow(original)==totals[scope=="all_reported",signals])
  }
  holder <- list()
  for(sc in cr_scopes) {
    expected <- totals[scope==sc]
    f <- path(sc,"fit_counts.csv")
    files <- c(files,f)
    methods <- unique(fread(f,select="method")$method)
    stopifnot("npmle" %in% methods,all(methods %chin% c("npmle","unimodal")))
    plan <- CJ(trait=idx$trait,method=methods)
    plan[,':='(panel=panel_name,scope=sc,run=basename(root),gwas_genes=0L,cs_gwas_rows=0L,comparable_rows=0L)]
    plan[gw[,.(n=.N),by=trait],on="trait",gwas_genes:=i.n]
    holder[[sc]] <- list(inventory=plan)
    if(expected$coloc_pairs==0L) next
    f <- path(sc,"coloc_pairs.csv")
    files <- c(files,f)
    p <- cr_read(f)
    stopifnot(nrow(p)==expected$coloc_pairs,sum(p$status=="ok")==expected$coloc_assessed,
              all(is.finite(p$H4)==(p$status=="ok")),all(p$method %chin% methods),
              all(p$trait %chin% gw$trait),!anyDuplicated(p,by=c(cr_key,"model","cs")))
    p <- p[trait %chin% idx$trait]
    if(!nrow(p)) next
    p[,':='(scope=sc,panel=panel_name)]
    if(sc==cr_hp) stopifnot(all(p$purity>.5))
    plan[p[,.(n=.N,k=sum(class!="unpaired")),by=.(trait,method)],on=.(trait,method),
         ':='(cs_gwas_rows=i.n,comparable_rows=i.k)]
    p <- cr_classify(p,original,delta)
    part <- c(list(inventory=plan),cr_components(p,cfg$h4_threshold))
    f <- path(sc,"coloc_changes.csv")
    if(any(p$class=="shared")) {
      files <- c(files,f)
      raw <- cr_read(f)
      stopifnot(sum(raw$comparison=="matched" & raw$supported_switch,na.rm=TRUE)==
                  expected$supported_matched_switches)
      d <- cr_matched(p,raw[trait %chin% idx$trait & comparison=="matched"],cfg$h4_threshold)
      d[,':='(scope=sc,panel=panel_name)]
      part$paired_coverage <- d[,.(n=.N,blocks=uniqueN(locus),median_common=as.numeric(median(n_common)),
                                additive_missing_lead=sum(additive_lead_in_common==FALSE,na.rm=TRUE),
                                slider_missing_lead=sum(slider_lead_in_common==FALSE,na.rm=TRUE)),
                                by=c(cr_group,"additive_status","slider_status")]
      part$blocks <- cr_blocks(d,cfg)
      part$events <- d[status=="ok" & (transition!="neither" | switched==TRUE)]
    }
    holder[[sc]] <- part
  }
  holder$files <- list(sources=data.table(panel=panel_name,run=basename(root),
       file=substring(files,nchar(root)+2L),md5=unname(tools::md5sum(files))))
  cr_stack(holder)
}

cr_stack <- function(x) {
  names_all <- unique(unlist(lapply(x,names),use.names=FALSE))
  setNames(lapply(names_all,function(name) rbindlist(lapply(x,"[[",name),use.names=TRUE)),names_all)
}

cr_primary <- function(d,cfg) {
  if(!NROW(d)) return(data.table(panel=character(),trait=character(),gene=character(),tissue=character(),
                                 additive_top_snp=character(),slider_top_snp=character()))
  z <- d[method=="npmle" & scope==cr_hp & supported_switch==TRUE]
  for (prior in c(5e-6,1e-6))
    set(z,j=if(prior==5e-6) "supported_at_5e_minus_6" else "supported_at_1e_minus_6",
        value=cr_rescale(z$min_H4,prior/cfg$p12)>=cfg$h4_threshold)
  cols <- c("panel","trait","gene","tissue","signal","additive_top_snp","slider_top_snp")
  z[,also_unimodal:=NA]
  # An empty sensitivity run and an untested comparison are both unknown.
  same <- d[method=="unimodal" & scope==cr_hp & supported_switch==TRUE]
  z[same,on=cols,also_unimodal:=TRUE]
  if(nrow(z)) {
    z[,tissues_with_switch:=uniqueN(tissue),by=setdiff(cols,"tissue")]
    setorder(z,-min_H4,-slider_candidate_gain,panel,trait,gene,tissue)
  }
  setcolorder(z,c(cols,"additive_H4","slider_H4","delta_H4","additive_top_pp","additive_top_pp_under_slider",
                  "slider_top_pp_under_additive","slider_top_pp","slider_candidate_gain",
                  "additive_margin","slider_margin","lead_group"))
  z
}

cr_pdf <- function(y,z,dest) {
  # Lightweight summary included with the tabular report. No display server needed.
  pdf(file.path(dest,"coloc_report.pdf"),width=12,height=8,useDingbats=FALSE)
  on.exit(dev.off())
  ink <- "#123149"
  teal <- "#087F77"
  pale <- "#E9F3F4"
  muted <- "#506579"
  title <- function(label,subtitle) {
    par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans")
    plot.new()
    plot.window(c(0,1200),c(800,0))
    rect(0,0,1200,7,col=teal,border=NA)
    text(43,41,"GTEx     /     SuSiE Slider NPMLE versus SuSiE 1.0",adj=0,col=teal,font=2,cex=.99)
    text(43,89,label,adj=0,col=ink,font=2,cex=1.6)
    text(43,130,subtitle,adj=0,col=muted,cex=.95)
  }
  header <- function(x,labels) {
    rect(42,161,1158,199,col=pale,border=NA)
    text(52,180,labels[1],adj=0,col=ink,font=2,cex=.92)
    text(x[-1],180,labels[-1],col=ink,font=2,cex=.92)
  }
  val <- function(x) format(x,big.mark=",",scientific=FALSE,trim=TRUE)
  short <- function(x,n) ifelse(nchar(x)>n,paste0(substr(x,1,n-2),".."),x)
  base <- y[scope==cr_hp & method=="npmle" & lead_group=="all" & fitted_prior==TRUE]
  for(name in unique(base$panel)) {
    all <- base[panel==name & trait=="__panel__"]
    data <- base[panel==name & trait!="__panel__"][order(-unique_tops,-assessed,trait)]
    rows <- split(seq_len(nrow(data)),ceiling(seq_len(nrow(data))/13))
    for (ii in rows) {
      page <- data[ii]
      title(paste("Shared SNP rankings in",short(name,42)),sprintf(
        "Purity > 0.5. Both H4 >= %.2f. %s switches among %s unique rankings across %s TSS blocks.",
        all$h4_cutoff,val(all$switches),val(all$unique_tops),val(all$unique_top_blocks)))
      x <- c(52,355,500,680,800,912,1020,1110)
      header(x,c("Trait","Attempts","Assessed","Both","Unique","Switches","Gain","Loss"))
      for(i in seq_len(nrow(page))) {
        a <- page[i]
        yy <- 221+38*(i-1)
        if(i%%2==0) rect(42,yy-19,1158,yy+19,col="#F4F7F8",border=NA)
        text(52,yy,short(a$trait,22),adj=0,col=ink,font=2,cex=.93)
        text(x[-c(1,3)],yy,val(c(a$attempted,a$both,a$unique_tops,a$switches,a$gain,a$loss)),col=ink,cex=.93)
        rect(428,yy-10,571,yy+10,col="#DFEAEC",border=NA)
        if(a$attempted) rect(428,yy-10,428+143*a$assessed/a$attempted,yy+10,
                             col="#94D2C8",border=NA)
        text(x[3],yy,val(a$assessed),col=ink,cex=.88)
      }
      text(43,736,"Bars show the assessed fraction of matched signal pairs. Unique excludes tied rankings among pairs supported by both models.",
           col=muted,adj=0,cex=.89)
      text(43,767,"Gains and losses count H4 threshold crossings among assessed pairs. The same locus can contribute to several rows.",
           col=muted,adj=0,cex=.89)
    }
    switches <- z[panel==name]
    if(!nrow(switches)) next
    title("Where the most likely shared SNP changes",paste(
      short(name,40)," /  Up to eight switches ranked by the lower H4 of the two fits. Values condition on H4."))
    header(c(52,382,706,860,1037),c("Gene, tissue and trait","Top SNP by model","SuSiE 1.0","Slider","Change"))
    for(i in seq_len(min(8L,nrow(switches)))) {
      a <- switches[i]
      yy <- 233+(i-1)*65
      if(i%%2==0) rect(42,yy-32,1158,yy+32,col="#F4F7F8",border=NA)
      text(52,yy-17,short(a$gene,23),col=ink,font=2,adj=0,cex=.89)
      text(52,yy,short(a$tissue,23),col=muted,adj=0,cex=.82)
      text(52,yy+17,short(a$trait,24),col=teal,adj=0,cex=.82)
      for(j in 1:2) {
        y0 <- yy+c(-11,12)[j]
        old <- c(a$additive_top_pp,a$slider_top_pp_under_additive)[j]
        new <- c(a$additive_top_pp_under_slider,a$slider_top_pp)[j]
        col <- if(j==1) ink else teal
        text(278,y0,c(a$additive_top_snp,a$slider_top_snp)[j],col=col,adj=0,cex=.86)
        text(c(706,860),y0,sprintf("%.3f",c(old,new)),col=col,cex=.88)
        text(1037,y0,sprintf("%+.3f",new-old),col=col,font=2,cex=.88)
      }
    }
    text(43,753,"First line shows the SuSiE 1.0 winner, second the Slider winner. See primary_switches.csv for traits, margins and evidence.",
         col=muted,adj=0,cex=.9)
  }
}

cr_main <- function(args) {
  if(length(args)!=2L || file.exists(args[2])) stop("Usage: report.R LIST.tsv UNUSED_OUTPUT")
  idx <- fread(args[1],sep="\t",colClasses="character",na.strings="NA")
  stopifnot(nrow(idx)>0,all(c("panel","trait","path") %in% names(idx)))
  idx <- idx[,.(panel,trait,path)]
  stopifnot(!anyNA(idx),all(nzchar(idx$panel)),all(nzchar(idx$trait)),all(nzchar(idx$path)),
            !anyDuplicated(idx,by=c("panel","trait")),all(idx$trait!="__panel__"))
  idx[,path:=normalizePath(path,mustWork=TRUE,winslash="/")]
  fields <- c("p1","p2","p12","h4_threshold","min_snps","min_mass")
  cfg <- as.list(fread(file.path(idx$path[1],"settings.csv"),select=fields))
  stopifnot(all(is.finite(unlist(cfg))),all(unlist(cfg)>0),cfg$h4_threshold<=1,
            max(cr_priors(cfg$p12))<=min(cfg$p1,cfg$p2))
  methods <- unique(unlist(lapply(unique(idx$path),function(path)
    fread(file.path(path,cr_hp,"fit_counts.csv"),select="method")$method)))
  stopifnot("npmle" %in% methods,all(methods %chin% c("npmle","unimodal")))
  delta_files <- file.path("slider_fit_npmle_unimod/summaries",methods,"delta_summary.rds")
  delta_files <- delta_files[file.exists(delta_files)]
  delta <- cr_delta(delta_files)
  tabs <- cr_stack(lapply(split(idx,idx$path),cr_chunk,cfg=cfg,delta=delta))
  tabs$matched <- cr_pool(tabs$blocks,tabs$inventory,cfg)
  tabs$blocks <- NULL
  tabs$primary_switches <- cr_primary(tabs$events,cfg)
  tabs$settings <- as.data.table(cfg)
  stopifnot(!anyNA(tabs$sources$md5))
  for(nm in c("inventory","coverage","components","screen","supported","paired_coverage","events"))
    if(NROW(tabs[[nm]])) setcolorder(tabs[[nm]],cr_group)
  dest <- args[2]
  stopifnot(dir.create(dest,recursive=TRUE))
  for(nm in names(tabs))
    if(ncol(tabs[[nm]])) fwrite(tabs[[nm]],file.path(dest,paste0(nm,".csv")),na="NA")
  cr_pdf(tabs$matched,tabs$primary_switches,dest)
  code <- file.path(cr_home,c("report.R","tables.R","README.md"))
  stopifnot(file.copy(code[3],dest))
  inputs <- c(code,delta_files)
  writeLines(c("SuSiE Slider versus SuSiE 1.0, no convergence exclusions",
    paste("Created UTC",format(Sys.time(),tz="UTC")),
    paste("Manifest MD5",unname(tools::md5sum(args[1]))),
    paste("Delta summaries",if(length(delta_files)) paste(delta_files,collapse=" ") else "unavailable"),
    paste(tools::md5sum(inputs),inputs),capture.output(sessionInfo())),file.path(dest,"provenance.txt"))
  print(tabs$matched[trait=="__panel__"&scope==cr_hp&method=="npmle"&lead_group=="all",
                     .(panel,p12,attempted,assessed,both,unique_tops,switches,unique_top_blocks)])
  writeLines("Complete",file.path(dest,"COMPLETE.txt"))
}

if(sys.nframe()==0L) cr_main(commandArgs(TRUE))
