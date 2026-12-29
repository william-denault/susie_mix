#!/usr/bin/env Rscript
# Run from susie_mix. Requires data.table and digest. Each output ID is immutable.
# Reuse the manuscript's one-to-one pairing AFTER the high-purity filter.
source("script/figure_manuscript/22_lead_distance.R")
prior_names <- c("npmle","unimodal")
files <- lead_sources()
cs_dir <- dirname(files$membership)
scan <- "enrichment/comparison/mix18_segdup/e1997c7d83caa2c6e82a0fcef191cbf6/tables"
scores_file <- file.path(scan,"all/cs_scores.csv")
mask_file <- file.path(scan,"cs_mask.csv")
bed_file <- "output/slider_followup_inputs/ucsc_hg38/wgEncodeRegDnaseClustered.bed"
ref_file <- file.path(cs_dir,"cs_estimates.csv")

# One row per eligible overlap, retaining the extra edges for sensitivity.
get_pairs <- function() {
  analysis <- read_leads(files)
  shared <- analysis$matched[,.(method,gene,tissue,slider_cs=cs,additive_cs,matched=TRUE)]
  all_methods <- function(paths) rbindlist(Map(function(path,m)
    fread(path)[,method:=m],paths,prior_names))
  edges <- all_methods(files$overlaps)[additive_purity>.5 & slider_purity>.5 & n_intersection>0]
  edges[,matched:=NULL] # archived flag predates purity filtering
  pair <- c("method","gene","tissue","slider_cs","additive_cs")
  edges <- merge(edges,shared,by=pair,all.x=TRUE)
  edges[is.na(matched),matched:=FALSE]
  stopifnot(!anyDuplicated(edges,by=pair), sum(edges$matched)==nrow(shared))
  leads <- all_methods(files$leads)[purity_pass==TRUE,
       .(method,gene,tissue,model,cs,lead_snp,dist=tss_absolute_bp)]
  leads[model=="slider",model:=method]
  annot <- fread(scores_file)[annotation=="dnase_cluster_pooled",
           .(gene,tissue,model,cs,lead_A,full_A)]
  mask <- fread(mask_file)[,.(gene,tissue,model,cs,lead,lead_tied,n_dup)]
  k <- c("gene","tissue","model","cs")
  stopifnot(!anyDuplicated(annot,by=k),!anyDuplicated(mask,by=k))
  x <- merge(leads,merge(annot,mask,by=k),by=k,all.x=TRUE)
  stopifnot(nrow(x)==nrow(leads),all(x$lead_snp==x$lead))
  # Recheck the binary lead flags directly at 1-based positions vs half-open BED.
  bed <- fread(bed_file,header=FALSE,col.names=c("chr","start","end"))
  snps <- unique(x[,.(lead)])
  snps[,c("chr","bp"):=tstrsplit(lead,"_",fixed=TRUE,keep=1:2)]
  snps[,bp:=as.integer(bp)]
  snps[,peak:=FALSE]
  snps[bed,on=.(chr,bp>start,bp<=end),peak:=TRUE]
  x[snps,on="lead",peak:=i.peak]
  stopifnot(x[lead_tied==FALSE,all(lead_A==as.integer(peak))])
  for (prefix in c("additive","slider")) {
    y <- x[if (prefix=="additive") model=="additive" else model==method,
           .(method,gene,tissue,cs,lead,lead_tied,n_dup,peak,dist,full_A)]
    setnames(y,4:10,paste0(prefix,"_",names(y)[4:10]))
    edges <- merge(edges,y,by=c("method","gene","tissue",paste0(prefix,"_cs")),all.x=TRUE)
  }
  z <- merge(edges,analysis$slider[,.(gene,tissue,method,slider_cs=cs,locus,cs_lfsr,cs_delta_mean)],
             by=c("method","gene","tissue","slider_cs"),all.x=TRUE)
  stopifnot(nrow(z)==nrow(edges),all(z$same_lead==(z$additive_lead==z$slider_lead)),
            !anyNA(z[,.(locus,cs_lfsr,additive_peak,slider_peak,additive_lead_tied,slider_lead_tied)]))
  z[,':='(untied=!additive_lead_tied & !slider_lead_tied,
           clean=additive_n_dup==0 & slider_n_dup==0,
           closer=slider_dist<additive_dist, farther=slider_dist>additive_dist,
           change=fcase(additive_peak & slider_peak,"both",additive_peak,"lost",
                        slider_peak,"gained",default="neither"))]
  stopifnot(z[matched & untied & !same_lead,all(closer!=farther,na.rm=TRUE)],
            z[matched & untied & !same_lead,.N]==1740L)
  z[]
}

# The same 1-Mb TSS block sandwich calculation as script/enrichment/stratified/cs.R.
ci <- function(v,locus) {
  take <- is.finite(v)
  v <- 100*v[take]
  if (!length(v)) return(rep(NA_real_,3))
  d <- mean(v)
  u <- rowsum(v-d,locus[take],reorder=FALSE)/length(v)
  b <- nrow(u)
  se <- if (b>1) sqrt(sum(u^2)*b/(b-1)) else NA_real_
  c(d,d-1.96*se,d+1.96*se)
}
summarise <- function(x) {
  d <- ci(as.integer(x$slider_peak)-as.integer(x$additive_peak), x$locus)
  t <- ci(as.integer(x$closer), x$locus)
  v <- (x$closer & x$change=="gained")-(x$farther & x$change=="lost")
  v[is.na(x$closer)] <- NA_real_
  joint <- ci(v,x$locus)
  x[,.(pairs=.N,genes=uniqueN(gene),blocks=uniqueN(locus),both=sum(change=="both"),
       neither=sum(change=="neither"),gained=sum(change=="gained"),lost=sum(change=="lost"),
       additive=sum(additive_peak),slider=sum(slider_peak),delta_pp=d[1],lo=d[2],hi=d[3],
       have_tss=sum(!is.na(closer)),closer_n=sum(closer,na.rm=TRUE),closer_pct=t[1],
       closer_lo=t[2],closer_hi=t[3],gain_closer=sum(closer & change=="gained",na.rm=TRUE),
       loss_farther=sum(farther & change=="lost",na.rm=TRUE),
       joint_pp=joint[1],joint_lo=joint[2],joint_hi=joint[3])]
}
results <- function(z) {
  flow <- z[matched==TRUE,.(shared=.N,tied=sum(!untied),same=sum(untied & same_lead),
              changed=sum(untied & !same_lead),recorded_changed=sum(!same_lead)),by=method]
  stopifnot(all(flow$shared==flow$tied+flow$same+flow$changed))
  elig <- z[!same_lead & untied & matched]
  families <- list(primary=elig, no_segdup=elig[clean==TRUE],
    mutual_members=elig[additive_lead_in_slider & slider_lead_in_additive],
    identical_sets=elig[exact_cs==TRUE], all_overlaps=z[untied & !same_lead],
    recorded_including_ties=z[matched & !same_lead])
  vals <- rbindlist(lapply(families,function(v) {
    sub <- list(all=v, lfsr01=v[cs_lfsr<.01],lfsr05=v[cs_lfsr<.05],lfsr10=v[cs_lfsr<.10],
                remainder=v[cs_lfsr>=.05])
    rbindlist(lapply(sub,function(x) x[,summarise(.SD),by=method]),idcol="stratum")
  }),idcol="scope")
  stopifnot(all(vals$gained+vals$lost+vals$both+vals$neither==vals$pairs),
            all(vals$slider-vals$additive==vals$gained-vals$lost),
            all(abs(vals$joint_pp-100*(vals$gain_closer-vals$loss_farther)/vals$have_tss)<1e-8,na.rm=TRUE))
  # Validate the paired endpoint against the existing RCC summary. Retain
  # its separately computed full-component posterior mass endpoint as well.
  ref <- fread(ref_file)[comparison=="slider_vs_matched_additive" & subset=="changed_lead" &
           annotation=="dnase_cluster_pooled" & (group=="all" | (stratification=="lfsr" & group=="low"))]
  ref[,scope:=ifelse(mask=="all","primary","no_segdup")]
  ref[,stratum:=ifelse(group=="all","all",sprintf("lfsr%02d",round(100*cutoff)))]
  ch <- merge(vals,ref[score=="lead"],by=c("method","scope","stratum"))
  stopifnot(nrow(ch)==16L,all(ch$pairs==ch$sets),all(ch$blocks.x==ch$blocks.y),
     max(abs(ch$lo-ch$low95_pp),abs(ch$hi-ch$high95_pp),abs(ch$delta_pp-ch$estimate_pp))<1e-6)
  list(flow=flow,summary=vals,changed=elig,other_overlaps=z[!matched & untied & !same_lead],
       mass=ref[score=="full",.(method,scope,stratum,sets,mean_baseline,mean_slider,estimate_pp,low95_pp,high95_pp)])
}

lead_dnase <- function(id="lead_dnase_65958480_02") {
  stopifnot(grepl("^[a-z0-9_]+$",id))
  dest <- file.path("enrichment/comparison",id)
  if (file.exists(dest)) stop("Choose a fresh output ID.")
  setDTthreads(4)
  res <- results(get_pairs())
  inputs <- c("script/analysis/credible_sets/lead_dnase.R","script/figure_manuscript/22_lead_distance.R",
              unlist(files),scores_file,mask_file,bed_file,ref_file)
  manifest <- data.table(file=inputs,sha256=vapply(inputs,function(p)
        digest::digest(file=p,algo="sha256"),character(1)))
  dir.create(dest,recursive=TRUE)
  fwrite(manifest,file.path(dest,"inputs.csv"))
  for (name in names(res)) fwrite(res[[name]],file.path(dest,paste0(name,".csv")))
  writeLines(capture.output(sessionInfo()),file.path(dest,"session.txt"))
  print(res$flow)
  print(res$summary[scope %chin% c("primary","no_segdup") & stratum %chin% c("all","lfsr05"),
     .(method,scope,stratum,pairs,additive,slider,gained,lost,delta_pp,lo,hi,closer_pct)])
  invisible(res)
}
if(sys.nframe()==0L)do.call(lead_dnase,as.list(commandArgs(TRUE)))
