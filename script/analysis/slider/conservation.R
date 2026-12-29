#!/usr/bin/env Rscript
# From susie_mix: Rscript --vanilla script/analysis/slider/conservation.R OUTPUT local|full
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
source("script/analysis/slider/delta_groups.R")
pc_track <- "phastcons_100way_element"
pc_root <- "slider_fit_npmle_unimod/summaries"
pc_run <- file.path(pc_root,"followup/enrichment/8f79c76c10da0bff72ac3bb867abdb24")
pc_data <- file.path(pc_run,"purity_gt_0.5/enrichment_signals.csv")
pc_hot <- "chr2_48"

# Within a CS, the conditional posterior for the dominant sign of an observed
# member is known. Leave all unobserved SNP mass free to go to either sign.
pc_bounds <- function(x,m) {
  stopifnot(all(m$status %chin% c("ok","forced_delta_zero","zero_mass")),
            all(m$alpha>=0),!anyDuplicated(m,by=c("gene","tissue","snp")))
  v <- m[x,on=de_key,nomatch=0,allow.cartesian=TRUE]
  v[status!="ok",':='(lfsr=1,direction="tied")]
  stopifnot(all(v$direction %chin% c("negative","positive","tied")),
            all(is.finite(v$lfsr)),all(v$lfsr>=0 & v$lfsr<=1+1e-10))
  v[,':='(best=1-lfsr,other=pmin(lfsr,1-lfsr))]
  b <- v[,.(mass=sum(alpha),
            neg_lo=sum(alpha*best*(direction!="positive")),
            pos_lo=sum(alpha*best*(direction!="negative")),
            neg_cost=sum(alpha*(1-ifelse(direction=="positive",other,best))),
            pos_cost=sum(alpha*(1-ifelse(direction=="negative",other,best)))),by=de_key]
  idx <- x[b,on=de_key,which=TRUE]
  stopifnot(!anyNA(idx),all(b$mass<=x$coverage[idx]+1e-7))
  x[,':='(neg_lo=0,pos_lo=0,neg_cost=0,pos_cost=0)]
  for (nm in c("neg_lo","pos_lo","neg_cost","pos_cost"))
    set(x,i=idx,j=nm,value=b[[nm]]/x$coverage[idx])
  x[,':='(lower=pmin(neg_cost,pos_cost),upper=1-pmax(neg_lo,pos_lo))]
  stopifnot(all(x$lower<=x$upper+1e-7),
            all(x[is.finite(cs_lfsr),cs_lfsr>=lower-1e-7 & cs_lfsr<=upper+1e-7]))
  x
}

pc_load <- function(d,prior,mode) {
  base <- file.path(pc_root,prior)
  vs <- file.path(base,"vs_susie1.0")
  x <- copy(d[method==prior & model=="slider" & class!="unpaired"])
  stopifnot(nrow(x)==if (prior=="npmle") 25875L else 25865L,
            !anyDuplicated(x,by=de_key),all(x$purity>.5),
            all(abs(x$full_A-x$background-x$excess)<1e-9))
  add <- d[method==prior & model=="additive" & class=="shared",
           .(gene,tissue,pair,base_A=full_A)]
  x[add,on=.(gene,tissue,pair),base_A:=i.base_A]
  stopifnot(all(is.finite(x$base_A)==(x$class=="shared")))
  if (mode=="full") {
    path <- file.path(base,"delta_summary.rds")
    if (!file.exists(path)) stop("Missing RCC signed CS summary: ",path)
    obj <- readRDS(path)
    stopifnot(isTRUE(obj$metadata$progress$complete),!NROW(obj$errors))
    a <- as.data.table(obj$results)
    files <- path
  } else {
    files <- file.path(vs,c("plot/slider_case_credible_sets.csv","agreement_cs.csv",
                          "plot/multi_tissue_slider/high_purity_members.csv",
                          "plot/slider_selection_audit.csv","plot/multi_tissue_slider/extraction_errors.csv"))
    audit <- fread(files[4])
    stopifnot(!nrow(fread(files[5])),audit$n_selected_cs_without_delta==0,
              audit$n_delta_errors==0L)
    a <- fread(files[1])
    stopifnot(sum(a$cs_lfsr<.05)==audit$n_cs_lfsr05)
  }
  stopifnot(!anyDuplicated(a,by=de_key),all(is.finite(a$cs_lfsr)),
            all(abs(a$cs_lfsr-1+pmax(a$cs_p_recessive_like,a$cs_p_dominant_like))<1e-8))
  x[a,on=de_key,':='(cs_lfsr=i.cs_lfsr,pneg=i.cs_p_recessive_like,ppos=i.cs_p_dominant_like,
                     match_n=i.n_snps,original_purity=i.purity)]
  stopifnot(x[is.finite(cs_lfsr),all(n_snps==match_n & abs(purity-original_purity)<1e-6)],
            sum(x$cs_lfsr<.05,na.rm=TRUE)==if (prior=="npmle") 1307L else 1148L)
  if (mode=="local") {
    sizes <- fread(files[2],select=c(de_key,"model","coverage"))[model=="slider"]
    x[sizes,on=de_key,coverage:=i.coverage]
    stopifnot(all(is.finite(x$coverage)),all(x$coverage>0))
    m <- fread(files[3],select=c(de_key,"snp","alpha","direction","status","lfsr"))
    x <- pc_bounds(x,m)
    stopifnot(all(is.finite(x[n_slider>n_additive,cs_lfsr])))
  } else stopifnot(!anyNA(x$cs_lfsr))
  list(x=x,files=files)
}
pc_classify <- function(x,cut) {
  d <- copy(x)
  d[,group:=fcase(cs_lfsr<cut & pneg>ppos,"negative",cs_lfsr<cut & ppos>pneg,"positive",
                   is.finite(cs_lfsr) | cut==.05,"other",default="unknown")]
  if (cut==.10 && "upper" %in% names(d)) {
    d[group=="unknown" & upper < cut-1e-7,
       group:=ifelse(neg_lo>pos_lo,"negative","positive")]
    d[group=="unknown" & lower > cut+1e-7,group:="other"]
  }
  d
}
pc_est <- function(z,prior,subset,cut,coverage,mode,unit="cs",metric="excess") {
  tab <- de_summary(z,prior,subset,unit,metric)
  # Order the comparison to answer whether the negative direction is more conserved.
  j <- which(tab$group=="positive" & tab$comparator=="negative")
  if(length(j)) {
    tab[j,':='(group="negative",comparator="positive",estimate_pp=-estimate_pp,
              low_pp=-high_pp,high_pp=-low_pp,units=reference_units,reference_units=units,
              blocks=reference_blocks,reference_blocks=blocks,
              genes=if(unit=="unique_snp") NA_integer_ else uniqueN(z[group=="negative",gene]))]
  }
  tab[,':='(lfsr_cutoff=cut,coverage=coverage,input=mode)]
  tab
}

pc_calc <- function(raw,prior,cut,mode) {
  d <- pc_classify(raw,cut)
  n_missing <- sum(d$group=="unknown")
  coverage <- if(n_missing>0) "partial" else "complete"
  if(mode=="local" && cut==.1) stopifnot(n_missing==if(prior=="npmle") 6011L else 6041L)
  audit <- d[,.(n=.N,exact=sum(is.finite(cs_lfsr)),blocks=uniqueN(locus)),by=group]
  audit[,':='(method=prior,lfsr_cutoff=cut,coverage=coverage,total=nrow(d),unresolved=n_missing)]
  a <- d[group!="unknown"]
  a[,':='(value=full_A,baseline=background)]
  z <- list(all_resolved=a,without_chr2_48=a[locus!=pc_hot],
            one_per_lead=a[,.(value=mean(value),baseline=mean(baseline),
                             gene=NA_character_),by=.(group,annotation,lead_snp)][,
                locus:=paste(sub("_.*","",lead_snp),
                  (as.numeric(sub("^chr[^_]+_([0-9]+)_.*$","\\1",lead_snp))-1)%/%1e6,sep="_")],
            one_per_block=a[,.(value=mean(value),baseline=mean(baseline),gene=NA_character_),
                             by=.(group,annotation,locus)],
            matched_vs_susie=copy(a[class=="shared"])[,baseline:=base_A],
            more_slider_sets=a[n_slider>n_additive])
  estimates <- rbindlist(lapply(names(z),function(k)
    pc_est(z[[k]],prior,k,cut,if(k=="more_slider_sets") "complete" else coverage,mode)))
  estimates[population=="one_per_lead",':='(analysis_unit="lead_snp",genes=NA_integer_)]
  estimates[population=="one_per_block",':='(analysis_unit="block",genes=NA_integer_)]
  estimates[population=="matched_vs_susie",measure:="slider_minus_susie"]
  locus <- a[group!="other",.(n=.N,tissues=uniqueN(tissue),genes=paste(sort(unique(gene)),collapse="|"),
                    lead=if(uniqueN(lead_snp)==1L) lead_snp[1] else "multiple",score=sum(excess)),
             by=.(group,locus)]
  locus[,':='(contribution_pp=100*score/sum(n),leave_out_mean_pp=100*(sum(score)-score)/(sum(n)-n)),
        by=group]
  locus[,':='(method=prior,lfsr_cutoff=cut,coverage=coverage)]
  setorder(locus,group,-contribution_pp)
  list(estimates=estimates,audit=audit,locus=locus)
}

pc_main <- function(args) {
  if(!length(args)%in%2:3 || !args[2]%in%c("full","local") || file.exists(args[1]) ||
     (length(args)==3L && args[3]!="members"))
    stop("Use a fresh destination followed by full or local and optionally members")
  dest <- args[1]
  mode <- args[2]
  z <- fread(pc_data)[annotation==pc_track]
  files <- c("script/analysis/slider/conservation.R","script/analysis/slider/delta_groups.R",pc_data)
  results <- list()
  members <- list()
  if (length(args)==3L) {
    scripts <- c("script/analysis/slider/conservation_members.R","script/generate_summary/susie_mix/mix_tracks.R",
                 "script/enrichment/mix18/slider_reader.R")
    for (f in scripts) source(f)
    bed <- mix18_bed_spec()
    stopifnot(identical(dirname(bed$sources[2]),pc_run))
    reader <- mix18_bed_reader(bed)
    files <- c(files,scripts,bed$sources)
  }
  for(prior in c("npmle","unimodal")) {
    message("Loading ",prior)
    obj <- pc_load(z,prior,mode)
    files <- c(files,obj$files)
    for(cut in c(.05,.10))
      results[[length(results)+1L]] <- pc_calc(obj$x,prior,cut,mode)
    if (length(args)==3L) {
      snps <- pc_members(z,prior,reader)
      members[[prior]] <- snps$table
      files <- c(files,snps$files)
    }
  }
  stopifnot(dir.create(dest,recursive=TRUE))
  for (tbl in names(results[[1]])) {
    out <- rbindlist(lapply(results,'[[',tbl))
    fwrite(out,file.path(dest,paste0(tbl,".csv")),na="NA")
    if(tbl=="estimates") print(out[method=="npmle" & comparator=="positive",
        .(lfsr_cutoff,coverage,population,units,reference_units,
          diff=round(estimate_pp,3),lo=round(low_pp,3),hi=round(high_pp,3))])
  }
  if (length(members)) fwrite(rbindlist(members),file.path(dest,"members.csv"),na="NA")
  files <- unique(files)
  writeLines(c("phastCons 100-way conserved elements. Differences in percentage points.",
    paste("Run",basename(pc_run),"mode",mode,"UTC",format(Sys.time(),tz="UTC")),
    "Strict purity > 0.5. All convergence statuses retained.",
    "Negative minus positive. 1000 joint percentile bootstrap draws of 1 Mb blocks, seed 1729.",
    "Partial rows condition on resolvable signs. Unresolved CSs are excluded, never imputed.",
    paste(tools::md5sum(files),files),capture.output(sessionInfo())),
    file.path(dest,"provenance.txt"))
}
if(sys.nframe()==0L) pc_main(commandArgs(TRUE))
