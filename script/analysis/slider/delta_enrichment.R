#!/usr/bin/env Rscript
# From susie_mix: Rscript --vanilla script/analysis/slider/delta_enrichment.R UNUSED_DIRECTORY
suppressPackageStartupMessages(library(data.table))
setDTthreads(3L)
code <- c("script/analysis/slider/delta_groups.R",
          "script/analysis_slider_npmle_unimod/followup_fits.R",
          "script/generate_summary/susie_mix/mix_tracks.R",
          "script/enrichment/mix18/slider_reader.R","script/enrichment/mix18/mpra.R")
for (src in code) source(src)
root <- "slider_fit_npmle_unimod/summaries"
pointer <- file.path(root,"followup/enrichment/latest_verified.txt")
run <- readLines(pointer,warn=FALSE)
stopifnot(identical(run,file.path(root,"followup/enrichment/8f79c76c10da0bff72ac3bb867abdb24")))
bed <- mix18_bed_spec(pointer)
mpra <- e18_mpra_spec(run)
annotate <- mix18_bed_reader(bed)
assay <- e18_mpra_reader(mpra)
hp <- file.path(run,"purity_gt_0.5")
allcs <- file.path(run,"all_reported")
flagfile <- "enrichment/comparison/mix18/segdup_local/cs_flags.csv"
signals <- file.path(hp,"enrichment_signals.csv")
unfiltered <- file.path(allcs,"enrichment_signals.csv")
sources <- c(code,"script/analysis/slider/delta_enrichment.R",bed$sources,mpra$sources,
             flagfile,signals,unfiltered,file.path(allcs,"mpra_hit_rates.csv"),
             file.path(hp,"enrichment_contrasts.csv"))
de_sources <- function(prior) {
  base <- file.path(root,prior,"vs_susie1.0","plot")
  file.path(base,c("slider_cs_lfsr_lt_0.05/selected_cs.csv","slider_selection_audit.csv",
                   "multi_tissue_slider/high_purity_members.csv","multi_tissue_slider/extraction_errors.csv"))
}

de_multi <- function(scored,members,prior,scope,pip_min=0) {
  if (scope=="comparable") members <- members[comparable==TRUE]
  if (scope=="lead_only") members <- members[lead==TRUE]
  z <- de_recur(members,pip_min)
  ordered <- unique(z$snp)
  ref <- data.table(snp=ordered,variant=e18_slider_names(ordered))
  z[ref,on="snp",variant:=i.variant]
  u <- de_unique(z)
  snps <- unique(z$variant)
  ann <- annotate(snps)
  stopifnot(!anyNA(ann),identical(rownames(ann),snps))
  annotated <- melt(data.table(variant=snps,ann),id.vars="variant",
                    variable.name="annotation",variable.factor=FALSE,value.name="value")
  # Average the local SNP prevalences over all eligible tissues for the gene-SNP.
  # The same genomic position is scored only once per gene, even with many tissues.
  bk <- unique(scored[,.(gene,tissue,annotation,background)])
  stopifnot(!anyDuplicated(bk,by=c("gene","tissue","annotation")))
  bwide <- dcast(bk,gene+tissue~annotation,value.var="background")
  m <- members[status=="ok" & is.finite(lfsr) & is.finite(pip) & pip>=pip_min,
               .(gene,tissue,snp,lfsr,direction)]
  m <- m[z,on=.(gene,snp),nomatch=0]
  bg <- bwide[m,on=.(gene,tissue)][,lapply(.SD,mean),by=.(gene,snp),.SDcols=de_tracks]
  bg <- melt(bg,id.vars=c("gene","snp"),variable.name="annotation",variable.factor=FALSE,value.name="baseline")
  paired <- merge(merge(z,bg,by=c("gene","snp")),annotated,by=c("variant","annotation"))
  stopifnot(nrow(paired)==nrow(z)*3L,all(paired$baseline>=0 & paired$baseline<=1))
  g <- paired[,.(value=mean(value),baseline=mean(baseline)),by=.(gene,locus,group,annotation)]
  single <- merge(u,annotated,by="variant",allow.cartesian=TRUE)
  single[,':='(gene=NA_character_,baseline=0)]
  out <- rbindlist(list(
    de_summary(paired,prior,scope,"gene_snp","excess"),
    de_summary(g,prior,scope,"gene","mean_gene_excess"),
    de_summary(single,prior,scope,"unique_snp","prevalence")))
  # A gene with many correlated members can dominate the member-weighted mean.
  composition <- z[,.(members=.N,eligible=as.numeric(median(eligible)),with_two_lead_calls=sum(lead_calls>=2),
                       with_two_pip05_calls=sum(qual_pip>=2)),by=.(gene,locus,group)]
  composition <- composition[group!="other"][order(-members)]
  composition[,':='(method=prior,population=scope)]
  # MPRA: require a qualifying membership in the relevant tissue. Count each
  # assayed biological SNP once per cell line, resolving cross-gene sign conflicts.
  tested <- rbindlist(lapply(c("Blood","Liver"),function(t) {
    mt <- m[tissue==t & lfsr<.05 & group!="other"]
    if (!nrow(mt)) return(NULL)
    vv <- de_unique(mt)
    measured <- assay(vv$variant,t)
    rbindlist(lapply(seq_len(ncol(measured)),function(i) {
      x <- data.table(group=vv$group,hit=measured[,i])
      x[,.(variants=.N,assayed=sum(is.finite(hit)),hits=sum(hit,na.rm=TRUE)),
        by=group][,':='(annotation=colnames(measured)[i],tissue=t,method=prior,population=scope)]
    }))
  }))
  list(estimates=out,genes=composition,assay=tested)
}

de_prior <- function(prior,hp_data,original,flags) {
  files <- de_sources(prior)
  stopifnot(nrow(fread(files[4]))==0)
  calls <- fread(files[1])
  audit <- fread(files[2])
  z <- hp_data[method==prior]
  pooled <- z[annotation %chin% de_tracks]
  sets <- pooled[model=="slider" & annotation==de_tracks[1],
                 .(gene,tissue,cs,component,locus,lead_snp,n_snps,purity,class,additional,pair)]
  stopifnot(all(sets$purity>.5),all(calls$method==prior),all(audit$method==prior))
  sets <- de_calls(sets,calls,audit)
  sets[,comparable:=class!="unpaired"]
  f <- flags[method==prior]
  stopifnot(!anyDuplicated(f,by=c("gene","tissue","cs")))
  sets[f,on=.(gene,tissue,cs),any_segdup:=i.any_segdup]
  stopifnot(!anyNA(sets[comparable==TRUE,any_segdup]),
            sets[comparable==TRUE,.N]==audit$n_high_purity_slider,
            sets[comparable==TRUE & group!="other",.N]==if(prior=="npmle") 1307L else 1148L)
  old <- original[method==prior & model=="slider" & annotation==de_tracks[1]]
  stopifnot(!anyDuplicated(old,by=de_key))
  sets[old,on=de_key,':='(original_class=i.class,original_degree=i.degree)]
  stopifnot(!anyNA(sets$original_class))
  # The paper distinguishes "new" from extra sets that overlap low-purity additive sets.
  sets[,paper_class:=fcase(class=="shared","shared",class=="new" & original_degree==0,"new",
                           additional,"additional",comparable,"other_unmatched",default="unpaired")]
  sc <- sets[,c(de_key,"group","paper_class","comparable","any_segdup"),with=FALSE]
  d <- merge(pooled[model=="slider"],sc,by=de_key)
  stopifnot(nrow(d)==3L*nrow(sets),all(abs(d$full_A-d$background-d$excess)<1e-9))
  d[,':='(value=full_A,baseline=background)]
  q <- d[comparable==TRUE]
  additive <- pooled[model=="additive" & class=="shared",.(gene,tissue,pair,annotation,additive=full_A)]
  matched <- merge(q[class=="shared"],additive,by=c("gene","tissue","pair","annotation"))
  stopifnot(nrow(matched)==nrow(q[class=="shared"]))
  matched[,baseline:=additive]
  # Restrict the descriptive comparison with discarded additive sets to
  # one-to-one assignments already present before applying the purity filter.
  oo <- original[method==prior & class=="shared" & annotation %chin% de_tracks]
  chosen <- sets[class=="new" & original_class=="shared",..de_key]
  prev <- merge(merge(oo[model=="slider"],chosen,by=de_key),
                oo[model=="additive",.(gene,tissue,pair,annotation,add_size=n_snps,add_purity=purity,add_A=full_A)],
                by=c("gene","tissue","pair","annotation"))
  stopifnot(all(prev$add_purity<=.5),nrow(prev)==3*nrow(chosen))
  prev[,':='(value=full_A,baseline=add_A,group="overlap")]
  sizes <- prev[annotation==de_tracks[1],.(method=prior,one_to_one=.N,additive_median=median(add_size),
                                         slider_median=median(n_snps),smaller=sum(n_snps<add_size))]
  matched_group <- copy(q)
  matched_group[,group:=paper_class]
  est <- list(de_summary(q,prior,"comparable","cs","excess"),
              de_summary(d,prior,"full","cs","excess"),
              de_summary(q[any_segdup==FALSE],prior,"no_duplicated_member","cs","excess"),
              de_summary(q[!tissue %chin% de_sex],prior,"other_23_tissues","cs","excess"),
              de_summary(matched,prior,"matched","cs","slider_minus_susie"),
              de_summary(matched_group,prior,"paper_classes","cs","excess"),
              de_summary(prev,prior,"previous_overlap","cs","slider_minus_susie"))
  # An MPRA score is conditional on measured variants and the original 80% mass rule.
  obs <- merge(z[model=="slider" & startsWith(annotation,"mpra_")],sc,by=de_key)
  assays <- obs[comparable==TRUE,.(n_cs=.N,scoreable=sum(is.finite(score)),n_blocks=uniqueN(locus[is.finite(score)]),
    conditional_excess_pp=if(any(is.finite(score))) 100*mean(excess[is.finite(score)]) else NA_real_),
    by=.(method,annotation,group)]
  counts <- sets[,.(cs=.N,genes=uniqueN(gene),loci=uniqueN(locus),median_size=as.numeric(median(n_snps))),
                 by=.(paper_class,group)][,method:=prior]
  members <- fread(files[3])
  stopifnot(all(members$method==prior),all(members$purity>.5))
  members[sets,on=de_key,':='(locus=i.locus,comparable=i.comparable)]
  stopifnot(!anyNA(members$locus),!anyNA(members$comparable))
  multi <- lapply(c("full","comparable","pip_ge_05","lead_only"),function(s) {
    message(prior,"   ",s)
    de_multi(d,members,prior,s,if(s=="pip_ge_05") .5 else 0)
  })
  join <- function(name) rbindlist(lapply(multi,'[[',name),fill=TRUE)
  list(cs_estimates=rbindlist(est),cs_counts=counts, low_purity_pairs=sizes,
       cs_mpra=assays,member_estimates=join("estimates"),member_genes=join("genes"),member_mpra=join("assay"))
}

de_main <- function(dest) {
  if (length(dest)!=1L || file.exists(dest)) stop("Supply a fresh output directory")
  priors <- c("npmle","unimodal")
  files <- unique(c(sources,unlist(lapply(priors,de_sources))))
  stopifnot(all(file.exists(files)))
  hp_data <- fread(signals)
  raw <- fread(unfiltered,select=c("gene","tissue","cs","component","method","model","class","pair",
                                   "degree","locus","n_snps","purity","annotation","full_A"))
  flags <- fread(flagfile)
  fits <- lapply(priors,de_prior,hp_data=hp_data,original=raw,flags=flags)
  out <- lapply(names(fits[[1]]),function(nm) rbindlist(lapply(fits,'[[',nm),use.names=TRUE))
  names(out) <- names(fits[[1]])
  stopifnot(dir.create(dest,recursive=TRUE))
  for(nm in names(out)) fwrite(out[[nm]],file.path(dest,paste0(nm,".csv")),na="NA")
  writeLines(c(paste("Verified input",basename(run)),paste("Created UTC",format(Sys.time(),tz="UTC")),
               "Strict purity >0.5 and lfsr <0.05. No convergence exclusions.",
               "Pointwise percentile intervals. 1000 draws per population with seed 1729.",
               "MD5 of inputs and scripts", paste(tools::md5sum(files),files),
               capture.output(sessionInfo())),file.path(dest,"provenance.txt"))
  message("Done  ",dest)
}
de_main(commandArgs(trailingOnly=TRUE))
