# Use observed SNP-level signs independently of the CS-level lfsr.
pc_members <- function(d,prior,reader) {
  files <- file.path(pc_root,prior,"vs_susie1.0/plot/multi_tissue_slider",
                     c("high_purity_members.csv","extraction_errors.csv"))
  x <- fread(files[1])
  ref <- d[method==prior & model=="slider"]
  stopifnot(!nrow(fread(files[2])),all(x$method==prior),all(x$purity>.5),
            !anyDuplicated(ref,by=de_key))
  x[ref,on=de_key,':='(locus=i.locus,background=i.background)]
  stopifnot(!anyNA(x$locus),all(is.finite(x$background)))
  # Assign a variant to a sign after establishing recurrence within gene.
  # Mixed signs are retained separately. Count one SNP across all genes.
  eligible <- x[status=="ok" & is.finite(lfsr) & is.finite(pip) & pip>=0]
  ids <- unique(eligible$snp)
  map <- data.table(snp=ids,variant=e18_slider_names(ids))
  vals <- reader(map$variant)
  stopifnot(identical(rownames(vals),map$variant),!anyNA(vals[,pc_track]))
  map[,value:=as.numeric(vals[,pc_track])]
  b <- eligible[,.(baseline=mean(background)),by=.(gene,snp)]
  rows <- lapply(c(.05,.10),function(cut) {
    z <- de_recur(x,cutoff=cut)
    z[b,on=.(gene,snp),baseline:=i.baseline]
    z[map,on="snp",':='(variant=i.variant,value=i.value)]
    z[,annotation:=pc_track]
    one <- function(y,scope) {
      u <- de_unique(y)
      u[map,on="variant",value:=i.value]
      u[,':='(gene=NA_character_,baseline=0,annotation=pc_track)]
      pc_est(u,prior,scope,cut,"complete","members","unique_snp","prevalence")
    }
    # Separate analysis of SNPs with at least one qualifying call as a CS lead.
    leads <- eligible[lead==TRUE,.(positive=sum(lfsr<cut & direction=="positive"),
                                  negative=sum(lfsr<cut & direction=="negative")),by=snp]
    leads[map,on="snp",variant:=i.variant]
    leads[,group:=fcase(positive*negative>0,"mixed",positive>0,"positive",
                       negative>0,"negative",default="other")]
    rbindlist(list(pc_est(z,prior,"recurrent",cut,"complete","members","gene_snp"),
                   one(z,"recurrent"),one(leads,"ever_lead")))
  })
  list(table=rbindlist(rows),files=files)
}
