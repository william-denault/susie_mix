# Associate CSs with matched regions before computing annotation statistics.
# Slider's native reports already exclude sets at or below 0.5.
e18_cs_comparison <- function(run, matched, fresh, out) {
  support <- matched[matched==TRUE,.(gene,tissue,locus)]
  cache <- data.table::fread(file.path(run,"purity_gt_0.5","enrichment_signals.csv"),
    select=c("method","gene","tissue","locus","cs","n_snps","purity","annotation",
             "model","full_A","lead_A","background","n_tested","n_annotated"))
  cache <- cache[annotation %in% e18_tracks & model=="slider"]
  cache <- merge(cache,support,by=c("gene","tissue","locus"))
  stopifnot(all(cache$n_tested==cache$n_annotated),all(cache$purity>.5))
  cache[,model:=method]
  new <- merge(data.table::as.data.table(fresh),support,by=c("gene","tissue"))
  fields <- c("gene","tissue","locus","model","cs","purity","n_snps","annotation",
              "full_A","lead_A","background")
  z <- rbind(new[retained==TRUE,..fields], cache[,..fields])
  e18_cs_pool(z,out)
}

e18_cs_pool <- function(z,out) {
  stopifnot(!anyDuplicated(z[,.(gene,tissue,model,cs,annotation)]),
            all(is.finite(z$full_A)),all(is.finite(z$background)),all(z$purity>.5))
  z[,purity_definition:=ifelse(model %in% c("mix","additive"),"dosage","native_slider")]
  same <- z[,.(range=max(background)-min(background)),by=.(gene,tissue,annotation)]
  stopifnot(all(same$range<1e-9))
  data.table::fwrite(z,file.path(out,"cs_scores.csv"))
  fields <- c("model","annotation","purity_definition")
  tab <- function(y,by) y[,.(sets=.N,regions=data.table::uniqueN(paste(gene,tissue)),
     loci=data.table::uniqueN(locus),median_size=median(as.numeric(n_snps)),
     mean_full_alpha=mean(full_A),mean_background=mean(background),
     excess_pp=100*mean(full_A-background),
     fold=if(sum(background)>0) sum(full_A)/sum(background) else NA_real_,
     measured_leads=sum(!is.na(lead_A)),
     lead_fraction=if(any(!is.na(lead_A))) mean(lead_A,na.rm=TRUE) else NA_real_),by=by]
  pooled <- tab(z,fields)
  data.table::fwrite(pooled,file.path(out,"cs_four_models.csv"))
  data.table::fwrite(tab(z,c(fields,"tissue")),file.path(out,"cs_by_tissue.csv"))
  # Within each gene-tissue region, weight every retained CS equally, then
  # compare the means only where all four methods report at least one set.
  regions <- z[,.(mean_alpha=mean(full_A),background=mean(background)),
               by=.(gene,tissue,locus,annotation,model)]
  regions[,n_models:=.N,by=.(gene,tissue,annotation)]
  regions <- regions[n_models==4]
  if (nrow(regions)) {
    d <- merge(regions,regions[model=="additive",.(gene,tissue,annotation,add=mean_alpha)],
               by=c("gene","tissue","annotation"))
    paired <- d[,{
      x <- 100*(mean_alpha-add)
      loc <- rowsum(x-mean(x),locus)
      n <- nrow(loc)
      se <- if(n>1) sqrt(n/(n-1)*sum(loc^2))/.N else NA_real_
      list(regions=.N,loci=n,mean_score=mean(mean_alpha),mean_background=mean(background),
           difference_pp=mean(x),lo95_pp=mean(x)-1.96*se,hi95_pp=mean(x)+1.96*se)
    },by=.(model,annotation)]
    data.table::fwrite(paired,file.path(out,"cs_shared_regions.csv"))
  }
  invisible(pooled)
}

e18_compare <- function(run, support, rows, out) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  stopifnot(!anyDuplicated(rows$regions[c("gene","tissue")]))
  matched <- e18_match(support,rows$regions)
  overall <- matched[,.(regions=.N,genes=data.table::uniqueN(gene),
    loci=data.table::uniqueN(locus),observations=sum(as.numeric(n_common_snps))),
    by=.(matched,complete_locus,sample_check)]
  data.table::fwrite(overall,file.path(out,"support.csv"))
  data.table::fwrite(matched[matched==FALSE],file.path(out,"omissions.csv"))
  if (!any(matched$matched)) stop("No matching regions.")
  e18_cs_comparison(run,matched,rows$component_scores,out)
  e18_pip_comparison(run,matched,rows$pip_bins,out)
  # Preserve MIX-versus-additive counts and comparisons in the same matched
  # cohort as the four-model CS summary. Zero-set rows are included.
  subset <- matched[matched==TRUE,.(gene,tissue)]
  summary <- lapply(rows[c("regions","overlaps","members","snps","mix_cs","additive_cs")],
    function(x) if(NROW(x)) as.data.frame(merge(data.table::as.data.table(x),subset,
                                                by=c("gene","tissue"))) else x)
  mix18_export(summary,file.path(out,"mix_vs_additive"))
  print(overall)
  invisible(overall)
}
