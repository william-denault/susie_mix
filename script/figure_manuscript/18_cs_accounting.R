#!/usr/bin/env Rscript
# Run from susie_mix after 02_agreement.R. The Kidney sensitivity drops GTEx
# gene-tissue observations only. It does not change any simulation prior.
cs_accounting <- function(out = "output/figure_manuscript/agreement",
                          root = "slider_fit_npmle_unimod/summaries") {
  read <- function(file) read.csv(file, stringsAsFactors = FALSE)
  scores <- read(file.path(out,"agreement_cs_details.csv"))
  counts <- read(file.path(out,"agreement_cs_counts.csv"))
  pair <- function(d) paste(d$gene,d$tissue,sep="\r")
  id <- function(d, cs=d$cs) paste(pair(d),cs,sep="\r")
  totals <- calls <- overlap <- region_calls <- list()

  for (m in c("npmle","unimodal")) {
    path <- file.path(root,m,"vs_susie1.0")
    r <- read(file.path(path,"agreement_high_purity_counts_by_gene_tissue.csv"))
    s <- scores[scores$method==m,]
    positive <- read(file.path(path,"plot/slider_cs_lfsr_lt_0.05/selected_cs.csv"))
    # The selection export also includes loci outside the paired comparison.
    positive <- positive[pair(positive) %in% pair(r),]
    # Check the raw counts against the matrix in Fig. 2c and the .05 calls
    # against the selection export, including CSs without an exact local lfsr.
    matrix_counts <- counts[counts$method==m,]
    observed <- table(factor(r$n_cs_additive,levels=sort(unique(matrix_counts$susie))),
                      factor(r$n_cs_slider,levels=sort(unique(matrix_counts$slider))))
    region <- match(pair(s),pair(r))
    stopifnot(!anyDuplicated(pair(r)),!anyDuplicated(id(s)),!anyNA(region),
      all(r$purity_rule==">" & r$purity_threshold==.5),all(s$purity>.5),
      all(as.vector(observed)==matrix_counts$pairs),sum(observed)==nrow(r),
      all(tabulate(region,nrow(r))==r$n_cs_slider),
      all(s$more==(r$n_cs_slider[region]>r$n_cs_additive[region])),
      all(s$new==(r$n_cs_additive[region]==0)),
      all(positive$cs_lfsr<.05),setequal(id(s)[s$lt05],id(positive)))
    r$matched <- tabulate(region[s$matched],nrow(r))
    stopifnot(all(r$matched<=pmin(r$n_cs_additive,r$n_cs_slider)))

    # Check any overlap independently of one-to-one matching. Keep only the
    # maximum-Jaccard additive set per Slider set for membership comparisons.
    p <- read(file.path(path,"agreement_overlap_pairs.csv"))
    p <- p[p$n_intersection>0 & p$slider_purity>.5,]
    p$i <- match(id(p,p$slider_cs),id(s))
    stopifnot(all(s$low==(seq_len(nrow(s)) %in% p$i[p$additive_purity<=.5])),
              all(s$hp==(seq_len(nrow(s)) %in% p$i[p$additive_purity>.5])))
    p <- p[!is.na(p$i) & s$new[p$i],]
    p <- p[order(p$i,-p$jaccard,p$add_index),]
    p <- p[!duplicated(p$i),]
    stopifnot(all(p$additive_purity<=.5),setequal(p$i,which(s$new & s$low)))

    for (keep_kidney in c(TRUE,FALSE)) {
      base <- data.frame(method=m,gtex_tissues=if (keep_kidney) "All" else "Excluding Kidney",
                         purity_gt=.5)
      d <- r[keep_kidney | r$tissue!="Kidney",]
      b <- s[keep_kidney | s$tissue!="Kidney",]
      a <- d$n_cs_additive
      z <- d$n_cs_slider
      u <- z-d$matched
      v <- a-d$matched
      more <- z>a
      gain <- sum((z-a)[more])
      loss <- sum((a-z)[a>z])
      net <- sum(z)-sum(a)
      # A low-lfsr CS elsewhere in the same fit could accompany extra sets
      # even when the extra sets themselves fail the lfsr cutoff.
      called <- pair(d) %in% pair(b[b$lt05,])
      region_calls[[length(region_calls)+1L]] <- do.call(rbind,lapply(c(FALSE,TRUE),function(flag) {
        up <- more & called==flag
        down <- a>z & called==flag
        data.frame(base,any_retained_slider_cs_lt05=flag,more_regions=sum(up),
                   gross_gain=sum(z[up]-a[up]),share_gross_gain_pct=100*sum(z[up]-a[up])/gain,
                   fewer_regions=sum(down),gross_loss=sum(a[down]-z[down]))
      }))
      stopifnot(net==gain-loss,net==sum(u)-sum(v),sum(u[more])==sum(b$additional),
                sum(u[more])-sum(v[more])==gain,sum(u)==sum(!b$matched))
      totals[[length(totals)+1L]] <- data.frame(base,regions=nrow(d),
        more_regions=sum(more),equal_regions=sum(a==z),fewer_regions=sum(z<a),
        susie_cs=sum(a),slider_cs=sum(z),gross_gained_cs=gain,gross_lost_cs=loss,
        net_cs=net,gain_pct=100*net/sum(a),matched=sum(d$matched),
        unmatched_slider=sum(u),unmatched_susie=sum(v),
        unmatched_slider_in_more_regions=sum(u[more]),unmatched_susie_in_more_regions=sum(v[more]),
        unmatched_slider_elsewhere=sum(u[!more]),unmatched_susie_elsewhere=sum(v[!more]),
        slider_cs_in_zero_hp_susie_regions=sum(z[a==0]),susie_cs_in_zero_hp_slider_regions=sum(a[z==0]))

      # Each partition has mutually exclusive categories. Do not sum across
      # partitions, since their parent populations intentionally overlap.
      partition <- function(population, take, groups) {
        stopifnot(!anyNA(take),!anyNA(groups[take]))
        n <- length(groups[take])
        do.call(rbind,lapply(split(which(take),groups[take]),function(i) {
          data.frame(base,population,population_cs=n,population_lt05=sum(b$lt05[take]),
                     population_called_pct=100*mean(b$lt05[take]),category=groups[i[1]],cs=length(i),
                     share_pct=100*length(i)/n,delta_lfsr_lt05=sum(b$lt05[i]),
                     called_pct=100*mean(b$lt05[i]))
        }))
      }
      kind <- with(b,ifelse(hp,"High-purity overlap",ifelse(low,"Low-purity overlap only","No overlap")))
      calls[[length(calls)+1L]] <- rbind(
        partition("All Slider CSs",rep(TRUE,nrow(b)),ifelse(b$matched,"Matched","Unmatched")),
        partition("Unmatched Slider CSs",!b$matched,kind),
        partition("Unmatched Slider CSs by region count",!b$matched,
                  ifelse(b$more,"More Slider CSs","Equal or fewer Slider CSs")),
        partition("Unmatched in regions with more Slider CSs",b$additional,kind),
        partition("Unmatched in regions with more Slider CSs by panel",b$additional,b$panel_group),
        partition("No high-purity SuSiE CS in region",b$new,kind))

      q <- p[keep_kidney | p$tissue!="Kidney",]
      stopifnot(nrow(q)==sum(b$new & b$low))
      overlap[[length(overlap)+1L]] <- data.frame(base,slider_cs_with_only_low_overlap_in_zero_hp_susie_regions=nrow(q),
        distinct_susie_cs=length(unique(id(q,q$additive_cs))),
        identical_members=sum(q$exact_cs),strict_subset=sum(q$n_intersection==q$slider_size &
          q$slider_size<q$additive_size),smaller=sum(q$slider_size<q$additive_size),
        slider_lead_already_present=sum(q$slider_lead_in_additive),
        median_susie_size=median(q$additive_size),median_slider_size=median(q$slider_size),
        median_paired_size_change=median(q$slider_size-q$additive_size),
        median_susie_purity=median(q$additive_purity),median_slider_purity=median(q$slider_purity),
        delta_lfsr_lt05=sum(s$lt05[q$i]))
    }
  }
  result <- lapply(list(cs_accounting=totals,cs_accounting_calls=calls,cs_accounting_region_calls=region_calls,
                        cs_accounting_low_overlap=overlap),function(x) do.call(rbind,x))
  for (nm in names(result))
    write.csv(result[[nm]],file.path(out,paste0(nm,".csv")),row.names=FALSE)
  print(result$cs_accounting,row.names=FALSE)
  invisible(result)
}
if (sys.nframe()==0L) cs_accounting()
