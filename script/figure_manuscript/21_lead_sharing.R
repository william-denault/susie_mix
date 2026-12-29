#!/usr/bin/env Rscript
# Rscript --vanilla script/figure_manuscript/21_lead_sharing.R
# Read the original tissue exports and the results of RCC job 65958480.
# No model is refitted. The full and four-model populations are distinct.
suppressPackageStartupMessages(library(data.table))

sharing_key <- "e1997c7d83caa2c6e82a0fcef191cbf6"
follow_dir <- file.path("enrichment/comparison/mix18_followup",sharing_key,
                        "20261225T224609_2437963/tables")
share_out <- "summary/analysis/lead_sharing_65958480_01"
share_pdf <- "output/figure_manuscript/figures/lead_sharing_sensitivity.pdf"
colours <- c(npmle="#046B75",unimodal="#B44617")
masks <- c("all","no_segdup_cs")

sharing_sources <- function() {
  cohort <- "slider_fit_npmle_unimod/summaries"
  c(mask=file.path("enrichment/comparison/mix18_segdup",sharing_key,"tables/cs_mask.csv"),
    sets=file.path(follow_dir,"cs/cs_membership.csv"),
    stats=file.path(follow_dir,"recurrence/cs_lead_stats.csv"),
    candidates=file.path(follow_dir,"recurrence/cs_lead_candidates.csv"),
    setNames(file.path(cohort,names(colours),
              "vs_susie1.0/plot/multi_tissue_slider/high_purity_members.csv"),names(colours)))
}

# Panel a reproduces the primary lead definition of 04_sharing.R. Within a
# gene and tissue the archive assigns each SNP to the highest-alpha component
# containing it. A tied lead uses the recorded first maximum. The SNP string
# includes the counted allele. Do not include forced-zero posteriors.
lead_correlations <- function(file,sets,prior) {
  d <- fread(file,select=c("gene","tissue","snp","cs","method","purity","lead",
                           "delta_mean","lfsr","pip","status"))
  d <- d[lead==TRUE & status=="ok" & purity>.5]
  stopifnot(all(d$method==prior),all(is.finite(d$delta_mean)),all(is.finite(d$lfsr)),
            !anyDuplicated(d,by=c("gene","snp","tissue")))
  x <- merge(d,sets[method==prior,.(gene,tissue,cs,lead_snp,n_dup,lead_tied)],
             by=c("gene","tissue","cs"),all.x=TRUE)
  stopifnot(nrow(d)==nrow(x),x[!is.na(n_dup),all(snp==lead_snp)])
  x[,id:=.GRP,by=.(gene,snp)]
  x[,paired:=!is.na(n_dup)]
  x[,clean:=paired & n_dup==0]
  views <- list(full=x,full_both_lfsr_ge05=x[lfsr>=.05],full_pip50=x[pip>=.5],
                paired=x[paired==TRUE],paired_clean=x[clean==TRUE],
                paired_pip50=x[paired & pip>=.5],paired_clean_pip50=x[clean & pip>=.5],
                paired_untied=x[paired & !lead_tied],
                paired_clean_untied=x[clean & !lead_tied],
                paired_clean_untied_both_lfsr_ge05=x[clean & !lead_tied & lfsr>=.05])
  tissues <- sort(unique(x$tissue))
  stopifnot(length(tissues)==27L)
  ij <- combn(tissues,2L)
  rbindlist(lapply(views,function(g) {
    by_tissue <- split(g,factor(g$tissue,levels=tissues))
    r <- vapply(seq_len(ncol(ij)),function(i) {
      a <- by_tissue[[ij[1,i]]]
      b <- by_tissue[[ij[2,i]]]
      j <- match(a$id,b$id)
      keep <- !is.na(j)
      u <- a$delta_mean[keep]
      v <- b$delta_mean[j[keep]]
      ok <- length(u)>=3L && sd(u)>0 && sd(v)>0
      c(n=length(u),r=if(ok) cor(u,v) else NA_real_)
    },numeric(2L))
    data.table(method=prior,tissue_x=ij[1,],tissue_y=ij[2,],n=as.integer(r[1,]),r=r[2,])
  }),idcol="view")
}

# Panels b and c use CS-level lfsr and require an untied lead. The RCC
# aggregation excludes ambiguous assignments before masking. Recheck each
# recurrent gene/lead identity and sign locally for the base PIP stratum.
cs_recurrence <- function(files,sets) {
  x <- sets[lead_tied==FALSE]
  x[,unique_lead:=.N==1L,by=.(method,gene,tissue,lead_snp)]
  x <- x[unique_lead==TRUE]
  stats <- fread(files["stats"])[annotation=="dnase_cluster_pooled" &
             weighting=="gene_snp" & group=="recurrent"]
  hits <- fread(files["candidates"])
  ids <- c("method","mask","cutoff","min_pip")
  checks <- hits[,.(n=.N,snps=uniqueN(lead_snp),n_gene=uniqueN(gene),
                    positive_only=sum(negative==0),negative_only=sum(positive==0),
                    mixed=sum(positive*negative>0),five=sum(significant_tissues>=5),
                    ten=sum(significant_tissues>=10),most=max(significant_tissues)),by=ids]
  other <- fread(files["stats"])[annotation=="dnase_cluster_pooled" &
            weighting=="gene_snp" & group=="other",
            .(method,mask,cutoff,min_pip,other_n=pairs,other_hits=annotated_pairs)]
  stats <- merge(merge(stats,checks,by=ids),other,by=ids)
  stopifnot(nrow(stats)==36L,!anyDuplicated(stats,by=ids),
            !anyDuplicated(hits,by=c(ids,"gene","lead_snp")),
            all(stats$pairs==stats$n),all(stats$genes==stats$n_gene),
            all(stats$unique_snps==stats$snps),all(stats$eligible_pairs==stats$pairs+stats$other_n),
            all(abs(stats$other_fraction-stats$other_hits/stats$other_n)<1e-10),
            all(hits$significant_tissues==hits$positive+hits$negative),
            all(hits$significant_tissues<=hits$eligible_tissues))
  for (z in masks) {
    g <- if (z=="all") x else x[n_dup==0]
    k <- g[,.(eligible_tissues=.N,significant_tissues=sum(cs_lfsr<.05),
               positive=sum(cs_lfsr<.05 & direction=="positive"),
               negative=sum(cs_lfsr<.05 & direction=="negative")),
           by=.(method,gene,lead_snp)][eligible_tissues>=2]
    counts <- k[,.N,by=method][order(method)]
    selected <- stats[mask==z & min_pip==0 & cutoff==.05][order(method)]
    check <- hits[mask==z & min_pip==0 & cutoff==.05]
    stopifnot(all(counts$N==selected$eligible_pairs),
              fsetequal(k[significant_tissues>=2],check[,names(k),with=FALSE]))
  }
  h <- merge(hits[method=="npmle"],hits[method=="unimodal"],
             by=c("gene","lead_snp","mask","cutoff","min_pip"))
  overlap <- h[,.(overlap=.N,matching_sign=sum((positive.x==0 & positive.y==0) |
                  (negative.x==0 & negative.y==0))),by=.(mask,cutoff,min_pip)]
  list(cs_recurrence=stats,cs_prior_overlap=overlap)
}

sharing_sensitivity <- function() {
  files <- sharing_sources()
  stopifnot(all(file.exists(files)))
  h <- fread(files["mask"])[model %in% names(colours),
        .(gene,tissue,cs,method=model,lead_snp=lead,lead_tied,n_dup,purity)]
  a <- fread(files["sets"])
  keys <- c("method","gene","tissue","cs")
  sets <- merge(h,a[,.(method,gene,tissue,cs,lead=lead_snp,cs_lfsr,direction,
                   check_dup=n_dup,check_tie=lead_tied,check_purity=purity)],by=keys)
  stopifnot(nrow(h)==nrow(a),nrow(sets)==nrow(h),!anyDuplicated(sets,by=keys),
            all(sets$n_dup==sets$check_dup),all(sets$lead_tied==sets$check_tie),
            all(abs(sets$purity-sets$check_purity)<1e-9),all(sets$purity>.5),
            all(sub("_[ACGT]+$","",sets$lead_snp)==sets$lead))
  pairs <- rbindlist(lapply(names(colours),function(v) lead_correlations(files[v],sets,v)))
  summary <- pairs[,.(tissue_pairs=.N,estimable=sum(is.finite(r)),positive=sum(r>0,na.rm=TRUE),
                median_shared=median(n),lower=quantile(r,.25,na.rm=TRUE),
                mid=median(r,na.rm=TRUE),upper=quantile(r,.75,na.rm=TRUE),
                ge50=sum(n>=50),mid_ge50=median(r[n>=50],na.rm=TRUE)),by=.(view,method)]
  stopifnot(all(summary$tissue_pairs==351),summary[view=="full",all(abs(mid-.64)<.005)],
            pairs[method=="npmle" & view=="full" & tissue_x=="Blood Vessel" &
                  tissue_y=="Nerve",.N==1 && n==307 && abs(r-.6610722)<1e-6])
  c(list(correlation_summary=summary,correlations=pairs,
         inputs=data.table(path=unname(files),md5=unname(tools::md5sum(files)))),
    cs_recurrence(files,sets))
}

# Coordinates in points on a 7.15-inch page. Methods share scales within
# panels. Horizontal intervals in panel a are empirical quartiles.
plot_lead_sharing <- function(tables,file=share_pdf) {
  ink <- "#132C3D"
  grey <- "#4A6370"
  grid <- "#D6E3E8"
  line <- "#95ABB7"
  prior <- names(colours)
  cairo_pdf(file,width=7.15,height=6.55,pointsize=9,family="sans")
  on.exit(dev.off())
  par(mar=rep(0,4),xaxs="i",yaxs="i")
  plot.new()
  plot.window(c(0,515),c(471,0))
  label <- function(x,y,str,col=ink,cex=.89,adj=0,bold=FALSE)
    text(rep_len(x,length(str)),rep_len(y,length(str)),str,col=col,cex=cex,
         adj=c(adj,.5),font=if(bold) 2 else 1)
  title <- function(y,letter,name) {
    label(3,y,letter,cex=1.2,bold=TRUE)
    label(17,y,name,cex=1.08,bold=TRUE)
  }
  cols <- c(384,473)
  prior_head <- function(y) {
    points(cols-25,rep(y,2),pch=c(16,17),col=colours,cex=1.05)
    label(cols+3,y,c("NPMLE","Unimodal"),colours,adj=.5,bold=TRUE)
  }
  row_header <- function(y,labels,ticks,limits,axis_label) {
    x <- function(v) 144+185*(v-limits[1])/diff(limits)
    for (i in seq_along(y)) {
      if(i%%2) rect(16,y[i]-8,513,y[i]+8,col="#F3F7F8",border=NA)
      label(19,y[i],labels[i],cex=.88)
    }
    a <- max(y)+8
    segments(x(ticks),min(y)-8,x(ticks),a,col=grid,lwd=.7)
    segments(144,a,329,a,col=line,lwd=.8)
    label(x(ticks),a+7,ticks,col=grey,adj=.5,cex=.82)
    label(236.5,a+18,axis_label,adj=.5,cex=.88)
    x
  }
  num <- function(x) formatC(x,digits=0,format="f",big.mark=",")
  counts <- function(n,d) paste0(num(n)," / ",num(d))

  title(8,"a","Agreement of posterior mean δ at shared lead SNPs")
  label(19,23,"SNP-level selection",grey,bold=TRUE)
  label(236.5,23,"Median and interquartile range",grey,adj=.5,bold=TRUE)
  prior_head(23)
  y <- seq(40,120,16)
  ids <- c("full","full_both_lfsr_ge05","full_pip50","paired","paired_clean","paired_clean_pip50")
  x <- row_header(y,c("Full scan","    Both lfsr ≥ 0.05","    Both PIP ≥ 0.50",
                     "Four-model sample","    No duplications","    No duplications, PIP ≥ 0.50"),
                  seq(.3,.9,.1),c(.3,.9),"Pearson correlation across shared gene–SNP pairs")
  segments(16,80,513,80,col=line,lwd=.6)
  for(j in 1:2) {
    d <- tables$correlation_summary[method==prior[j]][match(ids,view)]
    stopifnot(all(d$lower>=.3 & d$upper<=.9))
    yy <- y+c(-3,3)[j]
    segments(x(d$lower),yy,x(d$upper),yy,col=colours[j],lwd=1.15)
    points(x(d$mid),yy,pch=c(16,17)[j],cex=.91,col=colours[j])
    label(cols[j],y,sprintf("%.2f  (%d)",d$mid,d$estimable),colours[j],adj=.5)
  }
  label(428,140,"Median (tissue pairs)",grey,adj=.5,cex=.84)

  title(168,"b","Recurrence of CS-level calls at the same untied lead SNP")
  label(19,183,"Minimum lead PIP",grey,bold=TRUE)
  label(236.5,183,"CS lfsr < 0.05 in at least two tissues",grey,adj=.5,bold=TRUE)
  prior_head(183)
  y <- seq(200,280,16)
  x <- row_header(y,c("All sets","    PIP ≥ 0.50","    PIP ≥ 0.90",
                       "No duplications","    PIP ≥ 0.50","    PIP ≥ 0.90"),
                  seq(0,12,2),c(0,12),"Recurrent gene–lead pairs (%)")
  segments(16,240,513,240,col=line,lwd=.6)
  tab <- tables$cs_recurrence[cutoff==.05]
  for (j in 1:2) {
    d <- tab[method==prior[j]][order(mask,min_pip)]
    stopifnot(identical(d$mask,rep(masks,each=3)),all(d$mixed==0))
    yy <- y+c(-3,3)[j]
    segments(x(0),yy,x(d$percent_pairs),yy,col=colours[j],lwd=1.05)
    points(x(d$percent_pairs),yy,pch=c(16,17)[j],cex=.91,col=colours[j])
    label(cols[j],y,counts(d$pairs,d$eligible_pairs),colours[j],adj=.5)
  }
  label(428,300,"Recurrent / eligible pairs",grey,adj=.5,cex=.84)

  title(328,"c","Overlap of lead SNPs with DNase clusters")
  label(19,343,"Slider prior",grey,bold=TRUE)
  label(236.5,343,"All lead PIPs",grey,adj=.5,bold=TRUE)
  label(cols,343,c("Recurrent","Other"),grey,adj=.5,bold=TRUE)
  y <- seq(360,408,16)
  x <- row_header(y,c("NPMLE","Unimodal","NPMLE, no duplications",
                     "Unimodal, no duplications"),seq(0,60,10),c(0,60),"Gene–lead pairs in a DNase cluster (%)")
  segments(16,384,513,384,col=line,lwd=.6)
  d <- tab[min_pip==0][order(mask,method)]
  cc <- colours[d$method]
  segments(x(d$other_fraction*100),y,x(d$fraction*100),y,col=cc,lwd=1)
  points(x(d$other_fraction*100),y,pch=21,bg="white",col=cc,lwd=1.3,cex=1.04)
  points(x(d$fraction*100),y,pch=16,col=cc,cex=1.04)
  label(cols[1],y,counts(d$annotated_pairs,d$pairs),cc,adj=.5)
  label(cols[2],y,counts(d$other_hits,d$other_n),cc,adj=.5)
  points(cols-c(27,17),rep(343,2),pch=c(16,21),bg="white",col=grey,lwd=1.2,cex=1)
  label(428,427,"Annotated / total pairs",grey,adj=.5,cex=.84)
  segments(16,448,513,448,col=grid,lwd=.9)
  label(19,459,"No duplications excludes the entire CS if any member overlaps a segmental duplication.",grey,cex=.89)
}

run_lead_sharing <- function(out=share_out,file=share_pdf) {
  old <- setDTthreads(3)
  on.exit(setDTthreads(old))
  tables <- sharing_sensitivity()
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
  manifest <- file.path(out,"inputs.csv")
  if (file.exists(manifest) && !identical(as.data.frame(fread(manifest)),as.data.frame(tables$inputs)))
    stop("Archived inputs changed. Supply a fresh output directory and figure name.")
  for (nm in names(tables)) fwrite(tables[[nm]],file.path(out,paste0(nm,".csv")))
  plot_lead_sharing(tables,file)
  message("Tables in ",out,"\nFigure in ",file)
  invisible(tables)
}

if(sys.nframe()==0L) run_lead_sharing()
