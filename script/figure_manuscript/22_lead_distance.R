#!/usr/bin/env Rscript
# From the susie_mix root: Rscript --vanilla script/figure_manuscript/22_lead_distance.R
# The default run preserves the frozen tables. For new estimates pass a fresh
# directory name and PDF path, or call lead_distance_report() after sourcing.
suppressPackageStartupMessages(library(data.table))

lead_sources <- function() {
  root <- "slider_fit_npmle_unimod/summaries"
  paths <- function(name) file.path(root,c("npmle","unimodal"),"vs_susie1.0",name)
  list(membership=file.path("enrichment/comparison/mix18_followup",
         "e1997c7d83caa2c6e82a0fcef191cbf6","20261225T224609_2437963/tables/cs/cs_membership.csv"),
       leads=paths("agreement_all_cs_tss_leads.csv"),
       overlaps=paths("agreement_overlap_pairs.csv"))
}

# Use the original class labels and one-to-one matches at purity > 0.5.
# The overlap file's own match column precedes that filter, so ignore it.
read_leads <- function(files) {
  both <- function(paths) rbindlist(lapply(paths,function(p) {
    method_name <- basename(dirname(dirname(p)))
    fread(p)[,method:=method_name]
  }))
  s <- fread(files$membership)
  q <- both(files$leads)[purity_pass==TRUE]
  q[,snp:=sub("_[ACGT]+$","",lead_snp)]
  q[,pos:=as.integer(tstrsplit(snp,"_",fixed=TRUE)[[2]])]
  id <- c("method","gene","tissue","cs")
  stopifnot(!anyDuplicated(s,by=id),!anyDuplicated(q,by=c(id,"model")),
            nrow(s)==nrow(q[model=="slider"]),all(s$purity>.5),
            all(q$included==is.finite(q$tss_absolute_bp)),!anyNA(q$pos),
            all(abs(q$tss_signed_bp[q$included])==q$tss_absolute_bp[q$included]))
  x <- merge(s,q[model=="slider",.(method,gene,tissue,cs,snp,pos,
                     distance=tss_absolute_bp)],by=id,all.x=TRUE)
  stopifnot(all(x$snp==x$lead_snp),!anyNA(x$lead_tied),!anyNA(x$cs_lfsr),
            all(sub("_.*","",x$snp)==sub("_.*","",x$locus)))
  x[,called:=cs_lfsr<.05]
  x[,four:=tissue %chin% c("Ovary","Prostate","Uterus","Vagina")]
  x[,precursor:=class=="new" & low_purity_overlap]
  shared <- x[paper_class=="shared"]
  a <- q[model=="additive",.(method,gene,tissue,additive_cs=cs,
                  additive_pos=pos,additive_chr=sub("_.*","",snp),
                  additive_distance=tss_absolute_bp)]
  edges <- both(files$overlaps)[additive_purity>.5 & slider_purity>.5,
                .(method,gene,tissue,cs=slider_cs,additive_cs,lead_distance_bp,
                  same_lead,slider_lead_in_additive,n_intersection)]
  z <- merge(shared,edges,by=c(id,"additive_cs"),all.x=TRUE)
  z <- merge(z,a,by=c("method","gene","tissue","additive_cs"),all.x=TRUE)
  stopifnot(nrow(z)==nrow(shared),all(z$n_intersection>0),
            all(z$additive_chr==sub("_.*","",z$snp)),
            all(z$lead_distance_bp==abs(z$pos-z$additive_pos)),
            all(is.na(z$changed_lead)==(z$lead_tied|z$additive_lead_tied)),
            z[!is.na(changed_lead),all(changed_lead==!same_lead)])

  # Nearest shared *Slider* lead within a gene-tissue pair. A tied lead
  # among ANY of the candidates could alter the minimum. Require all
  # candidates and the focal additional set to have unique Slider leads.
  p <- merge(x[paper_class=="additional"],
             shared[,.(method,gene,tissue,shared_cs=cs,ref_pos=pos,
                       ref_tied=lead_tied,ref_called=called)],
             by=c("method","gene","tissue"),all.x=TRUE,allow.cartesian=TRUE)
  nearest <- p[,.(partners=sum(!is.na(shared_cs)),
      strict=all(!is.na(shared_cs) & !lead_tied & !ref_tied),
      separation=min(abs(as.numeric(pos)-ref_pos)),
      called=called[1],any_shared_call=any(ref_called)),by=id]
  stopifnot(nrow(nearest)==nrow(x[paper_class=="additional"]),
            all(is.na(nearest$separation)==(nearest$partners==0)),
            x[paper_class=="new",all(class=="new" & !low_purity_overlap)])
  list(slider=x,matched=z,nearest=nearest)
}

distance_stats <- function(bp) {
  kb <- bp[is.finite(bp)]/1000
  list(total=length(bp),n=length(kb),missing=sum(!is.finite(bp)),
       q25_kb=unname(quantile(kb,.25)),median_kb=median(kb),
       q75_kb=unname(quantile(kb,.75)),above_100kb=sum(kb>100))
}

# Jointly resample 1-Mb blocks containing the gene TSS, retaining all
# tissues and sets within a block. Intervals are exploratory percentiles.
lead_boot <- function(z,B) {
  y <- with(z,rowsum(1*cbind(called,other=!called,
                  a=changed_lead & called,b=changed_lead & !called),locus))
  y <- y[order(rownames(y),method="radix"),,drop=FALSE]
  rate <- function(v) {
    a <- v["a"]/v["called"]
    b <- v["b"]/v["other"]
    unname(100*c(a,b,a-b))
  }
  draws <- replicate(B,rate(colSums(y[sample.int(nrow(y),nrow(y),replace=TRUE),])))
  stopifnot(all(is.finite(draws)))
  data.table(contrast=c("called","other","difference_pp"),
             n=c(sum(y[,"called"]),sum(y[,"other"]),NA_integer_),
             changed=c(sum(y[,"a"]),sum(y[,"b"]),NA_integer_),
             estimate=rate(colSums(y)),lower=apply(draws,1,quantile,.025),
             upper=apply(draws,1,quantile,.975),blocks=nrow(y),draws=B)
}

lead_tables <- function(d,B=1000L,seed=11503L) {
  x <- d$slider
  z <- d$matched
  p <- d$nearest
  u <- z[!is.na(changed_lead)]
  t <- x[lead_tied==FALSE]
  by_group <- list(recorded=x,unique=t,other23=t[four==FALSE],
                   no_segdup=t[n_dup==0],both=t[n_dup==0 & !four])
  tss <- rbindlist(lapply(by_group,function(g)
    g[,distance_stats(distance),by=.(method,paper_class)]),idcol="scope")
  changes <- z[,.(sets=.N,unique_both=sum(!is.na(changed_lead)),
                  same=sum(!changed_lead,na.rm=TRUE),
                  changed=sum(changed_lead,na.rm=TRUE),
                  recorded_changed=sum(!same_lead)),by=method]
  set.seed(seed)
  rates <- rbindlist(lapply(c("npmle","unimodal"),function(v)
    lead_boot(u[method==v],B)[,method:=v]))
  change_summary <- function(g) g[,c(distance_stats(lead_distance_bp),
           list(slider_lead_in_additive=sum(slider_lead_in_additive),
                both_tss=sum(is.finite(distance+additive_distance)),
                slider_closer=sum(distance<additive_distance,na.rm=TRUE))),by=method]
  moves <- rbindlist(list(recorded=change_summary(z[same_lead==FALSE]),
                          unique=change_summary(u[changed_lead==TRUE])),idcol="scope")
  counts <- p[,.(additional=.N,with_shared=sum(partners>0),unique_all=sum(strict),
      shared_only=sum(any_shared_call & !called & partners>0),
      additional_only=sum(!any_shared_call & called & partners>0),
      both=sum(any_shared_call & called & partners>0),
      neither=sum(!any_shared_call & !called & partners>0)),by=method]
  nearest <- rbindlist(list(recorded=p[partners>0],unique=p[strict==TRUE]),
                       idcol="scope")[,distance_stats(separation),by=.(method,scope)]
  list(tss=tss,tss_by_call=t[,distance_stats(distance),by=.(method,paper_class,called)],
       lead_matches=changes,lead_changes=rates,changed_distance=moves,
       nearest_counts=counts,nearest_distance=nearest)
}

lead_plot <- function(d,tables) {
  ink <- "#132C3D"
  grid <- "#DBE5E9"
  teal <- "#046B75"
  orange <- "#B44617"
  blue <- "#416087"
  colours <- c(blue,teal,orange)
  names_cs <- c("Shared","Additional","Strictly new")
  classes <- c("shared","additional","new")
  op <- par(no.readonly=TRUE)
  on.exit(par(op))
  par(mfrow=c(2,2),cex=1,family="sans",xaxs="i",yaxs="i",mgp=c(1.75,.4,0),
      col.axis=ink,col.lab=ink,col=ink,cex.axis=.9,cex.lab=.95,tcl=-.22)
  heading <- function(letter,title) {
    xx <- grconvertX(c(.018,.075),from="nfc",to="user")
    yy <- grconvertY(.936,from="nfc",to="user")
    text(xx,yy,c(letter,title),adj=c(0,.5),font=2,cex=c(1.18,1.04),xpd=NA)
  }
  # log10(1 + kb) retains exact zeros. Tick labels show untransformed kb.
  cdf <- function(series,labels,colours,xlab,limit) {
    par(mar=c(3.25,3.35,2.15,.74))
    xx <- function(kb) log10(1+kb)
    plot.new()
    plot.window(c(0,xx(limit)),c(0,100))
    abline(h=seq(0,100,20),col=grid,lwd=.8)
    ticks <- c(0,1,5,20,100,limit)
    axis(1,xx(ticks),labels=ticks,col=ink)
    axis(2,seq(0,100,20),las=1,col=ink)
    title(xlab=xlab,ylab="Cumulative percentage",line=1.85)
    for(i in seq_along(series)) {
      x <- sort(series[[i]][is.finite(series[[i]])]/1000)
      stopifnot(length(x)>0,all(x>=0 & x<=limit))
      lines(xx(c(0,x,limit)),100*c(0,seq_along(x)/length(x),1),
            type="s",col=colours[i],lwd=1.65)
    }
    legend("topleft",labels,col=colours,lwd=1.8,bty="n",cex=.85,
           seg.len=1.4,x.intersp=.5,y.intersp=1.05)
  }
  t <- d$slider[method=="npmle" & !lead_tied & is.finite(distance)]
  cdf(lapply(classes,function(g)t[paper_class==g,distance]),names_cs,colours,
      "Absolute distance to TSS (kb)",500)
  heading("a","Lead positions by CS group")

  par(mar=c(3.25,6.1,2.15,.74))
  plot.new()
  plot.window(c(0,205),c(.38,4.62))
  abline(v=seq(0,200,50),col=grid,lwd=.8)
  axis(1,seq(0,200,50),col=ink)
  axis(2,4:1,c("All","23 tissues","No duplication","Both filters"),
       las=1,tick=FALSE,cex.axis=.85)
  title(xlab="Median absolute distance to TSS (kb)",line=1.85)
  for(i in 1:4) {
    scope_i <- c("unique","other23","no_segdup","both")[i]
    a <- tables$tss[method=="npmle" & scope==scope_i]
    vals <- a$median_kb[match(classes,a$paper_class)]
    segments(min(vals),5-i,max(vals),5-i,col="#9CACB6",lwd=1.1)
    points(vals,rep(5-i,3),pch=c(16,17,15),col=colours,cex=1)
  }
  heading("b","Sensitivity to tissue and duplication filters")

  moves <- d$matched[method=="npmle" & changed_lead==TRUE,lead_distance_bp]
  nearest <- d$nearest[method=="npmle" & strict==TRUE,separation]
  cdf(list(moves,nearest),c("Change within a match","Additional to shared"),
      c(blue,teal),"Distance between leads (kb)",1000)
  heading("c","Separation of lead SNPs")

  par(mar=c(3.25,4.9,2.15,.74))
  plot.new()
  plot.window(c(0,12),c(0,3.3))
  abline(v=seq(0,12,3),col=grid,lwd=.8)
  axis(1,seq(0,12,3),col=ink)
  axis(2,c(1.98,.72),c("NPMLE","Unimodal"),tick=FALSE,las=1,cex.axis=.87)
  title(xlab="Matched CS pairs with different leads (%)",line=1.85)
  cc <- c(teal,blue)
  for(i in 1:2) {
    v <- c("npmle","unimodal")[i]
    a <- tables$lead_changes[method==v][match(c("called","other"),contrast)]
    y <- c(1.98,.72)[i]+c(.2,-.2)
    segments(a$lower,y,a$upper,y,col=cc,lwd=1.4)
    points(a$estimate,y,col=cc,pch=c(16,17),cex=1)
  }
  legend("topleft",c(expression(lfsr<0.05),expression(lfsr>=0.05)),
         col=cc,pch=c(16,17),horiz=TRUE,bty="n",cex=.88,x.intersp=.9)
  heading("d","Lead changes by Slider CS lfsr")
}

lead_distance_report <- function(out="summary/analysis/lead_distance_65958480_01",
              pdf="output/figure_manuscript/figures/lead_distances.pdf",
              B=1000L,seed=11503L) {
  files <- lead_sources()
  paths <- unname(unlist(files))
  stopifnot(all(file.exists(paths)),capabilities("cairo"))
  d <- read_leads(files)
  tab <- lead_tables(d,B,seed)
  tab$inputs <- data.table(path=paths,md5=unname(tools::md5sum(paths)),
                           bootstrap_draws=B,seed=seed)
  # The transfer and prior-specific exports must reproduce the paired data.
  stopifnot(identical(as.integer(tab$lead_matches[order(method),sets]),c(23265L,23279L)),
            all(tab$lead_matches[,unique_both==same+changed]),
            all(tab$nearest_counts[,with_shared==shared_only+additional_only+both+neither]),
            all(tab$nearest_counts[,unique_all<=with_shared & with_shared<=additional]))
  if (file.exists(out) || file.exists(pdf))
    stop("Select new table and figure destinations to preserve previous runs.")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  dir.create(dirname(pdf),recursive=TRUE,showWarnings=FALSE)
  for (nm in names(tab)) fwrite(tab[[nm]],file.path(out,paste0(nm,".csv")),na="NA")
  cairo_pdf(pdf,width=7.2,height=5.3,pointsize=9)
  tryCatch(lead_plot(d,tab),finally=dev.off())
  message("Tables in ",out,"\nFigure in ",pdf)
  invisible(tab)
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args) %in% c(0L,2L))
  do.call(lead_distance_report,as.list(args))
}
