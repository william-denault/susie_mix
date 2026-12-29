#!/usr/bin/env Rscript
# Draw the CS histograms and recompute sensitivity to zero-expression donors.
# Run from susie_mix. The paired scan supplies the histograms, and the
# full Slider scan supplies the expression analysis at CS lfsr < 0.05.
library(data.table)
setDTthreads(3)
review <- "summary/analysis/mix18_65958480_v3"
fig <- "output/figure_manuscript/figures"
dest <- "summary/analysis/delta_expression_65958480_02"
priors <- c(npmle="NPMLE",unimodal="Unimodal")
ink <- "#132C3D"
grey <- "#486476"
grid <- "#DCE6E8"
cols <- c("#046B75","#94AAC0","#B44617")
num <- function(n) formatC(n,format="f",digits=0,big.mark=",")

# Omit CSs only when all within-set posterior mass was forced to delta = 0.
# fixed_n was verified against the original CS export, independently of bins.
# Retain partially estimable CSs even when the leading SNP was forced.
get_hist <- function() {
  a <- fread(file.path(review,"delta_hist.csv"))
  ref <- fread(file.path(review,"delta_summary.csv"))
  d <- a[precursor==TRUE | paper_class=="new"]
  stopifnot(all(d$fixed_n<=d$zeros),all(d[fixed_n>0,bin]==20L),
            all(d$fixed_n+d$below05<=d$n))
  d[,group:=ifelse(precursor,"precursor","new")]
  out <- d[,.(n=sum(n-fixed_n),call=sum(below05),other=sum(n-fixed_n-below05),
              excluded_fixed=sum(fixed_n)),by=.(group,method,bin)]
  check <- merge(ref[mask=="all" & group %in% c("new","precursor")],
    out[,.(shown=sum(n),nc=sum(call),nf=sum(excluded_fixed)),by=.(group,method)],
    by=c("group","method"))
  stopifnot(nrow(check)==4,all(check$shown+check$nf==check$sets),
            all(check$nc==check$called05),all(check$nf==check$verified_fixed),
            all(out$n==out$call+out$other))
  out[,pct:=100*n/sum(n),by=.(group,method)]
  stopifnot(all(out[,abs(sum(pct)-100)<1e-8,by=.(group,method)]$V1))
  out[]
}

# Rank once per CS with average ranks for ties, including all sets from
# each gene. Retain the original ranks or recompute after filtering.
expression_halves <- function(prior) {
  a <- fread(file.path("output/slider_expression",prior,"gene_tissue.csv"),
             select=c("gene","tissue","mean_cpm","zero_fraction","n_hp","n_positive"))
  stopifnot(nrow(a)==490509,!anyDuplicated(a,by=c("gene","tissue")),
            all(a$n_hp>=a$n_positive),all(a$n_positive>=0))
  a <- a[n_hp>0]
  d <- a[rep(seq_len(.N),n_hp)]
  # The position of a call within a gene is immaterial because the ranks tie.
  d[,called:=seq_len(.N)<=n_positive,by=.(gene,tissue)]
  stopifnot(sum(d$called)==sum(a$n_positive),!anyNA(d),
            nrow(d)==c(npmle=31895,unimodal=31882)[prior])
  lower <- function(x) rank(x,ties.method="average")-.5 < length(x)/2
  d[,original:=lower(mean_cpm),by=tissue]
  rbindlist(lapply(c(1,.5,.2,.1,.05,0),function(z) {
    g <- d[zero_fraction<=z]
    g[,reranked:=lower(mean_cpm),by=tissue]
    rbindlist(lapply(c("original","reranked"),function(k) {
      u <- g[,.(lower_n=sum(get(k)),lower_yes=sum(get(k)&called),
                upper_n=sum(!get(k)),upper_yes=sum(!get(k)&called)),by=tissue]
      stopifnot(nrow(u)==27,all(u$lower_n>0 & u$upper_n>0))
      u[,.(method=prior,max_zero=z,ranks=k,n=sum(lower_n+upper_n),
           low_n=sum(lower_n),low_hits=sum(lower_yes),low_pct=100*sum(lower_yes)/sum(lower_n),
           high_n=sum(upper_n),high_hits=sum(upper_yes),high_pct=100*sum(upper_yes)/sum(upper_n),
           tissues_higher=sum(lower_yes/lower_n>upper_yes/upper_n))]
    }))
  }))
}

title_panel <- function(letter, title) {
  text(grconvertX(c(.015,.076),"nfc","user"),grconvertY(.94,"nfc","user"),
       c(letter,title),adj=c(0,.5),font=2,cex=c(1.24,1.02),col=ink,xpd=NA)
}
hist_panel <- function(d,letter,title,ticks) {
  n <- sum(d$n)
  top <- max(ticks)
  plot.new()
  stopifnot(max(d$pct)<top)
  plot.window(c(-1,1),c(0,top))
  abline(h=ticks,col=grid,lwd=.7)
  abline(v=0,lty=2,col=grey,lwd=.7)
  left <- d$bin/20-1
  lo <- numeric(nrow(d))
  for (i in 1:2) {
    hi <- lo+100*d[[c("call","other")[i]]]/n
    use <- hi>lo
    rect(left[use]+.002,lo[use],left[use]+.048,hi[use],col=cols[i],border=NA)
    lo <- hi
  }
  stopifnot(isTRUE(all.equal(lo,d$pct)))
  axis(1,at=seq(-1,1,.5))
  axis(2,at=ticks)
  mtext("Credible sets (%)",2,line=2.15,las=0,cex=.89)
  mtext(expression("CS posterior mean " * delta),1,line=1.85,cex=.89)
  title_panel(letter,title)
  # In the first row the largest bin is adjacent to -1.
  text(.95,.89*top,paste0("n = ",num(n)),adj=1,col=ink,cex=.92,font=2)
  text(.95,.76*top,paste0(num(sum(d$call))," calls"),adj=1,col=grey,cex=.88)
}
zero_panel <- function(d,letter,title) {
  plot.new()
  plot.window(c(.76,6.24),c(0,8))
  abline(h=seq(0,8,2),col=grid,lwd=.7)
  axis(1,1:6,c("100","50","20","10","5","0"))
  axis(2,seq(0,8,2))
  mtext("CS calls (%)",2,line=2.15,las=0,cex=.89)
  mtext("Maximum donors with zero reads (%)",1,line=1.85,cex=.89)
  for (r in c("original","reranked")) {
    v <- d[ranks==r][order(-max_zero)]
    for (j in 1:2) {
      cc <- cols[c(1,3)[j]]
      lines(1:6,v[[c("low_pct","high_pct")[j]]],type="o",lwd=1.25,col=cc,
            lty=if(r=="original")1 else 2,pch=if(r=="original")16 else 1,cex=.74)
    }
  }
  title_panel(letter,title)
}
render <- function(h,x) {
  cairo_pdf(file.path(fig,"delta_distribution.pdf"),width=7.2,height=7.6,pointsize=9)
  on.exit(dev.off())
  par(mfrow=c(3,2),cex=1,family="sans",mar=c(3.35,3.75,1.98,.85),
      oma=c(1.5,0,1.55,0),xaxs="i",yaxs="i",las=1,mgp=c(2,.48,0),
      col.axis=grey,fg=ink,col=ink,cex.axis=.85,tcl=-.22)
  i <- 0
  # Each pair of priors shares the same vertical scale.
  ticks <- list(new=seq(0,50,10),precursor=seq(0,25,5))
  for (g in names(ticks)) for (v in names(priors)) {
    i <- i+1
    hist_panel(h[group==g & method==v],letters[i],
        paste(if(g=="new")"New sets" else "Low-purity overlap",priors[v],sep="  /  "),ticks[[g]])
  }
  for (v in names(priors)) {
    i <- i+1
    zero_panel(x[method==v],letters[i],paste("Expression halves",priors[v],sep="  /  "))
  }
  par(fig=c(0,1,0,1),oma=rep(0,4),mar=rep(0,4),new=TRUE)
  plot.new()
  plot.window(c(0,1),c(0,1))
  legend(.5,.986,xjust=.5,yjust=.5,legend=c("CS lfsr < 0.05","CS lfsr \u2265 0.05"),
         fill=cols[1:2],border=NA,horiz=TRUE,bty="n",cex=.91)
  legend(.5,.015,xjust=.5,yjust=.5,legend=c("Lower half","Upper half","Original ranks","Recomputed ranks"),
         col=c(cols[c(1,3)],ink,ink),pch=c(15,15,16,1),lty=c(0,0,1,2),horiz=TRUE,bty="n",cex=.90)
}
if (sys.nframe()==0L) {
  h <- get_hist()
  x <- rbindlist(lapply(names(priors),expression_halves))
  stopifnot(all(x[max_zero==1,tissues_higher]==27))
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  dir.create(fig,recursive=TRUE,showWarnings=FALSE)
  fwrite(h,file.path(dest,"histogram.csv"))
  fwrite(x,file.path(dest,"expression_halves.csv"))
  print(x[max_zero %in% c(1,0)])
  render(h,x)
}
