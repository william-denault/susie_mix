# Caller opens the graphics device. The input has one row per arm and cutoff.
plot_purity_gain <- function(d,
    colors=c(mix="#B94813",slider="#007765"),
    labels=c("SuSiE-MIX","Slider"), ylim=NULL, footer=NULL) {
  x <- sort(unique(d$purity_gt))
  stopifnot(all(c("method","purity_gt","gain_pp","lo95_pp","hi95_pp") %in% names(d)),
            all(names(colors) %in% d$method))
  if (is.null(ylim)) ylim <- range(pretty(c(0,d$lo95_pp,d$hi95_pp),6))
  old <- par(mar=c(5.7,5.4,3.9,1.4),mgp=c(2.6,.72,0),las=1,
             col.axis="#294354",col.lab="#17354A",fg="#294354",tcl=-.24)
  on.exit(par(old))
  plot(range(x)+c(-.02,.02),ylim,type="n",axes=FALSE,xaxs="i",yaxs="i",
       xlab="Minimum absolute correlation required",
       ylab="Power gain over additive SuSiE (percentage points)")
  at <- pretty(ylim,6)
  abline(h=at,col="#DFE8EC")
  abline(h=0,col="#455F71",lty=2,lwd=1.3)
  axis(2,at=at)
  axis(1,at=x,labels=sprintf("%.2f",x),cex.axis=.9)
  for (i in seq_along(colors)) {
    b <- d[d$method==names(colors)[i],]
    stopifnot(!anyDuplicated(b$purity_gt),setequal(b$purity_gt,x))
    b <- b[match(x,b$purity_gt),]
    at <- x+(i-1.5)*.006
    segments(at,b$lo95_pp,at,b$hi95_pp,lwd=1.8,col=colors[i])
    lines(at,b$gain_pp,type="o",col=colors[i],pch=c(16,17)[i],lwd=2.2,cex=1.1)
  }
  legend("bottomleft",legend=labels,col=colors,pch=c(16,17),lwd=2.2,x.intersp=1.3,
         horiz=TRUE,bty="n",text.col="#17354A",inset=.012)
  mtext("Power across purity thresholds",side=3,adj=0,line=2.1,font=2,cex=1.25,col="#17354A")
  mtext("Uniform priors  /  49,600 simulated phenotypes  /  Paired 95% intervals",
        side=3,adj=0,line=.6,cex=.92,col="#365467")
  if (!is.null(footer)) mtext(footer,side=1,line=4.45,adj=0,col="#476070",cex=.78)
}
