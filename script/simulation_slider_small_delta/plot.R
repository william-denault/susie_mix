# Four-panel overview of the common-magnitude scenarios, pooling K and PVE.
# The heterogeneous scenarios appear separately in the numerical tables.
sd_plot <- function(pooled, detection, file) {
  d <- subset(pooled, purity_gt==.5 & scenario!="mixed")
  d$x <- as.numeric(d$scenario)
  ticks <- sort(unique(d$x))
  methods <- intersect(c("additive","slider","mix"),d$method)
  cols <- c(additive="#335D96",slider="#008477",mix="#BD5424")[methods]
  labels <- c(additive="SuSiE 1.0",slider="Slider",mix="SuSiE-MIX")[methods]
  offsets <- (seq_along(methods)-mean(seq_along(methods)))*.009
  ink <- "#142D41"
  grid <- "#DFE7EA"
  pdf(file,width=9,height=7.4,pointsize=10,useDingbats=FALSE)
  on.exit(dev.off())
  par(mfrow=c(2,2),mar=c(4.2,4.5,3.1,1.2),oma=c(0,0,2.5,0),las=1,fg=ink,
      col.axis=ink,col.main=ink,col.lab=ink,tcl=-.22,mgp=c(2.4,.58,0),cex=1)
  frame <- function(title,ylab,lim,ref=NULL) {
    plot.new()
    plot.window(range(ticks)+c(-.035,.035),lim,xaxs="i",yaxs="i")
    h <- pretty(lim,n=5)
    h <- h[h>=lim[1] & h<=lim[2]]
    abline(h=h,col=grid)
    if (!is.null(ref)) abline(h=ref,lty=2,col=ink)
    axis(1,ticks,labels=FALSE)
    labs <- sprintf("%.2f",ticks)
    if (max(ticks)>.5) labs <- sub("^0","",labs)
    line <- rep(.58,length(ticks))
    if(length(ticks)>1L && diff(ticks[1:2])<1.08*strwidth(labs[1],cex=.86)) line[2] <- 1.36
    mtext(labs,side=1,at=ticks,line=line,cex=.85)
    axis(2,h,cex.axis=.86)
    title(main=title,adj=0,cex.main=1.1,line=1)
    mtext("Absolute value of true delta",side=1,line=2.2,cex=.91)
    mtext(ylab,side=2,line=2.8,las=0,cex=.91)
    box(bty="l")
  }
  pct_lim <- function(extent, minimum_span=5) {
    limits <- range(extent,finite=TRUE)
    pad <- max(minimum_span-diff(limits),0)/2+.09*max(diff(limits),minimum_span)
    c(max(-1,limits[1]-pad),min(101,limits[2]+pad))
  }
  for (key in c("power","coverage","gain")) {
    q <- subset(d,metric==if(key=="coverage") "coverage" else "power")
    diff <- key=="gain"
    if (diff) q <- subset(q,method!="additive")
    q$mid <- 100*if(diff) q$diff_estimate else q$estimate
    q$l <- 100*if(diff) q$diff_lo else pmax(0,q$lo)
    q$h <- 100*if(diff) q$diff_hi else pmin(1,q$hi)
    v <- c(q$mid,q$l,q$h)
    lim <- if(diff) c(-1.14,1.14)*max(abs(v),.5,na.rm=TRUE) else
      if (!any(is.finite(v))) c(0,101) else pct_lim(c(v,if(key=="coverage")95))
    frame(switch(key,power="a   Fine-mapping power",coverage="b   Coverage of 95% credible sets",
                 gain="c   Paired gain over additive SuSiE"),
          switch(key,power="Causal SNPs in a set (%)",coverage="Sets with a causal SNP (%)",
                 gain="Power difference (percentage points)"),lim,
          if(diff) 0 else if(key=="coverage") 95 else NULL)
    for (m in unique(q$method)) {
      j <- match(m,methods)
      z <- q[q$method==m,]
      z <- z[order(z$x),]
      x <- z$x + offsets[j]
      lines(x,z$mid,col=cols[j],lwd=1.3)
      segments(x,z$l,x,z$h,col=cols[j],lwd=1.3)
      points(x,z$mid,pch=15+j,cex=1,col=cols[j])
    }
    if (!any(is.finite(v))) text(mean(ticks),50,"No sets reported",col=ink)
  }
  t <- subset(detection,architecture=="common")
  frame("d   Detection of non-additivity","All causal SNPs (%)",c(-2,103))
  for (i in 1:2) {
    a <- t[t$lfsr_lt==c(.05,.10)[i],]
    a <- a[order(a$magnitude),]
    lines(a$magnitude,a$cs_detected_pct,type="b",pch=c(16,1)[i],col=cols["slider"],lty=i,lwd=1.6)
  }
  legend("topleft",c("CS lfsr < 0.05","CS lfsr < 0.10"),pch=c(16,1),lty=1:2,
         col=cols["slider"],bty="n",cex=.87)
  par(fig=c(0,1,0,1),oma=rep(0,4),mar=rep(0,4),new=TRUE)
  plot.new()
  legend("top",labels,horiz=TRUE,bty="n",col=cols,pch=15+seq_along(methods),lwd=1.6,cex=1)
  if (grepl("_test/",file,fixed=TRUE) || grepl("_pilot/",file,fixed=TRUE))
    legend("topleft",legend=if (grepl("_test/",file,fixed=TRUE)) "Synthetic test" else "RCC pilot",
           bty="n",text.col=ink,cex=.9,text.font=2)
}
