# Plot on a 10 x 7.75 inch device. Inputs are percentage differences in
# reported counts. The threshold axis uses discrete labels for readability.
plot_segdup_gain <- function(gain,tissues,colors=c("#65788B","#007B72")) {
  ink <- "#17344A"
  quiet <- "#50677A"
  rule <- "#DBE5EB"
  old <- par(no.readonly=TRUE)
  on.exit(par(old))
  par(mar=rep(0,4),family="sans",xaxs="i",yaxs="i",fg=ink,col=ink)
  plot.new()
  plot.window(c(0,100),c(0,100))
  label <- function(x,y,s,size=.9,bold=FALSE,col=ink,adj=0) {
    n <- max(length(x),length(y),length(s))
    text(rep_len(x,n),rep_len(y,n),s,cex=size,font=if(bold) 2 else 1,col=col,adj=c(adj,.5))
  }
  label(2,96,"High-purity credible sets after excluding segmental duplications",1.54,TRUE)
  label(2,91.6,"Percent change in Slider CS counts relative to additive SuSiE in the same analysis",1.02,col=quiet)
  points(c(2.6,23.7),c(87,87),pch=c(21,16),bg="white",col=colors,cex=1.17,lwd=1.55)
  label(4.1,87,"Original CSs",.95)
  label(25.2,87,"CSs with no member in a segmental duplication",.95)
  segments(2,84.2,98,84.2,col=rule,lwd=1.1)
  threshold <- function(k,title,top) {
    d <- gain[gain$prior==k,]
    label(2,top,title,1.05,TRUE)
    y <- function(p) top-25+(p-6)*1.8
    x <- seq(7,40,length.out=nrow(d))
    ticks <- seq(6,16,2)
    segments(6,y(ticks),41,y(ticks),col=rule)
    label(5,y(ticks),paste0(ticks,"%"),.78,col=quiet,adj=1)
    label(x,top-27.8,sprintf("%.2f",d$purity_gt),.8,col=quiet,adj=.5)
    for (i in 1:2) {
      p <- if (i==1) d$before_pct else d$after_pct
      xi <- x+if (i==1) -.23 else .23
      lines(xi,y(p),col=colors[i],lwd=1.65,lty=if(i==1) 2 else 1)
      points(xi,y(p),col=colors[i],pch=if(i==1)21 else 16,bg="white",cex=.93,lwd=1.3)
      label(42,y(tail(p,1)),sprintf("%.1f%%",tail(p,1)),.8,TRUE,colors[i])
    }
  }
  threshold("npmle","a    NPMLE prior",80.5)
  threshold("unimodal","b    Unimodal prior",46.5)
  label(23.5,14.8,"Minimum absolute correlation cutoff",.91,adj=.5)
  segments(49,13,49,81,col=rule)
  label(51,80.5,"c    NPMLE by tissue at purity > 0.50",1.05,TRUE)
  d <- tissues[tissues$prior=="npmle",]
  d <- d[order(-d$after_pct),]
  y <- seq(74.3,18.5,length.out=nrow(d))
  x <- function(p) 68+p*.49
  ticks <- seq(0,50,10)
  segments(x(ticks),17.2,x(ticks),75.6,col=rule)
  label(x(ticks),14.8,paste0(ticks,"%"),.78,col=quiet,adj=.5)
  label(97.8,77.5,"Filtered",.75,TRUE,quiet,1)
  label(66.7,y,d$tissue,.80,adj=1)
  segments(x(d$before_pct),y+.23,x(d$after_pct),y-.23,col="#92A6B3",lwd=1.2)
  points(x(d$before_pct),y+.23,col=colors[1],pch=21,bg="white",lwd=1.2,cex=.86)
  points(x(d$after_pct),y-.23,col=colors[2],pch=16,cex=.86)
  label(97.8,y,sprintf("%.1f%%",d$after_pct),.79,TRUE,colors[2],1)
  segments(2,11,98,11,col=rule)
  label(2,7.6,"The filter removes an entire credible set if any member SNP falls in a GRCh38 segmental duplication.",.92,col=quiet)
  label(2,4.3,"The original fits and purity values are unchanged. Each comparison uses its own retained additive count as the denominator.",.89,col=quiet)
}
