# Figure 3. All positions in a 510 x 443 point frame.
plot_gtex_cases <- function(a, b, cset) {
  ink <- "#152F42"; grey <- "#475E6C"; grid <- "#DDE6EA"
  teal <- "#00746E"; plum <- "#895597"; rust <- "#BB5319"
  par(mar=rep(0,4), xaxs="i", yaxs="i", lend="round", family="Arial")
  plot.new()
  plot.window(c(0,510), c(0,443))
  txt <- function(x,y,s,size=8.4,col=ink,bold=FALSE,align=0)
    text(rep_len(x,max(length(x),length(y))),rep_len(y,max(length(x),length(y))),s,adj=c(align,.5),cex=size/12,col=col,font=if(bold) 2 else 1)
  title_line <- function(y,letter,heading) {
    txt(2,y,letter,12,ink,TRUE)
    txt(21,y,heading,10.2,ink,TRUE)
  }
  fmt <- function(x) ifelse(x < .001,"<0.001",sprintf("%.3f",x))
  axis_delta <- function(xfun,top,base,ticks) {
    for (v in ticks) {
      x <- xfun(v)
      segments(x,base,x,top,col=if(v==0)grey else grid,lty=if(v==0)2 else 1,lwd=0.85)
      txt(x,base-8,if(v==0)"0" else format(v,trim=TRUE),7.5,grey,align=.5)
    }
  }
  estimate <- function(z,y,xfun,col,shape=21) {
    segments(xfun(z$delta_lo),y,xfun(z$delta_hi),y,col=col,lwd=1.45)
    points(xfun(z$delta_mean),y,pch=shape,cex=.81,bg=col,col="white",lwd=.6)
  }
  # a. Both priors, ranked by the estimated NPMLE posterior mean.
  title_line(432,"a","L1TD1    Shared lead variant across nine tissues")
  points(c(371,435),c(432,432),pch=c(21,23),col=c(teal,plum),bg=c(teal,plum),cex=.69)
  txt(c(379,443),432,c("NPMLE","Unimodal"),8)
  xa <- function(v) 241+v*186
  txt(21,412,"Tissue",8,grey,TRUE)
  txt(134,412,"Donors (0 / 1 / 2)",8,grey,TRUE,.5)
  txt(276,412,expression(paste("Posterior mean ",delta," (95% interval)")),8.5,grey,align=.5)
  txt(c(407,475),412,c("NPMLE lfsr","Unimodal lfsr"),8,grey,TRUE,.5)
  z <- subset(a,method=="npmle")
  z <- z[order(-z$delta_mean),]
  u <- subset(a,method=="unimodal")
  u <- u[match(z$tissue,u$tissue),]
  y <- seq(393,233,by=-20)
  segments(20,y+10,505,y+10,col=grid,lwd=.65)
  axis_delta(xa,402,223,c(-.25,0,.25,.50))
  txt(21,y,z$tissue)
  txt(134,y,sprintf("%d / %d / %d",z$n0,z$n1,z$n2),8,align=.5)
  estimate(z,y+2.9,xa,teal)
  estimate(u,y-2.9,xa,plum,23)
  txt(407,y,fmt(z$lfsr),8.5,ifelse(z$lfsr<.05,teal,grey),align=.5)
  txt(475,y,fmt(u$lfsr),8.5,ifelse(u$lfsr<.05,plum,grey),align=.5)

  # b. Singleton sets in skin. Evidence for an effect and for its sign are distinct.
  title_line(194,"b","TSKS    Two signals in skin separated by 319 bp")
  xb <- xa
  txt(21,175,"Slider set",8,grey,TRUE)
  txt(135,175,"Position (chr19)",8,grey,TRUE,.5)
  txt(276,175,expression(paste("Posterior mean ",delta)),8.5,grey,align=.5)
  txt(c(407,475),175,c("LBF","lfsr"),8,grey,TRUE,.5)
  y <- c(155,137)
  segments(20,y+9,505,y+9,col=grid,lwd=.65)
  axis_delta(xb,163,128,c(-.25,0,.25,.5))
  txt(21,y,c("Matched","Additional"))
  txt(135,y,c("49,762,292","49,761,973"),align=.5)
  estimate(b,y,xb,c(teal,rust))
  txt(407,y,sprintf("%.2f",b$component_lbf),align=.5)
  txt(475,y,fmt(b$lfsr),align=.5)

  # c. Same lead, same fitting window, different CS size and purity.
  title_line(99,"c","MYLK4    A smaller set passes the purity filter in lung")
  xc <- function(v) 193+v*163
  txt(21,80,"Model",8,grey,TRUE)
  txt(135,80,"SNPs in set",8,grey,TRUE,.5)
  txt(275,80,"Minimum absolute correlation",8,grey,TRUE,.5)
  txt(c(407,475),80,c("LBF","Purity"),8,grey,TRUE,.5)
  y <- c(60,40)
  segments(20,y+10,505,y+10,col=grid,lwd=.65)
  for (p in seq(0,1,.25)) {
    segments(xc(p),30,xc(p),69,col=if(p==.5)grey else grid,lty=if(p==.5)2 else 1,lwd=.85)
    txt(xc(p),21,format(p,trim=TRUE),7.5,grey,align=.5)
  }
  txt(21,y,c("SuSiE 1.0","SuSiE-slider"))
  txt(135,y,cset$n_snps,align=.5)
  cc <- c(grey,teal)
  segments(xc(0),y,xc(cset$purity),y,col=cc,lwd=1.6)
  points(xc(cset$purity),y,pch=21,cex=.94,col="white",bg=cc,lwd=.6)
  txt(407,y,sprintf("%.2f",cset$component_lbf),align=.5)
  txt(475,y,sprintf("%.3f",cset$purity),align=.5)
}
