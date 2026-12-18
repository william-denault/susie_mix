#!/usr/bin/env Rscript
# Figure S41. From the project root use Rscript --vanilla script/figure_manuscript/09_direction_stress.R
# Rebuild the two small input tables with save_stress_inputs() after a new pilot.
stress_tables <- "script/figure_manuscript/data"
stress_panel_dir <- "output/figure_manuscript/direction"

save_stress_inputs <- function(src="output/slider_direction_stress/pilot", path=stress_tables) {
  f <- read.csv(file.path(src,"fits.csv"))
  d <- read.csv(file.path(src,"pooled.csv"))
  l <- read.csv(file.path(src,"leads.csv"))
  # D is measured from the phenotype and genotype before fitting either prior.
  v <- subset(f, prior=="unimodal" & arm %in% c("raw","gtex"))
  v$q <- v$mu1
  v$a <- round(abs(v$mu2-v$mu0)/(2*v$q),6)
  pairs <- split(v,v$id)
  stopifnot(all(abs(v$mu1-(v$mu0+v$mu2)/2)<1e-10),
            all(vapply(pairs,function(r) nrow(r)==2 && length(unique(r$status))==1,logical(1))))
  # Preserve the dependence of the two signs within each replicate.
  group <- function(x) {
    b <- rowsum(cbind(D=ifelse(is.finite(x$D),x$D,0),ok=as.numeric(is.finite(x$D))),x$block)
    n <- sum(b[,"ok"])
    estimate <- sum(b[,"D"])/n
    infl <- (b[,"D"]-estimate*b[,"ok"])/n
    calls <- subset(l,prior=="unimodal" & arm==x$arm[1] & id %in% x$id & lfsr<.05)
    data.frame(x[1,c("arm","a","q")],n=n,blocks=nrow(b),D=estimate,
               mcse=sqrt(nrow(b)/(nrow(b)-1)*sum(infl^2)),calls=nrow(calls))
  }
  z <- do.call(rbind,lapply(split(v,v[c("arm","a","q")],drop=TRUE),group))
  for (arm in c("raw","gtex")) {
    sel <- d[d$prior=="unimodal" & d$arm==arm,]
    q <- z[z$arm==arm,]
    stopifnot(nrow(sel)==1, sum(q$calls)==sel$n_calls, sum(q$n)==sel$n_ok,
              abs(weighted.mean(q$D,q$n)-sel$mean_D)<1e-8)
  }
  dir.create(path,recursive=TRUE,showWarnings=FALSE)
  write.csv(z,file.path(path,"stress_midpoint.csv"),row.names=FALSE)
  write.csv(d[,c("prior","arm","n_ok","n_leads","n_calls","n_same_calls")],
            file.path(path,"stress_calls.csv"),row.names=FALSE)
}

plot_stress_pilot <- function(z,d) {
  ink <- "#132C3D"
  grey <- "#586D7C"
  teal <- "#046B75"
  rust <- "#B44617"
  grid <- "#D8E3E8"
  par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",xpd=NA)
  plot.new()
  plot.window(c(0,72),c(0,64))
  lab <- function(x,y,s,size=8,col=ink,left=.5,bold=FALSE,...)
    text(x,y,s,cex=size/10,col=col,adj=c(left,.5),font=if(bold) 2 else 1,...)
  title <- function(x,y,id,s) {
    lab(x,y,id,11,left=0,bold=TRUE)
    lab(x+2.3,y,s,9.7,left=0,bold=TRUE)
  }
  title(.3,62.5,"a","Heterozygote deviation at the causal SNP before lead selection")
  points(c(11,39),c(59.5,59.5),pch=c(1,16),col=c(grey,rust),cex=.94)
  lab(c(12.3,40.3),59.5,c("Depth and sex adjustment","GTEx normalization"),8.5,left=0)
  y <- function(t) 39.5+52*t
  ticks <- c(0,.1,.2,.3)
  lab(1.2,46.5,"Deviation from midpoint (SD)",8.2,srt=90)
  for (i in 1:2) {
    effect <- c(.4,.8)[i]
    at <- c(11.7,22.4,33.1)+33*(i-1)
    lab(at[2],57.1,paste0("Relative effect  a = ",effect),8.4,bold=TRUE)
    segments(min(at)-4,y(ticks),max(at)+4,y(ticks),col=c(grey,grid,grid,grid),
             lty=c(2,1,1,1))
    if (i==1) lab(min(at)-4.8,y(ticks),sprintf("%.1f",ticks),7.7,grey,1)
    for (arm in c("raw","gtex")) {
      u <- z[z$a==effect & z$arm==arm,]
      u <- u[match(c(.05,2,40),u$q),]
      raw <- arm=="raw"
      col <- if(raw) grey else rust
      xx <- at+if(raw) -.85 else .85
      lo <- y(u$D-2*u$mcse)
      hi <- y(u$D+2*u$mcse)
      segments(xx,lo,xx,hi,col=col,lwd=1.15)
      for (h in list(lo,hi)) segments(xx-.36,h,xx+.36,h,col=col,lwd=1.1)
      points(xx,y(u$D),pch=21,col=col,bg=if(raw)"white" else col,cex=.96,lwd=1.2)
    }
    lab(at,35.8,c("0.05","2","40"),8.2)
  }
  lab(38.7,33.5,"Expected heterozygote count at mean library size",8.4)

  title(.3,29.9,"b","Leads meeting the lfsr threshold")
  title(41,29.9,"c","Matching signs among calls")
  arms <- c("raw","rank1","gtex","tie_safe","gaussian")
  d <- d[order(d$prior,match(d$arm,arms)),]
  yy <- 24.4-1.95*rep(0:4,2)-12*(d$prior=="unimodal")
  lab(.3,c(26.7,14.7),c("NPMLE","Unimodal"),8.6,bold=TRUE,left=0)
  labels <- c("Unranked","One rank transform","GTEx normalization","Ties preserved","Gaussian")
  lab(.3,yy,rep(labels,2),8,left=0)
  for (i in 1:2) {
    x <- if(i==1) function(t) 15+.78*t else function(t) 42+.19*t
    ticks <- if(i==1) seq(0,25,5) else seq(0,100,25)
    num <- if(i==1) d$n_calls else d$n_same_calls
    den <- if(i==1) d$n_leads else d$n_calls
    segments(x(ticks),4,x(ticks),25.3,col=grid)
    segments(x(0),yy,x(max(ticks)),yy,col=grid)
    lab(x(ticks),2.8,ticks,7.8,grey)
    lab(x(mean(ticks)),.9,"Percent",8.3)
    cols <- ifelse(d$arm=="gtex",rust,teal)
    points(x(100*num/den),yy,col=cols,pch=16,cex=1)
    lab(c(40,70.8)[i],26.7,c("Calls / leads","Same / calls")[i],7.8,left=1,bold=TRUE)
    lab(c(40,70.8)[i],yy,paste0(num,"/",den),7.9,cols,1)
  }
}

build_stress_pilot <- function(path=stress_tables,out=stress_panel_dir) {
  z <- read.csv(file.path(path,"stress_midpoint.csv"))
  d <- read.csv(file.path(path,"stress_calls.csv"))
  stopifnot(nrow(z)==12,all(z$blocks==25),nrow(d)==10,
            sum(z$n)==2390,all(d$n_same_calls<=d$n_calls),
            all(d$n_calls/d$n_leads<=.25),all(d$n_calls>0))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  cairo_pdf(file.path(out,"direction_stress.pdf"),width=7.2,height=6.4,pointsize=10)
  tryCatch(plot_stress_pilot(z,d),finally=dev.off())
  invisible(z)
}
if (sys.nframe()==0L) build_stress_pilot()
