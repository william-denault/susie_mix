#!/usr/bin/env Rscript
# Figure S41. From the project root use Rscript --vanilla script/figure_manuscript/09_direction_stress.R
# Rebuild the aggregates with save_stress_inputs() and save_stress_example().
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

# Replay only the phenotype draws for q = 40, a = 0.8. No Slider fits.
# Require identical genotype-class counts and deviations to the archived pilot.
save_stress_example <- function(src="output/slider_direction_stress/pilot", path=stress_tables,
                                seed=241201L) {
  source("script/sim/slider_direction_stress.R", local=TRUE)
  engine <- stress_engine()
  s <- engine$spe_settings()
  s$L <- 1L
  design <- read.csv(file.path(src,"design.csv"))
  f <- read.csv(file.path(src,"fits.csv"))
  f <- subset(f, prior=="unimodal" & arm %in% c("raw","gtex") &
                  mu1==40 & abs(abs(mu2-mu0)-64)<1e-8)
  stopifnot(nrow(f)==400L, !anyDuplicated(f[c("id","arm")]))
  rows <- list()
  for (b in unique(f$block)) for (i in which(design$reads==40 & design$effect==.8)) {
    set.seed(seed+10000L*b+i)
    a <- design[i,]
    n <- unique(f$n[f$tissue==a$tissue])
    draw <- stress_draw(a,n,24L,engine,s)
    g <- draw$X[,"causal"]
    for (sign in c(-1,1)) {
      r <- stress_responses(draw,a,sign,engine)
      for (arm in c("raw","gtex")) {
        u <- f[f$id==paste(b,i,sign,sep="_") & f$arm==arm,]
        y <- r$y[[arm]]
        stopifnot(nrow(u)==1, u$n2==sum(g==2), abs(stress_D(y,g)-u$D)<1e-8)
        # Orient AA as the homozygote with lower expected counts before averaging.
        m <- vapply(0:2,function(j) mean(y[g==j]),numeric(1))/sd(y)
        if (sign<0) m <- rev(m)
        m <- m-mean(m[c(1,3)])
        rows[[length(rows)+1L]] <- data.frame(arm,AA=m[1],AB=m[2],BB=m[3])
      }
    }
  }
  out <- aggregate(cbind(AA,AB,BB)~arm,do.call(rbind,rows),mean)
  ans <- rbind(data.frame(arm="truth",AA=8,AB=40,BB=72),out)
  write.csv(ans,file.path(path,"stress_example.csv"),row.names=FALSE)
  invisible(ans)
}

# The top row uses the same 200 phenotypes before selection. The lower panels
# use every setting in the regional pilot, with different denominators.
plot_stress_pilot <- function(example, calls) {
  ink <- "#132C3D"
  grey <- "#516B7A"
  rust <- "#AE4415"
  teal <- "#046B75"
  grid <- "#D8E3E8"
  par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",xpd=NA)
  plot.new()
  plot.window(c(0,72),c(0,59))
  lab <- function(x,y,s,size=8,col=ink,left=.5,bold=FALSE,...)
    text(x,y,s,cex=size/10,col=col,adj=c(left,.5),font=if(bold) 2 else 1,...)
  title <- function(x,y,id,s) {
    lab(x,y,id,11,left=0,bold=TRUE)
    lab(x+2.3,y,s,9.7,left=0,bold=TRUE)
  }
  title(.3,57.5,"a","How normalization changes the heterozygote mean")
  lab(.4,54.6,"One additive setting, averaged over 200 simulated phenotypes before selecting leads",8.5,grey,0)
  stages <- c("truth","raw","gtex")
  labels <- c("Expected read counts","Unranked expression (SD)","Rank-normalized expression (SD)")
  for (i in seq_along(stages)) {
    x <- 24*(i-1)+c(4,12,20)
    m <- as.numeric(example[example$arm==stages[i],c("AA","AB","BB")])
    midpoint <- mean(m[c(1,3)])
    y <- 40 + (m-midpoint) * if (i==1) 6.4/32 else 5.6
    col <- c(ink,teal,rust)[i]
    lab(x[2],51,labels[i],8.7,bold=TRUE)
    segments(x[1]-2,40,x[3]+2,40,lty=2,col=grey,lwd=1)
    if (i==3) {
      segments(x[2],40,x[2],y[2],lwd=1.6,col=rust)
      points(x[2],40,pch=21,bg="white",col=grey,cex=.8)
    }
    lines(x,y,col=col,lwd=1.7)
    points(x,y,pch=c(15,16,15),col=col,cex=c(.82,1,.82))
    val <- if (i==1) as.character(m) else sprintf("%.2f",m)
    lab(x+c(-.6,-1.4,.1),y+c(1.65,1.85,1.65),val,8.3,col,bold=TRUE)
    lab(x,31.3,c("AA","AB","BB"),8.4)
    shift <- m[2]-midpoint
    desc <- if (i==1) "AB at midpoint" else
      sprintf("AB %.2f SD %s midpoint",abs(shift),if(shift>0) "above" else "below")
    lab(x[2],28.6,desc,8.35,col,bold=TRUE)
  }
  segments(.3,26,71.6,26,col=grid,lwd=1)
  title(.3,23.6,"b","Calls among estimable leads")
  title(36.8,23.6,"c","Matching signs among calls")
  # Two paired bars per prior. Print each fraction beside its percentage.
  d <- subset(calls,arm %in% c("raw","gtex"))
  d <- d[order(d$prior, d$arm=="gtex"),]
  stopifnot(identical(as.character(d$arm),rep(c("raw","gtex"),2)))
  yy <- c(18,15.1,9.2,6.3)
  for (i in 1:2) {
    offset <- (i-1)*36.5
    num <- if(i==1) d$n_calls else d$n_same_calls
    den <- if(i==1) d$n_leads else d$n_calls
    pct <- 100*num/den
    ticks <- if(i==1) seq(0,20,5) else seq(0,100,25)
    X <- function(p) offset+10+14*p/max(ticks)
    cols <- ifelse(d$arm=="raw",teal,rust)
    segments(X(ticks),4.5,X(ticks),19.5,col=grid)
    lab(offset+.4,c(20.5,11.7),c("NPMLE","Unimodal"),8.6,left=0,bold=TRUE)
    lab(offset+.4,yy,rep(c("Unranked","Normalized"),2),7.9,left=0)
    rect(X(0),yy-.63,X(pct),yy+.63,col=cols,border=NA)
    lab(offset+35,yy,sprintf("%.1f%%  (%d/%d)",pct,num,den),7.8,cols,1)
    lab(X(ticks),3.2,ticks,7.9,grey)
    lab(X(max(ticks)/2),1,"Percent",8.2)
  }
}

build_stress_pilot <- function(path=stress_tables,out=stress_panel_dir) {
  z <- read.csv(file.path(path,"stress_midpoint.csv"))
  d <- read.csv(file.path(path,"stress_calls.csv"))
  e <- read.csv(file.path(path,"stress_example.csv"))
  q <- subset(z,a==.8 & q==40)
  stopifnot(nrow(z)==12,all(z$blocks==25),nrow(d)==10,
            sum(z$n)==2390,all(d$n_same_calls<=d$n_calls),
            all(d$n_calls/d$n_leads<=.25),all(d$n_calls>0),
            all(q$n==200), max(abs(e$AB[match(q$arm,e$arm)]-q$D))<1e-8)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  cairo_pdf(file.path(out,"direction_stress.pdf"),width=7.2,height=5.9,pointsize=10)
  tryCatch(plot_stress_pilot(e,d),finally=dev.off())
  invisible(z)
}
if (sys.nframe()==0L) build_stress_pilot()
