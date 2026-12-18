#!/usr/bin/env Rscript
# Source from the susie_mix root and pass one row per attempted fit.
#   source("script/figure_manuscript/10_single_snp_direction.R")
#   plot_single_snp(trials, "output/single_snp")
# A call uses the simulation's precomputed flag and reported lfsr threshold.
# Both curves use every trial, including those without a credible set.
# Each nonzero |delta| gets its own plot with the same additive control.
# The original endpoint plot keeps its filename. Partial effects add e.g. _delta0.25.

plot_single_snp <- function(x, out) {
  fields <- c("tissue","q","a","sign","truth","rep","prior","arm","cs",
              "call","bhat","dhat")
  stopifnot(all(fields %in% names(x)))
  x <- as.data.frame(x)
  if(!"cutoff" %in% names(x)) x$cutoff <- .05
  x <- x[x$arm %in% c("raw","gtex") & x$a>0,]
  stopifnot(nrow(x)>0L, !anyNA(x[c("a","sign","tissue","q","prior","call")]),
            all(abs(x$truth)<=1), all(x$sign %in% c(-1,1)),
            all(is.finite(x$bhat[x$call])), all(is.finite(x$dhat[x$call])))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  groups <- split(x,x[c("prior","tissue","q")],drop=TRUE)
  paths <- lapply(groups,function(v) {
    slug <- function(s) gsub("[^[:alnum:]._-]+","_",as.character(s))
    stem <- sprintf("single_snp_%s_%s_q%s",slug(v$prior[1]),slug(v$tissue[1]),slug(v$q[1]))
    magnitudes <- sort(unique(abs(v$truth[v$truth!=0])),decreasing=TRUE)
    if (!length(magnitudes)) magnitudes <- 1
    vapply(magnitudes,function(m) {
      suffix <- if(m==1) "" else paste0("_delta",format(m,scientific=FALSE,decimal.mark="."))
      path <- file.path(out,paste0(stem,suffix,".png"))
      png(path, width=9, height=8.9, units="in", res=200, pointsize=10, type="cairo")
      tryCatch(draw_single_snp(v,m),finally=dev.off())
      path
    },character(1))
  })
  invisible(unlist(paths,use.names=FALSE))
}

draw_single_snp <- function(v,magnitude=1) {
  ink <- "#132C3D"
  grey <- "#50697B"
  grid <- "#D5E1E8"
  colours <- c("#046B75","#B44617")
  arms <- c("raw","gtex")
  arm_names <- c("Depth and sex adjustment","GTEx normalization")
  deltas <- c(magnitude,-magnitude,0)
  modes <- if(magnitude==1) c("Dominant","Recessive","Additive") else
    as.expression(list(bquote(delta==+.(magnitude)),bquote(delta==-.(magnitude)),"Additive"))
  signs <- c(1,-1)
  prior <- if(v$prior[1]=="npmle") "NPMLE" else "Unimodal"
  d <- v[v$a>0 & v$truth %in% deltas,]
  effects <- sort(unique(d$a))
  stopifnot(length(effects)>0L,length(unique(v$cutoff))==1L)
  par(mar=rep(0,4),xaxs="i",yaxs="i",xpd=NA,family="sans")
  plot.new()
  plot.window(c(0,90),c(-4,85))
  lab <- function(x,y,s,size=8.5,col=ink,adj=.5,bold=FALSE,...)
    text(x,y,s,adj=c(adj,.5),cex=size/10,font=if(bold) 2 else 1,col=col,...)
  fraction <- function(n,m) if(m>0) paste0(n,"/",m) else "\u2014"
  percent <- function(n,m) if(m>0) sprintf("%.1f%%",100*n/m) else "\u2014"
  trace <- function(x,y,i) {
    lines(x,y,lwd=1.7,col=colours[i],lty=c(1,2)[i])
    # An open circle and a cross both remain visible at coincident rates.
    points(x,y,pch=c(1,4)[i],cex=c(1,.75)[i],col=colours[i],lwd=1.45)
  }
  title <- if(magnitude==1) "Single-SNP simulations" else "Partial dominance at a single SNP"
  lab(2,82.6,title,14,adj=0,bold=TRUE)
  settings <- c(as.character(v$tissue[1]), if("n" %in% names(v)) paste("n =",v$n[1]),
                paste("q =",v$q[1]), paste(prior,"prior"),
                if("variance_method" %in% names(v)) as.character(v$variance_method[1]))
  lab(88,82.6,paste(settings,collapse="   /   "),9.5,adj=1)
  lab(2,78.9,"a    Slider calls across true effect sizes",11,adj=0,bold=TRUE)
  for(i in 1:2) {
    x <- c(58,74)[i]
    trace(x+c(-1,1),c(78.9,78.9),i)
    lab(x+2.3,78.9,c(expression(beta>0),expression(beta<0))[i],9.5,adj=0)
  }
  # The x-coordinates preserve the actual spacing of simulated effects.
  ticks <- effects
  if(length(ticks)>6L || (length(ticks)>1L && min(diff(ticks)) < .115*diff(range(ticks))))
    ticks <- pretty(c(0,max(effects)),n=5)
  domain <- range(c(ticks,effects))
  for(j in 1:3) {
    left <- 8+(j-1)*28
    X <- function(a) if(diff(domain)==0) rep(left+11,length(a)) else
      left+22*(a-domain[1])/diff(domain)
    lab(left+11,74.8,modes[j],10,bold=TRUE)
    for(k in 1:2) {
      bottom <- c(55.8,34.9)[k]
      Y <- function(p) bottom+.135*p
      yt <- seq(0,100,25)
      segments(left,Y(yt),left+22,Y(yt),col=grid)
      if(j==1) {
        lab(left-.95,Y(yt),yt,8,grey,1)
        lab(2.3,Y(50),"Trials called (%)",9,srt=90)
      }
      lab(left, bottom+15.6,arm_names[k],8.6,grey,0)
      lab(X(ticks),bottom-1.8,as.character(ticks),8,grey)
      for(i in 1:2) {
        t <- d[d$arm==arms[k] & d$truth==deltas[j] & d$sign==signs[i],]
        rate <- vapply(effects,function(a) mean(t$call[t$a==a])*100,numeric(1))
        if(any(is.finite(rate))) trace(X(effects),Y(rate),i)
        else if(i==1 && !any(d$truth==deltas[j] & d$arm==arms[k]))
          lab(left+11,Y(50),"Not simulated",8.5,grey)
      }
    }
  }
  lab(47,30.4,expression("True relative effect size   " * abs(beta)/q),9.6)

  # Compare the truth composition of detected trials with estimated signs.
  lab(2,26.5,"b    Direction among calls, pooled across nonzero effect sizes",11,adj=0,bold=TRUE)
  rows <- c(17.3,14.7,12.1,9.5)
  lab(2,20.3,"True effect",8.8,adj=0,bold=TRUE)
  lab(2,rows,rep(modes[1:2],each=2),8.7,adj=0)
  lab(16.5,rows,rep(c(expression(beta>0),expression(beta<0)),2),8.9,
      rep(colours,2))
  segments(2,c(18.8,13.4,8.1),88,c(18.8,13.4,8.1),col=grid)
  for(k in 1:2) {
    xx <- c(26,38,49)+(k-1)*33.5
    lab(mean(xx),23.2,arm_names[k],9.1,bold=TRUE)
    segments(min(xx)-5,21.9,max(xx)+5,21.9,col=grid)
    lab(xx,20.3,expression("Calls / trials","Correct "*beta*" sign","Correct "*delta*" sign"),8.5,grey)
    z <- d[d$arm==arms[k] & abs(d$truth)==magnitude,]
    for(i in 1:4) {
      r <- z[z$truth==rep(deltas[1:2],each=2)[i] & z$sign==rep(signs,2)[i],]
      h <- r[r$call,]
      lab(xx,rows[i],c(fraction(nrow(h),nrow(r)),
                       percent(sum(sign(h$bhat)==h$sign),nrow(h)),
                       percent(sum(sign(h$dhat)==sign(h$truth)),nrow(h))))
    }
    h <- z[z$call,]
    matched <- function(b,s) percent(sum(b*s>0),length(b))
    lab(mean(xx),6.6,paste(matched(h$sign,h$truth),"true    /   ",
                           matched(h$bhat,h$dhat),"estimated"),8.8,bold=TRUE)
  }
  lab(2,6.6,expression(beta*" and "*delta*" agree"),9.5,adj=0)
  lab(2,3.1,"Additive controls",8.8,adj=0,bold=TRUE)
  for(k in 1:2) {
    z <- d[d$arm==arms[k] & d$truth==0,]
    h <- z[z$call,]
    lab(c(37.7,71.2)[k],3.1,paste(fraction(nrow(h),nrow(z)),"called,",
        fraction(sum(h$bhat*h$dhat>0),nrow(h)),"signs agree"),8.8)
  }
  lab(2,-.1,paste0("Calls require a credible set and slider lfsr below ",v$cutoff[1],
                   ". Rates in panel a include all trials at each effect size."),8.5,grey,0)
  lab(2,-2.2,"The additive controls have true slider zero. Sign agreement in this row refers to the estimated signs among calls.",8.5,grey,0)
}
