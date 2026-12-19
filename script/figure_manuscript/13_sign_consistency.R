#!/usr/bin/env Rscript
# From the susie_mix root, Rscript --vanilla script/figure_manuscript/13_sign_consistency.R
source("script/analysis/slider_sign_consistency.R")

plot_sign_consistency <- function(s,prior,out) {
  # Each non-additive row has both signs of true beta and delta in equal numbers.
  v <- s$association
  p <- s$paired
  x <- v[v$prior==prior & v$arm=="gtex" & v$cutoff %in% c(.10,.50),]
  x <- x[order(x$cutoff,x$abs_delta),]
  key <- function(d) paste(d$prior,d$abs_delta,d$cutoff)
  p <- p[match(key(x),key(p)),]
  raw <- v[v$arm=="raw",]
  raw <- raw[match(key(x),key(raw)),]
  stopifnot(nrow(x)==8,!anyNA(p$cutoff),!anyNA(raw$cutoff))
  base <- "#122F40"
  grey <- "#536E7B"
  teal <- "#026E76"
  rust <- "#BC491E"
  grid <- "#D7E4E9"
  file <- file.path(out,paste0("sign_consistency_",prior,".png"))
  png(file,width=10.4,height=7.7,units="in",res=175,pointsize=10,type="cairo")
  on.exit(dev.off())
  par(mar=rep(0,4),xaxs="i",yaxs="i",xpd=NA,family="sans")
  plot.new()
  plot.window(c(0,104),c(0,77))
  tx <- function(x,y,label,cex=.95,col=base,adj=0,bold=FALSE) {
    text(x,y,label,cex=cex,adj=c(adj,.5),font=if(bold)2 else 1,col=col)
  }
  label <- if(prior=="unimodal") "Unimodal" else "NPMLE"
  tx(2,73.7,"When is a negative slider paired with a negative effect?",1.46,bold=TRUE)
  tx(102,73.7,paste(label,"prior"),1.1,teal,1,TRUE)
  tx(2,70.4,"Blood Vessel simulation    /    450 donors    /    100 replicates per setting    /    all five effect sizes",.94,grey)
  tx(2,65.8,"a    Negative effect estimates among selected trials",1.13,bold=TRUE)
  tx(2,62.5,expression("Percentage with "*hat(beta)<0),.93,grey)
  points(c(42,68),c(62.4,62.4),pch=c(16,17),col=c(rust,teal),cex=1.08)
  tx(43.5,62.5,expression("Negative "*hat(delta)),.94)
  tx(69.5,62.5,expression("Positive "*hat(delta)),.94)
  y <- 53.4-2.61*(0:7)-1.2*(0:7>=4)
  tx(2,57.4,"lfsr",.9,bold=TRUE)
  tx(10.8,57.4,expression("True "*abs(delta)),.9)
  for (i in c(1,5)) tx(2,y[i],sprintf("< %.2f",x$cutoff[i]),.92,bold=TRUE)
  tx(15.4,y,sprintf("%.2f",x$abs_delta),.91,grey,1)
  segments(2,mean(y[4:5]),102,mean(y[4:5]),col=grid)
  for (j in 1:2) {
    a <- if(j==1) raw else x
    left <- c(20,63)[j]
    tx(left,58.6,c("Unranked control","GTEx normalization")[j],1.01,bold=TRUE)
    X <- function(a) left+.242*a
    ticks <- seq(0,100,25)
    segments(X(ticks),min(y)-1,X(ticks),max(y)+1,col=grid)
    tx(X(ticks),56.1,ticks,.82,grey,.5)
    A <- a$pct_beta_neg_if_delta_neg
    B <- a$pct_beta_neg_if_delta_pos
    segments(X(A),y,X(B),y,col="#97ADB6",lwd=1.6)
    points(X(A),y,col=rust,pch=16,cex=1.08)
    points(X(B),y,col=teal,pch=17,cex=.87)
    for (k in 1:2) {
      at <- left+c(31,38)[k]
      tx(at,56.1,if(k==1) expression(hat(delta)<0) else expression(hat(delta)>0),.86,grey,1)
      tx(at,y,sprintf("%.1f%%",if(k==1) A else B),.88,c(rust,teal)[k],1)
    }
  }
  tx(2,29.4,"b    Do both estimates stay negative on unranked counts?",1.13,bold=TRUE)
  tx(2,26.5,"Start with the negative-negative pairs selected after normalization. Check the unranked signs without reapplying the cutoff.",.90,grey)
  for (j in 1:2) {
    xx <- c(2,54)[j]+c(0,15,29,43)
    ix <- (1:4)+4*(j-1)
    yy <- 17.2-2.55*(0:3)
    tx(xx[1],23.2,sprintf("Slider lfsr < %.2f",x$cutoff[ix[1]]),1.0,bold=TRUE)
    tx(xx[1],20.0,expression("True "*abs(delta)),.87,grey)
    tx(xx[-1],20.0,c("Pairs","Same sample","Other samples"),.87,grey,1)
    segments(xx[1],18.7,xx[4],18.7,col=grid)
    tx(xx[1],yy,sprintf("%.2f",x$abs_delta[ix]))
    tx(xx[2],yy,p$gtex_nn[ix],.95,base,1)
    tx(xx[3],yy,sprintf("%.1f%%",p$pct_nn_same_draw[ix]),.95,base,1)
    tx(xx[4],yy,sprintf("%.1f%%",p$pct_nn_other_draw[ix]),.95,teal,1,TRUE)
  }
  tx(2,6.2,"Other samples are the 99 remaining replicates with the same true signed effect and slider. Each selected pair gets equal weight.",.88,grey)
  tx(2,3.6,"At true slider zero, any apparent non-additivity arises under additive count means. A cutoff of 0.50 gives a permissive sensitivity analysis.",.88,grey)
  invisible(file)
}

if (sys.nframe()==0L) {
  out <- "output/slider_sign_consistency/simulation"
  s <- simulated_sign_consistency(out=out)
  for (p in c("unimodal","npmle")) plot_sign_consistency(s,p,out)
}
