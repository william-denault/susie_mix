# First row of the main figure. The two sides share the same order and donor labels.
prior_with_ranking <- function(weights) {
  op <- par(mar=rep(0,4),family="sans",xpd=NA)
  on.exit(par(op))
  canvas <- prior_canvas()
  w <- canvas[1]
  top <- 35
  bottom <- canvas[2]-25
  z <- rank_prior_tails(prior_table(weights))
  row <- subset(weights,method=="npmle")
  row <- row[match(z$tissue,row$tissue),]
  stopifnot(nrow(row)==27L,all(row$donors==z$donors))
  yy <- top + (seq_len(nrow(row))-.5)*(bottom-top)/nrow(row)
  prior_text(4,9,"a",11,bold=TRUE)
  prior_text(19,9,"Tissue-specific slider priors",9.5,bold=TRUE)
  prior_text(153,8,"Mass (%)",7,bold=TRUE)
  prior_key(196,289,6)
  prior_text(11,25,"Tissue",7,bold=TRUE)
  prior_text(83,25,expression(italic(n)),adj=1)
  prior_text(11,yy,row$tissue,7.3)
  prior_text(83,yy,row$donors,7.1,adj=1,col=prior_grey)
  prior_text(195,25,"NPMLE",7.7,.5,TRUE)
  prior_heat(row,92,299,top,bottom)
  left <- 321
  right <- w-10
  prior_text(left,9,bquote("Prior mass at"~abs(delta)>.(prior_cut)),9,bold=TRUE)
  points(left+5,24,pch=21,col="white",bg=prior_symbols["npmle"],cex=.98,lwd=.5)
  prior_text(left+12,24,"NPMLE",7.3)
  points(left+69,24,pch=24,col=prior_symbols["unimodal"],bg=NA,cex=.82,lwd=.95)
  prior_text(left+76,24,"Unimodal",7.3)
  ticks <- seq(0,10*ceiling(max(z$npmle_pct,z$unimodal_pct)/10),10)
  X <- function(v) left+(right-left)*v/max(ticks)
  dy <- (bottom-top)/nrow(row)
  idx <- seq(2,nrow(row),by=2)
  rect(left,yy[idx]-dy/2,right,yy[idx]+dy/2,border=NA,col="#F1F6F8")
  segments(X(ticks),top,X(ticks),bottom,col=prior_rule,lwd=.8)
  segments(X(5),top,X(5),bottom,col=prior_grey,lty="33",lwd=.95)
  segments(X(z$npmle_pct),yy-1,X(z$unimodal_pct),yy+1,col="#9FB1BD",lwd=1.15)
  points(X(z$npmle_pct),yy-1,pch=21,col="white",bg=prior_symbols["npmle"],cex=.88,lwd=.55)
  points(X(z$unimodal_pct),yy+1,pch=24,col=prior_symbols["unimodal"],bg=NA,cex=.76,lwd=.95)
  segments(left,bottom,right,bottom,col=prior_grey,lwd=.7)
  ticks <- sort(c(ticks,5))
  prior_text(X(ticks),bottom+8,ticks,7,.5,col=prior_grey)
  prior_text(mean(c(left,right)),bottom+19,"Prior mass (%)",8,.5)
}

plot_overview <- function(weights,bins) {
  layout(rbind(c(1,1),c(2,3),c(4,5),c(6,7)),heights=c(3.88,2.3,2.32,2.72))
  par(cex=1,family="sans",mar=c(3,3,1.65,1))
  prior_with_ranking(weights)
  plot_gtex_design()
  panel_title("b","Fine-mapping gene expression")
  plot_agreement_counts()
  panel_title("c","Credible sets per gene and tissue")
  plot_agreement_enrichment()
  panel_title("d","Non-additivity by credible set group")
  plot_expression_panel(bins,unit="per_CS",cutoff="n05",top_margin=2.18)
  panel_title("e","Expression and calls at lfsr < 0.05")
  plot_sharing_panel(top_margin=2.18)
  panel_title("f","Slider estimates at shared leads")
  plot_shared_signs()
  panel_title("g","Leads called in at least 10 tissues")
}
plot_counts <- function() {
  par(mfrow=c(2,2),oma=c(.3,.5,.6,.5),cex=1)
  titles <- c("Gene-tissue counts, NPMLE","Gene-tissue counts, unimodal",
              "Jaccard index, NPMLE","Jaccard index, unimodal")
  for(i in 1:4) {
    method <- rep(c("npmle","unimodal"),2)[i]
    if(i<=2) plot_agreement_counts(method) else plot_agreement_jaccard(method)
    text(grconvertX(.028,"nfc","user"),grconvertY(.956,"nfc","user"),
         letters[i],font=2,adj=0,cex=1.2,xpd=NA,col=agreement_ink)
    text(grconvertX(.09,"nfc","user"),grconvertY(.956,"nfc","user"),
         titles[i],font=2,adj=0,cex=1,xpd=NA,col=agreement_ink)
  }
}

plot_histograms <- function(h) {
  par(mfrow=c(2,2),cex=1,family="sans",mar=c(3.35,3.75,1.98,.85),
      oma=c(.25,0,1.75,0),xaxs="i",yaxs="i",las=1,mgp=c(2,.48,0),
      col.axis=grey,fg=ink,col=ink,cex.axis=.85,tcl=-.22)
  i <- 0
  ticks <- list(new=seq(0,50,10),precursor=seq(0,25,5))
  for (g in names(ticks)) for (v in names(priors)) {
    i <- i+1
    d <- h[h$group==g & h$method==v,]
    stopifnot(sum(d$n)==c(153,134,1277,1275)[i], abs(sum(d$pct)-100)<1e-6)
    hist_panel(d,letters[i],paste(if(g=="new") "New sets" else "Low-purity overlap",
                                     priors[v],sep="  /  "),ticks[[g]])
  }
  par(fig=c(0,1,0,1),oma=rep(0,4),mar=rep(0,4),new=TRUE)
  plot.new()
  plot.window(c(0,1),c(0,1))
  legend(.5,.98,xjust=.5,yjust=.5,legend=c("CS lfsr < 0.05","CS lfsr \u2265 0.05"),
         fill=cols[1:2],border=NA,horiz=TRUE,bty="n",cex=.91)
}
