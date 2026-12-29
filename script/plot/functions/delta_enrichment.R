# Forest panels for the GTEx sign and recurrence analyses. Load enrichment_report/figures.R first.
de_panel <- function(d, y, title, labels, denominator, zero=TRUE) {
  n <- nrow(d)
  stopifnot(n>0,n==length(labels),all(is.finite(d$estimate_pp)))
  er_txt(46,y,title,20,ink,TRUE,maxw=1120)
  er_box(44,y+20,1216,y+54,"#EAF1F4")
  er_txt(56,y+37,"Group",15,muted,TRUE)
  er_txt(525,y+37,"Estimate in percentage points",15,muted,TRUE,.5)
  er_txt(902,y+37,"Estimate   [95% interval]",15,muted,TRUE,.5)
  er_txt(1131,y+37,denominator,15,muted,TRUE,.5)
  ticks <- er_ticks(c(d$low_pp,d$estimate_pp,d$high_pp),n=5)
  pos <- function(v) er_map(v,ticks,307,743)
  hei <- min(53,192/n)
  ys <- y+54+hei*(seq_len(n)-.5)
  finish <- y+54+n*hei
  for (i in seq_len(n)) if(i%%2==0) er_box(44,ys[i]-hei/2,1216,ys[i]+hei/2,"#F6F9FA")
  er_line(pos(ticks),y+54,pos(ticks),finish)
  if (zero) er_line(pos(0),y+54,pos(0),finish,"#8599A7",1.45)
  er_txt(pos(ticks),finish+17,er_axis(ticks),14,muted,align=.5)
  for (i in seq_len(n)) {
    r <- d[i,]
    cc <- switch(r$group,positive=teal,negative="#9B4726",other=muted,ink)
    row <- ys[i]
    er_txt(57,row,labels[i],16,cc,TRUE,maxw=231)
    er_line(pos(r$low_pp),row,pos(r$high_pp),row,cc,2.3)
    points(pos(r$estimate_pp),row,pch=if(r$group=="negative") 22 else 21,
           bg=cc,col="white",cex=1.42,lwd=1.2)
    ci <- sprintf("%+.2f   [%+.2f, %+.2f]",r$estimate_pp,r$low_pp,r$high_pp)
    if (!is.finite(r$low_pp)) ci <- sprintf("%+.2f   [unavailable]",r$estimate_pp)
    er_txt(902,row,ci,16,cc,TRUE,.5,260)
    right <- if(is.na(r$reference_units)) er_n(r$units) else paste(er_n(r$units),"/",er_n(r$reference_units))
    er_txt(1131,row,right,15,ink,FALSE,.5,155)
  }
}

de_page <- function(titles,detail,prior,page,footer) {
  par(mar=rep(0,4),xaxs="i",yaxs="i",bg="white",family="sans")
  plot.new()
  plot.window(c(0,1260),c(860,0))
  er_box(0,0,1260,7,teal)
  er_txt(44,36,"GTEx    /    FUNCTIONAL ENRICHMENT",15,teal,TRUE)
  er_txt(1216,36,if (prior=="npmle") "SuSiE-slider   /   NPMLE" else "SuSiE-slider   /   Unimodal",16,muted,TRUE,1)
  er_txt(42,83,titles,31,ink,TRUE,maxw=1170)
  er_txt(44,124,detail,17,muted,maxw=1168)
  er_line(44,778,1216,778)
  er_txt(44,802,footer,15,muted,maxw=1160)
  er_txt(44,832,"Purity > 0.5. Calls require slider lfsr < 0.05. Pointwise 95% intervals use 1,000 block bootstrap draws.",15,muted)
  er_txt(1216,832,sprintf("%02d",page),15,teal,TRUE,1)
}
