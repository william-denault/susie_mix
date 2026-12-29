# Base R, coordinates in points. Colours and layout are shared by all devices.
ink <- "#142F46"; slate <- "#4B6276"; pale <- "#DCE5EB"; green <- "#00766E"
violet <- "#863E91"; blue <- "#285C8C"; rust <- "#A74613"
case_frame <- function(h) {
  par(mar=rep(0,4),xaxs="i",yaxs="i",lend="round",family="sans")
  plot.new()
  plot.window(c(0,552),c(0,h))
}
label <- function(x,y,s,size=8.7,col=ink,b=FALSE,at=0)
  text(x,y,s,adj=c(at,.5),cex=size/12,col=col,font=if(b) 2 else 1)
heading <- function(letter,y,title) {
  label(2,y,letter,13,ink,TRUE)
  label(20,y,title,11,ink,TRUE)
}
prob <- function(x) ifelse(x>.999,">0.999",ifelse(x<.001,"<0.001",sprintf("%.3f",x)))
bp <- function(x) format(x,scientific=FALSE,big.mark=",",trim=TRUE)
linecol <- function(z) {
  if (z$model=="mix") return(rust)
  if (z$contains_15917047) return(violet)
  if (z$contains_15934939) return(if(z$model=="additive") blue else green)
  slate
}
headers <- function(y) label(c(441,482,529),y,c("SNPs","Purity","Lead PIP"),8.4,slate,TRUE,.5)
member_row <- function(z,xf,y,col) {
  v <- pos(variants(z$members))
  name <- switch(z$model,additive="SuSiE 1.0",npmle="Slider NPMLE",mix="MIX SNP-first")
  label(24,y,name,8.6)
  label(100,y,z$cs,8.6,col,TRUE,.5)
  points(xf(v),rep(y,length(v)),pch=21,bg="white",col=col,cex=.78,lwd=1.25)
  points(xf(pos(z$lead_snp)),y,pch=23,col=col,bg=col,cex=1.06)
  label(441,y,z$n_snps,at=.5)
  label(482,y,sprintf("%.3f",z$purity),col=if(z$purity<.5)rust else ink,b=z$purity<.5,at=.5)
  label(529,y,prob(z$lead_pip),at=.5)
}
cyp_map <- function(d,y,standalone=FALSE) {
  xf <- function(p) 137+(p-15880000)*273/90000
  heading(if(standalone) "" else "a",y,"CYP4F11    Credible sets across three tissues")
  points(c(421,486),c(y,y),pch=c(21,23),bg=c("white",ink),col=ink,cex=c(.8,1))
  label(c(429,495),y,c("Member","Lead"),8.7)
  a <- subset(d,model %in% c("additive","npmle") |
                (standalone & model=="mix" & tissue=="Adrenal Gland" & cs=="L2"))
  tissues <- c("Thyroid","Adrenal Gland","Small Intestine")
  a <- a[order(match(a$tissue,tissues),match(a$model,c("additive","npmle","mix")),a$cs),]
  y0 <- y-20
  yy <- y0-14*seq_len(nrow(a))-15*match(a$tissue,tissues)
  end <- min(yy)-8
  headers(y0)
  ticks <- seq(15880000,15960000,by=20000)
  segments(xf(ticks),end,xf(ticks),y0-13,col=pale,lwd=.85)
  segments(134,yy,417,yy,col=pale,lwd=.8)
  label(xf(ticks),end-10,sprintf("%.2f",ticks/1e6),8.2,slate,at=.5)
  label(413,end-10,"Mb",8.2,slate,at=1)
  label(20,end-10,"Chromosome 19",8.2,slate)
  guides <- c(15917047,15934939,15941423)
  cols <- c(violet,green,violet)
  xx <- xf(guides)
  tx <- xx+c(-9,-6,30)
  segments(xx,y0-12,xx,end,col=cols,lty=2,lwd=.95)
  segments(tx,y0-6,xx,y0-12,col=cols,lwd=.95)
  label(tx,y0,bp(guides),8.5,cols,TRUE,.5)
  for(i in seq_along(tissues)) {
    k <- which(a$tissue==tissues[i])
    label(20,max(yy[k])+14,paste0(c("Thyroid","Adrenal gland","Small intestine")[i],
                                 "   (n = ",c(390,141,115)[i],")"),9.1,ink,TRUE)
  }
  for(i in seq_len(nrow(a))) member_row(a[i,],xf,yy[i],linecol(a[i,]))
  if(standalone) label(20,7,"GRCh38    ·    All additive and Slider sets are shown. The adrenal MIX row shows L2 only. Purity above 0.5 defines retained sets.",8.2,slate)
}
tps_map <- function(d,y) {
  heading("b",y,"TPSD1    Small intestine   (n = 115)")
  label(548,y,"1,992 bp between leads",9,slate,at=1)
  a <- d[match(c("additive","npmle"),d$model),]
  xf <- function(p) 132+(p-1242940)*268/4869
  v <- sort(pos(variants(a$members[1])))
  xx <- xf(v)
  yy <- y-c(43,62)
  headers(y-20)
  segments(118,yy,417,yy,col=pale,lwd=.9)
  label(20,y-20,"Chromosome 16",8.3,slate)
  segments(xx,y-28,xx,y-71,col=pale,lwd=1)
  label(xx,y-20,bp(v),8.4,c(slate,slate,green,blue),TRUE,.5)
  for(i in 1:2) member_row(a[i,],xf,yy[i],c(blue,green)[i])
  label(20,y-81,"Segmental duplication",8.3,slate)
  label(xx,y-81,ifelse(v==pos(a$lead_snp[2]),"No","Yes"),8.3,slate,at=.5)
}
itg_forest <- function(d,y) {
  heading("c",y,"ITGAD    rs8050500 in four tissues with a Slider singleton")
  a <- d[match(c("Liver","Colon","Breast","Adipose Tissue"),d$tissue),]
  yy <- y-34-(0:3)*17
  xf <- function(p) 262+150*p
  rect(19,yy[1]-8,550,yy[1]+8,col="#EDF6F5",border=NA)
  label(20,y-18,"Tissue",8.4,slate,TRUE)
  label(c(145,282,388,457,524),y-18,c("Additive CS","Slider δ  (95% interval)","PIP","NPMLE lfsr","Unimodal lfsr"),8.1,slate,TRUE,.5)
  ticks <- seq(-.25,.5,.25)
  segments(xf(ticks),min(yy)-7,xf(ticks),max(yy)+7,col=ifelse(ticks==0,slate,pale),lty=ifelse(ticks==0,2,1))
  label(xf(ticks),6,c("−0.25","0","0.25","0.50"),8.2,slate,at=.5)
  label(20,yy,c("Liver","Colon","Breast","Adipose tissue"))
  label(145,yy,ifelse(a$additive_reported==0,"None",ifelse(a$additive_purity<.5,"Low purity","Singleton")),8.5,at=.5)
  segments(xf(a$npmle_delta_lo),yy,xf(a$npmle_delta_hi),yy,col=green,lwd=1.65)
  points(xf(a$npmle_delta_mean),yy,pch=21,col="white",bg=green,cex=.9)
  label(388,yy,prob(a$npmle_pip),at=.5)
  for (k in 1:2) {
    v <- list(a$npmle_lfsr,a$unimodal_lfsr)[[k]]
    label(c(457,524)[k],yy,prob(v),8.7,ifelse(v<.05,c(green,violet)[k],slate),at=.5)
  }
}
cyp_tissues <- function(primary,secondary) {
  heading("a",483,"CYP4F11    rs12985091 leads a set in 20 tissues under both priors")
  a <- subset(primary,method=="npmle")
  a <- a[order(a$delta_mean),]
  b <- subset(primary,method=="unimodal")
  b <- b[match(a$tissue,b$tissue),]
  yy <- 448-(0:19)*15
  sel <- yy[a$tissue %in% c("Thyroid","Adrenal Gland","Small Intestine")]
  rect(19,sel-7.5,550,sel+7.5,col="#EDF6F5",border=NA)
  xf <- function(p) 328+135*p
  ticks <- seq(-1,0,.25)
  segments(xf(ticks),155,xf(ticks),456,col=ifelse(ticks==0,slate,pale),lty=ifelse(ticks==0,2,1))
  label(xf(ticks),146,c("−1","−0.75","−0.50","−0.25","0"),8.3,slate,at=.5)
  label(20,466,"Tissue",8.6,slate,TRUE)
  label(c(132,267,374,421,476,531),466,c("Donors (0 / 1 / 2)","NPMLE δ  (95% interval)","PIP","δ","lfsr","lfsr"),8.3,slate,TRUE,.5)
  label(c(421,476,531),482,c("NPMLE","NPMLE","Unimodal"),8.3,c(green,green,violet),TRUE,.5)
  label(20,yy,a$tissue)
  label(132,yy,sprintf("%d / %d / %d",a$n0,a$n1,a$n2),8.4,at=.5)
  segments(xf(a$delta_lo),yy,xf(a$delta_hi),yy,col=green,lwd=1.35)
  points(xf(a$delta_mean),yy,pch=21,col=green,bg=ifelse(a$lfsr<.05,green,"white"),cex=.72)
  label(374,yy,prob(a$pip),at=.5)
  label(421,yy,sprintf("%.3f",a$delta_mean),at=.5)
  label(476,yy,prob(a$lfsr),8.6,ifelse(a$lfsr<.05,green,slate),at=.5)
  label(531,yy,prob(b$lfsr),8.6,ifelse(b$lfsr<.05,violet,slate),at=.5)
  heading("b",121,"Variants in the additional thyroid set across five tissues")
  s <- subset(secondary,model=="npmle")
  s <- s[match(c("Thyroid","Adrenal Gland","Lung","Skin","Nerve"),s$tissue),]
  yy <- 85-(0:4)*18
  rect(19,yy[2]-9,550,yy[1]+9,col="#F5EFF7",border=NA)
  label(20,103,"Tissue",8.5,slate,TRUE)
  label(c(117,173,256,350,435,518),103,c("CS","SNPs","Lead (chr19)","PIP 15,917,047","PIP 15,941,423","CS lfsr"),8.4,slate,TRUE,.5)
  label(20,yy,s$tissue)
  label(117,yy,s$cs,at=.5)
  label(173,yy,s$size,at=.5)
  label(256,yy,bp(pos(s$lead)),8.7,ifelse(pos(s$lead)==15917047,violet,ink),TRUE,.5)
  label(350,yy,ifelse(is.na(s[["15917047_pip"]]),"Outside CS",prob(s[["15917047_pip"]])),at=.5)
  label(435,yy,prob(s[["15941423_pip"]]),at=.5)
  label(518,yy,prob(s$cs_lfsr),at=.5)
}
