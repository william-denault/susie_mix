# GTEx case figures. All coordinates use a 10-inch canvas and 100 units per inch.
# Data frames have separate rows for gene, tissue and local credible set.
ink <- "#142F49"; subink <- "#456078"; grid <- "#D8E3E8"; pale <- "#ECF5F4"
teal <- "#00766F"; purple <- "#8B4099"; blue <- "#39659C"; ochre <- "#AF5013"
theme <- c(teal,purple,blue,ochre)
numbers <- function(x) format(x,big.mark=",",scientific=FALSE,trim=TRUE)
prob <- function(x) ifelse(x>.999,">0.999",ifelse(x<.001,"<0.001",sprintf("%.3f",x)))
rate <- function(x) ifelse(x<.001,"<0.001",sprintf("%.4f",x))
lab <- function(x,y,s,size=1,col=ink,bold=FALSE,a=0,...)
  text(x,y,s,adj=c(a,.5),cex=size,col=col,font=if(bold) 2 else 1,...)
mid <- function(x,y,s,...) lab(x,y,s,...,a=.5)
end <- function(x,y,s,...) lab(x,y,s,...,a=1)
seg <- function(x,y,u,v,col=grid,w=1,lt=1)
  segments(x,y,u,v,col=col,lwd=w,lty=lt)
fill <- function(x,y,u,v,col) rect(x,y,u,v,border=NA,col=col)
title_at <- function(x,y,id,label,extra="") {
  lab(x,y,id,1.42,teal,TRUE)
  lab(x+28,y,label,1.27,ink,TRUE)
  if(nzchar(extra)) end(x+470,y,extra,1,subink)
}
start_page <- function(g,h,context) {
  cairo_pdf(file.path(dest,paste0("case_",tolower(g),".pdf")),
            width=10,height=h/100,pointsize=11,family="sans",bg="white")
  par(mar=rep(0,4),xaxs="i",yaxs="i",xpd=NA,lend="round")
  plot.new(); plot.window(c(0,1000),c(h,0))
  lab(12,23,g,1.62,ink,TRUE)
  end(988,23,context,1.10,subink)
  seg(12,47,988,47,ink,1.5)
}
rows <- function(z,g,t) z[z$gene==g & z$tissue==t,,drop=FALSE]
leads <- function(g,t) {
  k <- rows(sets,g,t)
  # Align colours by physical variant, never by component order.
  k$label <- numbers(k$bp)
  ids <- c("31393250"="rs8050500","15934939"="rs12985091","15917047"="rs60938236",
           "37695848"="rs9349050","37639029"="rs10947686","45335169"="rs2350629",
           "1245817"="rs8051930")
  known <- as.character(k$bp) %in% names(ids)
  k$label[known] <- ids[as.character(k$bp[known])]
  if(g=="CYP4F11") k <- k[order(match(k$bp,c(15934939,15917047,15923904))),]
  if(g=="TEKT3") k <- k[order(k$bp),]
  if(g=="TCERG1L") k <- k[match(c("L2","L4","L1","L3"),k$cs),]
  k$color <- theme[seq_len(nrow(k))]
  k
}
region <- function(k,x,y,w,h,limits,ticks,digits=2,peak=FALSE,focus=FALSE) {
  g <- k$gene[1]; t <- k$tissue[1]; chr <- strsplit(k$lead_snp[1],"_")[[1]][1]
  X <- function(v) x+(v/1e6-limits[1])/diff(limits)*w
  Y <- function(v) y+h*(1-v)
  a <- rows(background,g,t); m <- rows(marks,g,t)
  a <- a[X(a$bp)>=x & X(a$bp)<=x+w,,drop=FALSE]
  stopifnot(all(X(m$bp)>=x & X(m$bp)<=x+w))
  if(peak) fill(X(49761821),y-6,X(49762270),y+h+4,"#F2E6F5")
  for (p in c(0,.5,1)) {
    seg(x,Y(p),x+w,Y(p))
    end(x-10,Y(p),as.character(p),.95,subink)
  }
  mid(x-48,y+h/2,"PIP",1,subink,TRUE,srt=90)
  tx <- X(k$tss[1])
  if(tx>x && tx<x+w) seg(tx,y-6,tx,y+h,subink,1.6,3)
  if(focus && g=="CYP4F11" && t!="Small Intestine")
    for (pos in c(15917047,15941423)) seg(X(pos),y-4,X(pos),y+h,purple,1.15,2)
  points(X(a$bp),Y(a$pip),pch=16,col="#98AAB9",cex=.42)
  for(i in rev(seq_len(nrow(k)))) {
    d <- m[m$cs==k$cs[i] & !m$lead,]
    points(X(d$bp),Y(d$pip),pch=21,cex=1.07,col=k$color[i],bg="white",lwd=1.8)
  }
  points(X(k$bp),Y(k$lead_pip),pch=23,col="white",bg=k$color,cex=1.82,lwd=1.1)
  # Annotate positions only. No second fitted series is drawn.
  if (g %in% c("FAM118A","ZNF205","TPSD1")) {
    old <- switch(g,FAM118A=45411657,ZNF205=3116586,TPSD1=1247809)
    name <- switch(g,FAM118A="rs62231146",ZNF205="3,116,586",TPSD1="rs4984779")
    p <- m$pip[m$bp==old]
    u <- X(old); a1 <- if(g=="FAM118A") -1 else 1
    seg(u,Y(if(length(p)) p+.08 else .05),u,Y(.54),subink,1.2)
    seg(u,Y(.54),u+20*a1,Y(.64),subink,1.2)
    lab(u+27*a1,Y(.64),name,1,subink,TRUE,as.numeric(a1<0))
    lab(u+27*a1,Y(.44),switch(g,FAM118A="Same pair, 76,488 bp away",
        ZNF205="Retained, 42,327 bp away",TPSD1="1,992 bp away"),
        .97,subink,FALSE,as.numeric(a1<0))
  }
  if(g=="TCERG1L") {
    lab(x+403,y+24,"Two disjoint pairs",1.04,ink,TRUE)
    lab(x+403,y+48,"Lead dosage |r| = 0.281",1,subink)
    seg(x+583,y+23,X(131203144)-13,Y(.938),teal,1.3)
    seg(x+583,y+39,X(131203047)-13,Y(.766),purple,1.3)
  }
  for(p in ticks) {
    u <- X(1e6*p)
    seg(u,y+h+6,u,y+h+10,subink)
    mid(u,y+h+23,sprintf(paste0("%.",digits,"f"),p),.94,subink)
  }
  if(peak) {
    mid(X(49761821)-49,y+h*.34,"DNase",1,purple,TRUE)
    seg(X(49761821)-17,y+h*.34,X(49761921),y+h*.34,purple)
    mid(X(49763306),y-19,"TSS",.96,subink)
  }
}
# Draw aggregate conditional expression summaries without any fitted curve.
boxes_at <- function(k,x,y,w,h,compact=FALSE) {
  n <- nrow(k); step <- w/n
  Y <- function(v) y+h*(3.25-v)/6.5
  for(v in c(-2,0,2)) {
    end(x-8,Y(v),v,.92,subink)
    seg(x,Y(v),x+w,Y(v),if(v==0) "#ADBDCB" else grid)
  }
  mid(x-43,y+h/2,"Expression",.98,subink,TRUE,srt=90)
  for(i in seq_len(n)) {
    b <- rows(boxes,k$gene[i],k$tissue[i])
    b <- b[b$cs==k$cs[i],]; b <- b[order(b$genotype),]
    u <- x+(i-.5)*step
    dx <- min(step*.30,if(compact) 71 else 85)
    X <- u+(-1:1)*dx; col <- k$color[i]; wd <- min(dx*.275,17)
    if(i>1) seg(u-step/2,y-43,u-step/2,y+h+43)
    lbl <- if(k$gene[i]=="TSKS") paste(c("Primary","Secondary")[i],k$label[i]) else k$label[i]
    mid(u,y-39,lbl,if(compact || k$gene[i]=="TSKS") .99 else 1.09,col,TRUE)
    desc <- if(k$lead_delta_forced[i]) "δ fixed at 0" else sprintf("δ %+.3f",k$lead_delta_mean[i])
    mid(u,y-17,desc,.98,subink)
    seg(X,Y(b$lo),X,Y(b$hi),col,1.4)
    for(v in list(b$lo,b$hi)) seg(X-wd*.62,Y(v),X+wd*.62,Y(v),col,1.4)
    rect(X-wd,Y(b$q1),X+wd,Y(b$q3),col=adjustcolor(col,.22),border=col,lwd=1.55)
    seg(X-wd,Y(b$median),X+wd,Y(b$median),ink,1.9)
    points(X,Y(b$mean),pch=23,bg="#F9C35F",col=ink,cex=1.04,lwd=1.15)
    mid(X,y+h+12,b$genotype,.96,ink,TRUE)
    mid(X,y+h+32,b$n,.93,subink)
  }
  end(x-8,y+h+32,"n",.95,subink,TRUE)
}
forest_at <- function(g,x,y,w,h,highlights,small=FALSE) {
  f <- forest[forest$gene==g,]; f <- f[order(f$delta_mean),]
  if(small) f <- f[order(-f$delta_mean),]
  n <- nrow(f); dy <- h/n
  Y <- y+(seq_len(n)-.5)*dy
  lo <- if(g=="CYP4F11") -1 else -.25
  hi <- if(g=="CYP4F11") .25 else .75
  l <- x+143; r <- x+w-116
  X <- function(v) l+(v-lo)/(hi-lo)*(r-l)
  for(i in which(f$tissue %in% highlights)) fill(x,Y[i]-dy/2,x+w,Y[i]+dy/2,pale)
  lab(x+4,y-15,"Tissue",.95,subink,TRUE)
  mid((l+r)/2,y-15,"δ at the lead",.96,subink,TRUE)
  end(x+w-68,y-15,"PIP",.95,subink,TRUE)
  end(x+w-2,y-15,"lfsr",.95,subink,TRUE)
  ticks <- if(g=="CYP4F11") c(-1,-.5,0) else c(0,.5)
  for(v in ticks) {
    seg(X(v),y,X(v),y+h,if(v==0) subink else grid,1,if(v==0) 2 else 1)
    mid(X(v),y+h+14,v,.93,subink)
  }
  for(i in seq_len(n)) {
    hit <- f$lfsr[i]<.05; col <- if(hit) teal else subink
    lab(x+4,Y[i],f$tissue[i],.94,ink,f$tissue[i]%in%highlights)
    seg(X(f$delta_lo[i]),Y[i],X(f$delta_hi[i]),Y[i],col,1.65)
    points(X(f$delta_mean[i]),Y[i],pch=21,bg=if(hit) teal else "white",col=col,cex=1.05,lwd=1.55)
    end(x+w-68,Y[i],prob(f$pip[i]),.91)
    end(x+w-2,Y[i],prob(f$lfsr[i]),.91,col,hit)
  }
}

# Share the regional axis, lead identities and colour key in all tissues.
multi_page <- function(g) {
  cyp <- g=="CYP4F11"
  ts <- c(if(cyp) "Thyroid" else "Esophagus","Small Intestine","Adrenal Gland")
  top <- leads(g,ts[1])
  start_page(g,1065,"GTEx v8     /     SuSiE-slider     /     NPMLE")
  pt <- c(17,353,695)
  for(i in seq_len(nrow(top))) {
    points(pt[i]+4,72,pch=23,col=top$color[i],bg=top$color[i],cex=1.34)
    lab(pt[i]+22,72,c(paste("Primary",top$label[1]),paste("Secondary",top$label[2]),
                       "Other thyroid set")[i],1.06,top$color[i],TRUE)
  }
  if(!cyp) lab(695,72,"Diamonds mark set leads",1,subink)
  seg(12,95,988,95); seg(500,110,500,1030); seg(12,566,988,566)
  title_at(12,121,"a",paste0(top$label[1]," across tissues"))
  forest_at(g,12,170,470,329,ts)
  change <- function(t) {
    z <- refits[refits$gene==g & refits$tissue==t & refits$prior=="npmle",]
    sprintf("Fixing rs12985091 widens the secondary CS from %d to %d",
            z$s_size[z$fit=="full"],z$s_size[z$fit=="primary_fixed"])
  }
  take <- if(cyp) c("Negative estimates in all 20 tissues",
    change(ts[1]),
    "Six of the original 27 SNPs remain. Purity rises to 0.838",
    change(ts[3])) else
    c("Positive estimates in all 15 tissues",
      "Both sets keep their original leads and members",
      "A two-SNP set narrows to rs9349050 alone",
      "All four candidates remain in the set")
  note <- function(x,y,s) {
    fill(x,y-14,x+470,y+14,pale)
    mid(x+235,y,s,.99,teal,TRUE)
  }
  note(12,541,take[1])
  for(j in 1:3) {
    x <- c(515,12,515)[j]; y <- c(121,596,596)[j]
    k <- leads(g,ts[j])
    title_at(x,y,letters[j+1],ts[j],paste("n =",sum(k[1,c("lead_n0","lead_n1","lead_n2")])))
    limits <- if(cyp) c(15.88,15.97) else c(37.63,37.715)
    ticks <- if(cyp) c(15.89,15.91,15.93,15.95) else c(37.64,37.66,37.68,37.70)
    region(k,x+60,y+37,396,103,limits,ticks,focus=TRUE)
    if(cyp && j!=2) {
      lab(x+71,y+56,"Shared lead",.94,purple,TRUE)
      seg(x+159,y+56,x+211,y+37+103*(1-k$lead_pip[2]),purple,1.3)
    }
    count <- nrow(k)
    for(i in seq_len(count)) {
      s <- k$n_snps[i]
      mid(x+60+396*(i-.5)/count,y+190,
          paste0(s,if(s==1) " SNP" else " SNPs","  ·  ",prob(k$lead_pip[i])),.95,k$color[i],TRUE)
    }
    boxes_at(k,x+60,y+252,396,98,TRUE)
    note(x,y+420,take[j+1])
  }
  seg(12,1038,988,1038)
  lab(12,1052,if(cyp) "Chr19 (Mb)" else "Chr6 (Mb)",.97,subink,TRUE)
  lab(140,1052,"Circle = CS member     /     Diamond = lead     /     SNP count · lead PIP     /     Copies of minor allele",.95,subink)
  dev.off()
}
liver_page <- function() {
  k <- leads("ITGAD","Liver")
  start_page("ITGAD",655,"Liver     /     140 donors     /     GTEx v8")
  title_at(12,78,"a","One credible set at rs8050500")
  title_at(515,78,"b","Expression by genotype")
  region(k,75,139,387,154,c(31.30,31.49),c(31.32,31.36,31.4,31.44,31.48))
  lab(284,156,"PIP 0.983",1.04,teal,TRUE)
  lab(284,181,"85 bp from TSS",1,subink)
  mid(267,339,"Chromosome 16 (Mb)",.98,subink)
  boxes_at(k,578,149,390,146)
  seg(12,363,988,363); seg(500,65,500,629)
  title_at(12,394,"c","The same singleton in four tissues")
  forest_at("ITGAD",12,444,470,145,"Liver",TRUE)
  title_at(515,394,"d","Sharing with platelet count")
  lab(526,431,"Prior",.99,subink,TRUE)
  mid(751,431,"Posterior probability",.99,subink,TRUE)
  end(890,431,"NPMLE",.93,subink,TRUE)
  end(985,431,"Unimodal",.93,subink,TRUE)
  for(i in 1:5) {
    v <- co[co$method=="npmle",i+1]; u <- co[co$method=="unimodal",i+1]
    y <- 428+33*i
    lab(526,y,bquote(10^.(as.integer(-4-i))),1.04)
    seg(640,y,813,y,grid,7)
    seg(640,y,640+173*v,y,teal,7)
    end(893,y,sprintf("%.5f",v),.97,ink,i==1)
    end(985,y,sprintf("%.5f",u),.97,ink,i==1)
  }
  mid(c(640,726,813),623,c("0","0.5","1"),.94,subink)
  dev.off()
}
skin_page <- function() {
  k <- leads("TSKS","Skin")
  start_page("TSKS",700,"Skin     /     522 donors     /     GTEx v8")
  title_at(12,78,"a","Two singletons 319 bp apart")
  title_at(515,78,"b","Expression by genotype")
  region(k,75,151,396,156,c(49.7612,49.7635),c(49.7615,49.762,49.7625,49.763),4,TRUE)
  mid(277,355,"Chromosome 19 (Mb)     /     Dosage r² = 0.234",1,subink)
  boxes_at(k,576,151,402,156)
  seg(500,65,500,365)
  seg(12,384,988,384)
  title_at(12,412,"c","Does recovery of the secondary signal depend on primary SNP coding?")
  lab(12,453,"Slider refit",1,subink,TRUE)
  mid(458,453,"Secondary PIP",1,subink,TRUE)
  end(742,453,"NPMLE",1,subink,TRUE)
  end(867,453,"Unimodal",1,subink,TRUE)
  end(982,453,"Retained CSs",.97,subink,TRUE)
  order <- c("full","primary_fixed","primary_only","secondary_fixed","secondary_only")
  labels <- c("Full Slider","Fix only the primary","Free only the primary",
              "Fix only the secondary","Free only the secondary")
  z <- refits[refits$gene=="TSKS",]
  for(i in 1:5) {
    d <- z[z$fit==order[i],]
    v <- d$s_pip[d$prior=="npmle"]; u <- d$s_pip[d$prior=="unimodal"]
    y <- 447+39*i
    if(i==2) fill(10,y-18,990,y+18,"#F4EAF6")
    lab(16,y,labels[i],1.06,if(i==2) purple else ink,i<=2)
    seg(277,y,639,y,grid,2)
    seg(277,y,277+v*362,y,purple,4)
    points(277+v*362,y,pch=21,bg=purple,col=purple,cex=1.22)
    end(742,y,sprintf("%.5f",v),1.04,ink,i<=2)
    end(867,y,sprintf("%.5f",u),1.04,ink,i<=2)
    mid(940,y,d$total[1],1.04,ink,i<=2)
  }
  mid(c(277,458,639),672,c("0","0.5","1"),.95,subink)
  dev.off()
}

single_page <- function(g,t,axis,ticks,headline) {
  k <- leads(g,t)
  n <- nrow(k)
  ht <- 604+60*n
  start_page(g,ht,paste(t,"    /    ",sum(k[1,c("lead_n0","lead_n1","lead_n2")]),"donors     /     GTEx v8"))
  title_at(12,77,"a",headline)
  chr <- strsplit(k$lead_snp[1],"_")[[1]][1]
  end(982,77,paste(chr,"(Mb)"),1.03,subink)
  region(k,76,115,891,109,axis,ticks,if(diff(axis)<.08) 3 else 2)
  seg(12,267,988,267)
  title_at(12,292,"b","Expression by genotype")
  end(983,292,"Minor allele copies and donor counts",1,subink)
  boxes_at(k,77,350,888,110)
  seg(12,519,988,519)
  title_at(12,544,"c","Sensitivity to the slider prior")
  xx <- c(14,200,380,480,603,729,852,981)
  for(i in 1:8) lab(xx[i],577,c("Lead","Prior","SNPs","Purity","PIP","δ","SNP lfsr","CS lfsr")[i],
                   .99,subink,TRUE,as.numeric(i>2))
  for(i in 1:n) {
    y <- 576+(i-1)*60
    if(i%%2==1) fill(10,y+14,990,y+72,"#F0F5F7")
    lab(14,y+43,k$label[i],1.04,k$color[i],TRUE)
    for(j in 1:2) {
      d <- function(f) k[[paste0(f,if(j==1) "" else "_uni")]][i]
      u <- y+15+(j-.5)*28
      lab(xx[2],u,c("NPMLE","Unimodal")[j],1)
      end(xx[3],u,d("n_snps"),1)
      end(xx[4],u,sprintf("%.3f",d("purity")),1)
      end(xx[5],u,prob(d("lead_pip")),1)
      end(xx[6],u,sprintf("%+.3f",d("lead_delta_mean")),1)
      end(xx[7],u,rate(d("lead_lfsr")),1)
      end(xx[8],u,rate(d("cs_lfsr")),1,if(d("cs_lfsr")<.05) teal else ink,d("cs_lfsr")<.05)
    }
  }
  dev.off()
}

