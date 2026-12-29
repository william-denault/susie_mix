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
  fill(245,16,260,30,"#F2E1AB")
  lab(269,23,"Pooled DNase peak at a lead",.93,subink)
  seg(12,47,988,47,ink,1.5)
}
rows <- function(z,g,t) z[z$gene==g & z$tissue==t,,drop=FALSE]
leads <- function(g,t) {
  k <- rows(sets,g,t)
  # Align colours by physical variant, never by component order.
  k$label <- numbers(k$bp)
  ids <- c("31393250"="rs8050500","15934939"="rs12985091","15917047"="rs60938236",
           "45335169"="rs2350629",
           "1245817"="rs8051930")
  known <- as.character(k$bp) %in% names(ids)
  k$label[known] <- ids[as.character(k$bp[known])]
  if(g=="CYP4F11") k <- k[order(match(k$bp,c(15934939,15917047,15923904))),]
  if(g=="TEKT3") k <- k[order(k$bp),]
  if(g=="TCERG1L") k <- k[match(c("L4","L2","L1","L3"),k$cs),]
  k$color <- theme[seq_len(nrow(k))]
  k
}
# Positions and PIP axes are identical across fits. Match CSs by SNP overlap.
paired <- function(k,x,y,w,h,lim,ticks,digits,small=FALSE) {
  g <- k$gene[1]; t <- k$tissue[1]
  z <- rows(regional,g,t); m <- rows(members,g,t)
  dn <- rows(peaks,g,t); dn <- dn[dn$track=="pooled",]
  Y <- function(v) y+h*(1-v)
  gap <- if(small) 22 else 55
  span <- (w-gap)/2
  both <- m[m$model=="npmle" & m$purity>.5,]
  for (j in 1:2) {
    model <- c("additive","npmle")[j]
    l <- x+(j-1)*(span+gap)
    X <- function(v) l+(v/1e6-lim[1])/diff(lim)*span
    a <- z[z$model==model & X(z$bp)>=l & X(z$bp)<=l+span,]
    d <- m[m$model==model,]
    cs <- d[d$lead,]
    stopifnot(all(X(d$bp[d$purity>.5])>=l & X(d$bp[d$purity>.5])<=l+span))
    mid(l+span/2,y-23,c("SuSiE 1.0","SuSiE-slider")[j],if(small) 1 else 1.1,ink,TRUE)
    for(i in seq_len(nrow(dn))) {
      left <- X(dn$start[i]); right <- X(dn$end[i])
      if(right<l || left>l+span) next
      fill(max(l,left),y-5,min(right,l+span),y+h+3,"#F2E1AB")
      if(right-left<2.5) seg((left+right)/2,y-5,(left+right)/2,y+h+3,"#D9A63B",1.65)
    }
    for(p in c(0,.5,1)) {
      seg(l,Y(p),l+span,Y(p))
      if(j==1 || !small) end(l-8,Y(p),p,.9,subink)
    }
    if(j==1) mid(l-45,y+h/2,"PIP",1,subink,TRUE,srt=90)
    tx <- X(k$tss[1])
    if(tx>l && tx<l+span) seg(tx,y-5,tx,y+h,subink,1.25,3)
    if(g %in% c("ITGAD","TSKS","TPSD1")) {
      stopifnot(tx>l,tx<l+span)
      if(g=="ITGAD") end(tx-11,y+21,"TSS",.9,subink,TRUE)
      else lab(tx+7,y+21,"TSS",.91,subink,TRUE)
    }
    points(X(a$bp),Y(a$pip),pch=16,col="#859AAF",
           cex=if(g %in% c("ITGAD","TPSD1","TSKS")) .59 else .42)
    if(g=="CYP4F11" && t!="Small Intestine" && j==2)
      for(s in c(15917047,15941423)) seg(X(s),y-4,X(s),y+h,purple,1.15,2)
    for(i in seq_len(nrow(cs))) {
      group <- d[d$cs==cs$cs[i],]
      bp <- cs$bp[i]
      if(cs$purity[i]<=.5) {
        if(X(bp)>=l && X(bp)<=l+span)
          points(X(bp),Y(cs$pip[i]),pch=23,cex=1.45,col=subink,lwd=1.65,bg="white")
        next
      }
      link <- sapply(k$cs,function(name) sum(group$snp %in% both$snp[both$cs==name]))
      q <- if(j==2) match(cs$cs[i],k$cs) else which.max(link)
      col <- if(max(link)==0) subink else k$color[q]
      if(g=="CYP4F11" && t=="Thyroid" && j==1)
        col <- if(15934939 %in% group$bp) teal else blue
      pts <- group[!group$lead,]
      points(X(pts$bp),Y(pts$pip),pch=21,cex=if(small) .84 else 1,col=col,bg="white",lwd=1.5)
      # TSKS leads lie only 319 bp apart. Keep their exact positions and separate the diamonds.
      size <- if(g=="TSKS") 1.10 else if(small) 1.51 else 1.79
      points(X(bp),Y(cs$pip[i]),pch=23,col="white",bg=col,cex=size,lwd=if(g=="TSKS") .72 else 1)
    }
    for(p in ticks) {
      u <- X(1e6*p)
      seg(u,y+h+4,u,y+h+8,subink)
      mid(u,y+h+19,sprintf(paste0("%.",digits,"f"),p),if(small) .87 else .96,subink)
    }
    n <- sum(cs$purity>.5)
    if(!n) {
      if(g=="CYP4F11") {
        mid(l+span*.27,y+h*.22,"No retained",.89,subink,TRUE)
        mid(l+span*.27,y+h*.41,"CS",.89,subink,TRUE)
      } else mid(l+span*if(g=="ITGAD") .77 else .5,y+h*.28,
                 if(nrow(cs)==0) "No CS" else "No retained CS",.94,subink,TRUE)
    }
    if(g=="ITGAD" && j==2) mid(l+span*.76,y+h*.32,paste("PIP",prob(k$lead_pip[1])),.91,teal,TRUE)
    if(g=="TPSD1") {
      if(j==1) {
        lab(l+span*.56,y+h*.25,"rs4984779",1,teal,TRUE)
        seg(l+span*.58,y+h*.32,X(1247809),Y(.36),teal)
      } else {
        lab(l+span*.55,y+h*.22,"rs8051930",1,teal,TRUE)
        seg(l+span*.53,y+h*.22,X(1245817)+8,Y(.95),teal)
      }
    }
  }
}
# Jitter only along the genotype axis.
boxes_at <- function(k,x,y,w,h,compact=FALSE) {
  n <- nrow(k); step <- w/n
  Y <- function(v) y+h*(3.6-v)/7.2
  for(v in c(-2,0,2)) {
    end(x-8,Y(v),v,.92,subink)
    seg(x,Y(v),x+w,Y(v),if(v==0) "#ADBDCB" else grid)
  }
  mid(x-43,y+h/2,"Expression",.98,subink,TRUE,srt=90)
  for(i in seq_len(n)) {
    obs <- rows(ptdata,k$gene[i],k$tissue[i])
    obs <- obs[obs$cs==k$cs[i] & obs$lead_snp==k$lead_snp[i],]
    vals <- lapply(0:2,function(d) sort(obs$expression[obs$genotype==d]))
    b <- data.frame(t(vapply(vals,function(v) boxplot.stats(v)$stats,numeric(5))))
    names(b) <- c("lo","q1","median","q3","hi")
    b$genotype <- 0:2; b$n <- lengths(vals); b$mean <- sapply(vals,mean)
    stopifnot(nrow(b)==3,all(b$n==as.numeric(k[i,c("lead_n0","lead_n1","lead_n2")])))
    u <- x+(i-.5)*step
    dx <- min(step*.30,if(compact) 71 else 85)
    X <- u+(-1:1)*dx; col <- k$color[i]; wd <- min(dx*.275,17)
    if(i>1) seg(u-step/2,y-43,u-step/2,y+h+43)
    lbl <- if(k$gene[i]=="TSKS") paste(c("Primary","Secondary")[i],k$label[i]) else k$label[i]
    mid(u,y-39,lbl,if(compact || k$gene[i]=="TSKS") .99 else 1.09,col,TRUE)
    desc <- if(k$lead_delta_forced[i]) "δ fixed at 0" else sprintf("δ %+.3f",k$lead_delta_mean[i])
    mid(u,y-17,desc,.98,subink)
    for(j in 1:3) {
      v <- vals[[j]]
      points(X[j]+runif(length(v),-dx*.29,dx*.29),Y(v),pch=16,
             col=adjustcolor(ink,if(length(v)>120) .22 else .31),cex=if(compact) .43 else .50)
    }
    seg(X,Y(b$lo),X,Y(b$hi),col,1.4)
    for(v in list(b$lo,b$hi)) seg(X-wd*.62,Y(v),X+wd*.62,Y(v),col,1.4)
    rect(X-wd,Y(b$q1),X+wd,Y(b$q3),col=adjustcolor(col,.13),border=col,lwd=1.55)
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
  stopifnot(all(f$delta_lo>=lo),all(f$delta_hi<=hi))
  l <- x+143; r <- x+w-116
  X <- function(v) l+(v-lo)/(hi-lo)*(r-l)
  for(i in which(f$tissue %in% highlights)) fill(x,Y[i]-dy/2,x+w,Y[i]+dy/2,pale)
  lab(x+4,y-15,"Tissue",.95,subink,TRUE)
  mid((l+r)/2,y-15,"δ at the lead",.96,subink,TRUE)
  end(x+w-68,y-15,"PIP",.95,subink,TRUE)
  end(x+w-2,y-15,"lfsr",.95,subink,TRUE)
  ticks <- if(lo== -1) c(-1,-.5,0) else c(0,.5)
  for(v in ticks) {
    seg(X(v),y,X(v),y+h,if(v==0) subink else grid,1,if(v==0) 2 else 1)
    mid(X(v),y+h+14,v,.93,subink)
  }
  for(i in seq_len(n)) {
    hit <- f$lfsr[i]<.05; col <- if(hit) teal else subink
    label <- paste0(f$tissue[i],if(f$converged[i]) "" else " *")
    lab(x+4,Y[i],label,.94,ink,f$tissue[i]%in%highlights)
    seg(X(f$delta_lo[i]),Y[i],X(f$delta_hi[i]),Y[i],col,1.65)
    points(X(f$delta_mean[i]),Y[i],pch=21,bg=if(hit) teal else "white",col=col,cex=1.05,lwd=1.55)
    end(x+w-68,Y[i],prob(f$pip[i]),.91)
    end(x+w-2,Y[i],prob(f$lfsr[i]),.91,col,hit)
  }
}

# Share the regional axis, lead identities and colour key in all tissues.
multi_page <- function(g) {
  stopifnot(g=="CYP4F11")
  ts <- c("Thyroid","Small Intestine","Adrenal Gland")
  top <- leads(g,ts[1])
  # At manuscript width, give both tissue rows more vertical space.
  # Use the same PIP and expression scales and the original point locations.
  pip_h <- 104
  box_h <- 144
  extra <- (pip_h-83) + (box_h-98)
  bottom <- 1065 + 2*extra
  start_page(g,bottom,"GTEx v8     /     Paired PIPs     /     Slider NPMLE")
  par(cex=1.075)
  pt <- c(17,373,689)
  for(i in seq_len(nrow(top))) {
    points(pt[i]+4,72,pch=23,col=top$color[i],bg=top$color[i],cex=1.34)
    lab(pt[i]+22,72,c(paste("Set containing",top$label[1]),paste("Secondary",top$label[2]),
                       "Other thyroid set")[i],1.06,top$color[i],TRUE)
  }
  seg(12,95,988,95); seg(500,110,500,bottom-35); seg(12,566+extra,988,566+extra)
  title_at(12,121,"a",paste0(top$label[1]," across tissues"))
  forest_at(g,12,170,470,329+extra,ts)
  change <- function(t) {
    z <- refits[refits$gene==g & refits$tissue==t & refits$prior=="npmle",]
    sprintf("Fixing δ = 0 at rs12985091 widens the CS from %d to %d",
            z$s_size[z$fit=="full"],z$s_size[z$fit=="primary_fixed"])
  }
  take <- c("Negative estimates in 20 tissues    /    * Iteration limit",
    change(ts[1]),
    sprintf("Six of the original 27 SNPs remain. Purity rises to %.3f",
            leads(g,ts[2])$purity),
    change(ts[3]))
  note <- function(x,y,s) {
    fill(x,y-14,x+470,y+14,pale)
    mid(x+235,y,s,.99,teal,TRUE)
  }
  note(12,541+extra,take[1])
  for(j in 1:3) {
    x <- c(515,12,515)[j]; y <- if(j==1) 121 else 596+extra
    k <- leads(g,ts[j])
    title_at(x,y,letters[j+1],ts[j],paste("n =",sum(k[1,c("lead_n0","lead_n1","lead_n2")])))
    limits <- c(15.88,15.97)
    ticks <- c(15.89,15.92,15.95)
    paired(k,x+60,y+61,396,pip_h,limits,ticks,2,TRUE)
    count <- nrow(k)
    for(i in seq_len(count)) {
      s <- k$n_snps[i]
      mid(x+60+396*(i-.5)/count,y+107+pip_h,
          paste0(s,if(s==1) " SNP" else " SNPs","  ·  ",prob(k$lead_pip[i])),.95,k$color[i],TRUE)
    }
    boxes_at(k,x+60,y+169+pip_h,396,box_h,TRUE)
    note(x,y+420+extra,take[j+1])
  }
  seg(12,bottom-27,988,bottom-27)
  lab(12,bottom-13,"Chr19 (Mb)",.97,subink,TRUE)
  lab(140,bottom-13,"Circle = CS member     /     Diamond = lead     /     SNP count · lead PIP     /     Copies of minor allele",.95,subink)
  dev.off()
}
liver_page <- function() {
  k <- leads("ITGAD","Liver")
  start_page("ITGAD",699,"Liver     /     140 donors     /     GTEx v8")
  title_at(12,78,"a","One credible set at rs8050500")
  title_at(515,78,"b","Expression by genotype")
  paired(k,75,149,395,144,c(31.37,31.43),c(31.38,31.40,31.42),2,TRUE)
  mid(267,339,"Chr16 (Mb)   /   85 bp from the GENCODE v39 TSS",.98,subink)
  boxes_at(k,578,149,390,146)
  seg(12,363,988,363); seg(500,65,500,641)
  title_at(12,394,"c","The same singleton in four tissues")
  forest_at("ITGAD",12,444,470,133,"Liver",TRUE)
  lab(16,614,"* Iteration limit reached in the original scan",.91,subink)
  title_at(515,394,"d","Liver expression and platelet count")
  lab(526,431,expression("Prior  "*italic(p)[12]),.99,subink,TRUE)
  mid(722,431,"Sharing probability",.98,subink,TRUE)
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
  seg(778.4,445,778.4,605,ink,1.25,2)
  mid(c(640,726,778.4,813),623,c("0","0.5","0.8","1"),.92,subink)
  fill(12,650,988,689,pale)
  mid(500,669,sprintf("With a 1,000-fold lower prior, the probability that one SNP explains both signals is %.1f%% under NPMLE.",
                      100*co$H4_p12_1e8[co$method=="npmle"]),1.06,teal,TRUE)
  dev.off()
}
skin_page <- function() {
  k <- leads("TSKS","Skin")
  start_page("TSKS",972,"Skin     /     522 donors     /     GTEx v8")
  title_at(12,78,"a","Two singletons 319 bp apart")
  end(984,78,sprintf("Chr19 (Mb)     /     Dosage r² = %.3f",
        lead_r2(ld,"TSKS","Skin",49761973,49762292)),1.02,subink)
  paired(k,75,142,892,136,c(49.755,49.769),seq(49.756,49.768,.003),3)
  seg(12,320,988,320)
  title_at(12,347,"b","Expression by genotype")
  end(982,347,"Copies of the minor allele",1,subink)
  boxes_at(k,76,408,890,159)
  seg(12,622,988,622)
  title_at(12,650,"c","Does recovery of the secondary signal depend on primary SNP coding?")
  lab(12,691,"Slider refit",1,subink,TRUE)
  mid(458,691,"Secondary PIP",1,subink,TRUE)
  end(742,691,"NPMLE",1,subink,TRUE)
  end(867,691,"Unimodal",1,subink,TRUE)
  end(982,691,"Retained CSs",.97,subink,TRUE)
  order <- c("full","primary_fixed","all_fixed","primary_only","secondary_fixed","secondary_only")
  labels <- c("Full Slider","Fix only the primary","All SNPs additive","Free only the primary",
              "Fix only the secondary","Free only the secondary")
  z <- refits[refits$gene=="TSKS",]
  for(i in seq_along(order)) {
    d <- z[z$fit==order[i],]
    stopifnot(nrow(d)==2,length(unique(d$total))==1)
    v <- d$s_pip[d$prior=="npmle"]; u <- d$s_pip[d$prior=="unimodal"]
    y <- 685+39*i
    if(i%in%c(2,4)) fill(10,y-18,990,y+18,"#F4EAF6")
    if(i%in%c(3,5)) seg(12,y-19.5,988,y-19.5,grid)
    lab(16,y,labels[i],1.06,if(i%in%c(2,4)) purple else ink,i<=4)
    seg(277,y,639,y,grid,2)
    seg(277,y,277+v*362,y,purple,4)
    points(277+v*362,y,pch=21,bg=purple,col=purple,cex=1.22)
    end(742,y,sprintf("%.5f",v),1.04,ink,i<=4)
    end(867,y,sprintf("%.5f",u),1.04,ink,i<=4)
    mid(940,y,d$total[1],1.04,ink,i<=4)
  }
  mid(c(277,458,639),949,c("0","0.5","1"),.95,subink)
  dev.off()
}

single_page <- function(g,t,axis,ticks,headline) {
  k <- leads(g,t)
  n <- nrow(k)
  four <- g=="TCERG1L"
  # Enlarge both rows in panel b without changing panel a or the results table.
  box_h <- 184
  row_step <- box_h+109
  offset <- if(four) 234+2*(box_h-112) else 0
  ht <- 604+60*n+offset
  start_page(g,ht,paste(t,"    /    ",sum(k[1,c("lead_n0","lead_n1","lead_n2")]),"donors     /     GTEx v8"))
  title_at(12,77,"a",headline)
  chr <- strsplit(k$lead_snp[1],"_")[[1]][1]
  end(982,77,paste(chr,"(Mb)"),1.03,subink)
  paired(k,76,137,891,87,axis,ticks,if(diff(axis)<.08) 3 else 2)
  seg(12,267,988,267)
  title_at(12,292,"b","Expression by genotype")
  end(983,292,"Minor allele copies and donor counts",1,subink)
  if(four) {
    # Two regional leads in the upper row, remaining leads below. Same scale in all four plots.
    stopifnot(n==4L,all(k$bp==c(131203047,131203144,131170138,131154745)))
    seg(500,316,500,505+offset)
    divider <- 365+box_h+48
    seg(12,divider,988,divider)
    par(cex=1.09)
    for(i in 1:4) {
      x0 <- c(77,571)[1+(i-1)%%2]
      y0 <- 365+row_step*((i-1)%/%2)
      boxes_at(k[i,,drop=FALSE],x0,y0,394,box_h)
    }
    par(cex=1)
  } else boxes_at(k,77,350,888,110)
  seg(12,519+offset,988,519+offset)
  title_at(12,544+offset,"c","Sensitivity to the slider prior")
  xx <- c(14,200,380,480,603,729,852,981)
  for(i in 1:8) lab(xx[i],577+offset,c("Lead","Prior","SNPs","Purity","PIP","δ","SNP lfsr","CS lfsr")[i],
                   .99,subink,TRUE,as.numeric(i>2))
  for(i in 1:n) {
    y <- 576+offset+(i-1)*60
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



tps_page <- function() {
  k <- leads("TPSD1","Small Intestine")
  start_page("TPSD1",717,"Small intestine     /     115 donors     /     GTEx v8")
  title_at(12,77,"a","A different lead in the same region")
  end(981,77,"Chr16 (Mb)",1,subink)
  paired(k,76,137,885,147,c(1.232,1.262),seq(1.235,1.260,.005),3)
  seg(12,329,988,329); seg(450,345,450,699)
  title_at(12,360,"b","Expression by genotype")
  boxes_at(k,71,442,351,179)
  mid(250,686,"Copies of the minor allele",1,subink)
  title_at(469,360,"c","Which candidate changed rank?")
  lab(475,414,"Variant",1,subink,TRUE);end(707,414,"SuSiE PIP",1,subink,TRUE)
  mid(776,414,"Slider PIP",1,subink,TRUE);mid(874,414,"DNase",1,subink,TRUE);mid(956,414,"Dup.",1,subink,TRUE)
  m <- rows(members,"TPSD1","Small Intestine")
  z <- m[m$model=="additive",]; z <- z[order(-z$pip),]
  stopifnot(nrow(z)==4L,z$bp[3]==k$bp[1],k$n_snps[1]==1)
  full <- rows(regional,"TPSD1","Small Intestine")
  full <- full[full$model=="npmle",]
  for(i in 1:4) {
    p <- z$bp[i]
    annotation <- variant_annotations[variant_annotations$bp==p,]
    v <- full$pip[full$snp==z$snp[i]]
    stopifnot(length(v)==1,nrow(annotation)==1)
    y <- 427+40*i
    yes <- p %in% m$bp[m$model=="npmle"]
    if(yes) fill(465,y-19,989,y+19,pale)
    lab(475,y,c("rs62012908","rs2745084","rs8051930","rs4984779")[match(p,c(1242940,1244024,1245817,1247809))],
        1.02,if(yes) teal else ink,yes)
    end(707,y,prob(z$pip[i]),1)
    mid(776,y,prob(v),1,if(yes) teal else subink,yes)
    mid(874,y,if(as.logical(annotation$dnase)) "Yes" else "No",1)
    mid(956,y,if(as.logical(annotation$dup)) "Yes" else "No",1)
  }
  lab(475,640,"rs8051930 rises from third to first.",1.09,teal,TRUE)
  lab(475,670,sprintf("Slider PIP %.3f    /    Lead r² %.3f    /    Minimum r² %.3f",
      k$lead_pip,lead_r2(ld,"TPSD1","Small Intestine",1245817,1247809),min_r2("TPSD1")),.99,subink)
  dev.off()
}



