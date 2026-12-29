# PIP bins are ordered categories. Do not connect a line across an empty bin.
er_legend <- function(p,y=166) {
  points(57,y,pch=16,col=accent(p$m),cex=1.1)
  er_txt(74,y,er_methods[p$m],16,accent(p$m),TRUE)
  points(273,y,pch=0,col=ink,cex=1.02,lwd=1.8)
  er_txt(291,y,"SuSiE 1.0",16,ink,TRUE)
  er_txt(1216,y,"PIP bins start at the displayed values. The last bin contains only PIP = 1.",14,muted,align=1)
}
er_bins <- c("0",".001",".01",".1",".5",".9","1")

er_chart <- function(p, x1, x2, top, bottom, a, b=NULL, lo=NULL, hi=NULL, ref=0, unit="", ticks=NULL) {
  xx <- seq(x1+47,x2-19,length.out=7)
  if (is.null(ticks)) ticks <- er_ticks(c(a,b,lo,hi),ref)
  yy <- function(v) er_map(v,ticks,bottom,top)
  er_line(x1+34,yy(ticks),x2-4,yy(ticks))
  er_line(x1+34,yy(ref),x2-4,yy(ref),"#8497A4",1.15,2)
  er_txt(x1+30,yy(ticks),paste0(er_axis(ticks),unit),12,muted,align=1,maxw=38)
  er_txt(xx,bottom+17,er_bins,13,muted,align=.5)
  if (!is.null(b)) {
    if (diff(range(xx))>0) {
      lines(xx-3, yy(b), col=ink, lwd=1.65)
      lines(xx+3, yy(a), col=accent(p$m), lwd=2.2)
    }
    points(xx-3,yy(b),pch=22,bg="white",col=ink,cex=.82,lwd=1.55)
    points(xx+3,yy(a),pch=21,bg=accent(p$m),col="white",cex=1.06,lwd=1.0)
  } else {
    for (i in which(is.finite(a))) {
      col <- if(a[i]<0) rust else accent(p$m)
      ci <- is.finite(lo[i]) && is.finite(hi[i])
      if(ci) {
        er_line(xx[i],yy(lo[i]),xx[i],yy(hi[i]),col,1.9)
        er_line(xx[i]-4,yy(c(lo[i],hi[i])),xx[i]+4,yy(c(lo[i],hi[i])),col,1.4)
      }
      points(xx[i],yy(a[i]),pch=21,col=col,bg=if(ci) col else "white",cex=.85,lwd=1.55)
    }
  }
  xx
}

er_compact <- function(z) {
  a <- er_n(z)
  for (power in c(3,6,9)) {
    ok <- is.finite(z) & z>=10^power
    a[ok] <- paste0(formatC(z[ok]/10^power, format="f",digits=1), c("k","M","B")[power/3])
  }
  a
}

er_pip <- function(p) {
  er_page(p,"Functional enrichment across marginal PIP bins",
     "Fold enrichment compares each bin with all measured variant-gene-tissue observations. Comparable fits with no reported CS also contribute.",
     "Counts are measured observations. Differences use the paired locus bootstrap. Open circles in the lower panels lack intervals.")
  er_legend(p)
  w <- 1174/length(p$tracks)
  for (j in seq_along(p$tracks)) {
    track <- p$tracks[j]
    d <- p$profile[p$profile$annotation==track, ]
    d <- d[match(1:7,d$bin),,drop=FALSE]
    l <- 45+(j-1)*w
    r <- l+w-14
    er_box(l,198,r,232,"#EAF1F4")
    er_txt((l+r)/2,215,er_name(track),17,ink,TRUE,.5,maxw=w-31)
    er_txt(l+3,254,"Fold over annotation prevalence",14,muted,TRUE)
    ts <- pretty(range(c(0,1,d$fold_slider,d$fold_additive),finite=TRUE),n=4)
    xx <- er_chart(p,l,r,279,423,d$fold_slider,d$fold_additive,ref=1,ticks=ts)
    er_txt(l+3,476,"Slider minus SuSiE 1.0 in fold units",14,muted,TRUE)
    er_chart(p,l,r,500,653,d$delta_fold,lo=d$delta_low,hi=d$delta_high)
    er_txt(l+3,703,"Measured observations per bin",14,muted,TRUE)
    for (i in 1:2) {
      count <- if(i==1) d$measured_slider else d$measured_additive
      col <- if(i==1) accent(p$m) else ink
      y <- 711+i*25
      points(l+8,y,pch=if(i==1)16 else 0,col=col,cex=.82)
      er_txt(xx,y,er_compact(count),12,col,align=.5,maxw=diff(xx)[1]-.5)
    }
  }
}

er_mpra <- function(p) {
  er_page(p,"Hit rates among distinct MPRA-tested variants",
          "Each assayed variant counts once per tissue, at its maximum PIP across eligible genes for each model. The two tier definitions overlap.",
          "Below each bin, labels give hits / assayed variants. Empty bins are unobserved. K562 and HepG2 are cell-line proxies for blood and liver.")
  er_legend(p)
  ymax <- max(c(0.01,p$profile$fraction),na.rm=TRUE)
  ticks <- pretty(c(0,100*ymax),n=4)
  for (j in seq_along(p$tracks)) {
    track <- p$tracks[j]
    d <- p$profile[p$profile$annotation==track,,drop=FALSE]
    l <- if(j%%2) 44 else 644
    r <- l+570
    y <- if(j<=2) 200 else 500
    er_box(l,y,r,y+32,"#EAF1F4")
    er_txt(l+10,y+16,er_name(track),17,ink,TRUE)
    er_txt(r-11,y+16,paste(unique(d$tissue),collapse=", "),15,muted,FALSE,1)
    series <- lapply(c("slider","additive"), function(m) {
      z <- d[d$model==m, ]
      z[match(1:7,z$bin),,drop=FALSE]
    })
    xx <- er_chart(p,l+10,r,y+56,y+189,100*series[[1]]$fraction,100*series[[2]]$fraction,
                   ticks=ticks,unit="%")
    for (i in 1:2) {
      z <- series[[i]]
      col <- if(i==1) accent(p$m) else ink
      label <- ifelse(is.finite(z$measured) & z$measured>0,paste0(z$hits,"/",z$measured),"-")
      points(l+15,y+214+i*22,pch=if(i==1)16 else 0,col=col,cex=.82)
      er_txt(xx,y+214+i*22,label,13,col,align=.5,maxw=74)
    }
  }
}

er_heat <- function(p) {
  er_page(p,"Tissue patterns in annotation support",
    "Each cell is a descriptive difference in percentage points. The first two columns use excess above local background. The third uses full posterior mass.",
    "The same color scale applies throughout this page. Blank estimates are shown as dashes. See tissue_effects.csv for denominators.")
  q <- c("slider_vs_additive_comparable","additional_vs_shared","paired_changed_lead")
  df <- p$effects[p$effects$question %in% q & p$effects$tissue %in% p$tissues &
                    p$effects$annotation %in% p$tracks, ]
  mx <- max(c(.00001,abs(df$display_estimate)),na.rm=TRUE)
  pal <- colorRampPalette(c("#9E401F","#F8F9F8",accent(p$m)))(201)
  inf <- length(p$tissues)
  dy <- min(26,552/inf)
  yy <- 216+(seq_len(inf)-.5)*dy
  er_txt(44,194,"Tissue",15,muted,TRUE)
  for (i in seq_along(yy)) er_txt(46,yy[i],p$tissues[i],min(14,dy*.82),ink,maxw=218)
  w <- 936/length(p$tracks)
  for (k in seq_along(p$tracks)) {
    left <- 279+w*(k-1)
    er_box(left,148,left+w-8,177,"#EAF1F4")
    er_txt(left+w/2-4,163,er_name(p$tracks[k]),16,ink,TRUE,.5,maxw=w-15)
    colw <- (w-8)/length(q)
    for (j in seq_along(q)) {
      xx <- left+(j-.5)*colw
      z <- df[df$annotation == p$tracks[k] & df$question == q[j], ]
      v <- z$display_estimate[match(p$tissues,z$tissue)]
      clr <- ifelse(is.finite(v),pal[101+round(100*v/mx)],"#F0F3F5")
      er_box(xx-colw/2+.55,yy-dy/2+.45,xx+colw/2-.55,yy+dy/2-.45,clr)
      er_txt(xx,194,c("All CSs","Extra - shared","Lead changed")[j],13,muted,TRUE,.5,maxw=colw-3)
      er_txt(xx,yy,er_num(v),min(13,dy*.76),ifelse(!is.finite(v),muted,ifelse(abs(v)>.61*mx,"white",ink)),align=.5,maxw=colw-3)
    }
  }
}
