#!/usr/bin/env Rscript
# Run in susie_mix with base R and Cairo. Optional arguments are the folder of
# review CSVs and output directory, in that order. Only reads aggregate data.
# Rscript --vanilla --encoding=UTF-8 script/figure_manuscript/20_mix18_followup.R
#
# Input provenance: script/analysis/susie_mix/mix18_review.R, reports 65958473
# and 65958480. MIX is iteration 18, collapsed by SNP within each effect.
# These are observed credible-set counts. The test of delta uses CS lfsr.
review_dir <- "summary/analysis/mix18_65958480_v3"
figure_dir <- "output/figure_manuscript/figures"
model_cols <- c(additive="#3B639D", mix="#825782", npmle="#046B75", unimodal="#B44617")
model_text <- c(additive="SuSiE 1.0", mix="Collapsed MIX",
                npmle="Slider NPMLE", unimodal="Slider unimodal")
model_shapes <- c(additive=16, mix=15, npmle=17, unimodal=18)
ink <- "#132C3D"
muted <- "#476171"
rule <- "#D8E3E8"
masks <- c("all","no_segdup")
tracks <- c("dnase_cluster_pooled","phastcons_100way_element")

# Figure dimensions are in points. The three pages are 7.2 inches wide.
nfmt <- function(n) formatC(n,format="f",digits=0,big.mark=",")
lab <- function(x,y,label,size=7.7,col=ink,adj=.5,bold=FALSE)
  text(x,y,label,adj=c(adj,.5),cex=size/10,font=if(bold) 2 else 1,col=col)
title_at <- function(x,y,letter,title) {
  lab(x,y,letter,11,adj=0,bold=TRUE)
  lab(x+15,y,title,9.5,adj=0,bold=TRUE)
}
key <- function(x,y,label,colour,pch) {
  points(x,y,col=colour,pch=pch,cex=.92,lwd=1.2)
  lab(x+7,y,label,7.8,colour,adj=0)
}
scale_x <- function(from,to,limits)
  function(value) from+(value-limits[1])/diff(limits)*(to-from)
x_grid <- function(x,ticks,y0,y1,labels=ticks) {
  segments(x(ticks),y0,x(ticks),y1,col=ifelse(ticks==0,"#96ACB7",rule),lwd=.8)
  lab(x(ticks),y1+8,labels,7.3,muted)
}
page <- function(file,height,draw) {
  cairo_pdf(file,width=7.2,height=height/72,pointsize=10,family="sans",bg="white")
  on.exit(dev.off())
  par(mar=rep(0,4),family="sans",fg=ink,xaxs="i",yaxs="i",xpd=NA,lend=1)
  plot.new()
  plot.window(c(0,518.4),c(height,0))
  draw()
}

# The upper panels use a strict minimum-purity cutoff. The lower panels use
# unmasked CSs. Pairing was done before any duplication exclusions.
plot_mix18_comparison <- function(rd) {
  counts <- rd("counts")
  status <- subset(rd("origin"),reference=="mix")
  coding <- subset(rd("coding"),scope=="all")
  matches <- rd("matches")
  models <- names(model_cols)
  priors <- c("npmle","unimodal")
  at_half <- subset(counts,cutoff==.5 & rule=="original")
  stopifnot(sum(status$regions)==398256,all(colSums(status[models])==
            at_half$sets[match(models,at_half$model)]))
  for (v in priors) {
    part <- subset(coding,method==v & band!="called")
    stopifnot(sum(part$n)==matches$matched[matches$method==v],
      sum(part$majority[part$band!="other"])==coding$majority[coding$band=="called" & coding$method==v])
  }
  title_at(4,9,"a","High-purity credible sets")
  title_at(269,9,"b","Change relative to SuSiE 1.0")
  x <- scale_x(76,219,c(0,27000))
  x_grid(x,0:3*8000,39,146,c("0","8,000","16,000","24,000"))
  rect(76,23,84,29,col=ink,border=NA)
  rect(147,23,155,29,col="white",border=ink)
  lab(c(88,159),26,c("Original","Masked"),7.8,adj=0)
  ys <- seq(52,133,length.out=4)
  lab(70,ys,model_text,7.6,adj=1)
  for (i in 1:2) {
    part <- subset(counts,cutoff==.5 & rule==c("original","any_member")[i])
    n <- part$sets[match(models,part$model)]
    y <- ys+c(-5,5)[i]
    rect(x(0),y-3.5,x(n),y+3.5,col=if(i==1) model_cols else "white",
         border=model_cols,lwd=1)
    lab(x(n)+4,y,nfmt(n),7.3,adj=0)
  }
  lab(148,168,"CS count at purity > 0.50",8.1)
  # Cutoffs are discrete analysis settings. Connect adjacent settings in order.
  xx <- seq(296,505,length.out=7)
  fy <- function(p) 146-106*(p+3)/20
  ticks <- c(0,5,10,15)
  segments(288,fy(ticks),510,fy(ticks),col=c("#96ACB7",rep(rule,3)),lwd=.8)
  lab(284,fy(ticks),paste0(ticks,"%"),7.3,muted,adj=1)
  key(302,26,model_text["npmle"],model_cols["npmle"],16)
  key(397,26,model_text["mix"],model_cols["mix"],15)
  for (v in c("npmle","mix")) for (i in 1:2) {
    part <- subset(counts,model==v & rule==c("original","any_member")[i])
    part <- part[order(part$cutoff),]
    stopifnot(nrow(part)==7,all(abs(part$gain_pct-100*(part$sets/part$additive-1))<1e-8))
    yy <- fy(part$gain_pct)
    at <- xx+c(-2,2)[i]
    lines(at,yy,col=model_cols[v],lty=c(1,2)[i],lwd=1.05)
    points(at,yy,pch=(if(v=="npmle") 21 else 22),col=model_cols[v],
           bg=if(i==1) model_cols[v] else "white",cex=.76,lwd=1.05)
  }
  lab(xx,154,sprintf("%.2f",part$cutoff),7.3,muted)
  lab(399,168,"Minimum purity cutoff",8.1)

  # A shared key for both Slider priors in panels c and d.
  segments(4,181,514,181,col=rule)
  key(165,194,"Slider NPMLE",model_cols["npmle"],15)
  key(275,194,"Slider unimodal",model_cols["unimodal"],15)
  title_at(4,213,"c","Net CS difference from MIX")
  title_at(269,213,"d","MIX coding by Slider estimate")
  lab(4,229,"MIX sets per gene and tissue",7.7,muted,adj=0)
  lab(269,229,"Slider CS group",7.7,muted,adj=0)
  lab(514,229,"MIX majority / pairs",7.7,muted,adj=1)
  status <- status[match(c("Low only","None","High"),status$group),]
  groups <- c("Low purity only","None","≥1 high-purity CS")
  yg <- c(252,285,318)
  yb <- c(248,280,303,326)
  x <- scale_x(76,216,c(0,2000))
  z <- scale_x(336,441,c(0,100))
  x_grid(x,0:2*1000,236,339,c("0","1,000","2,000"))
  x_grid(z,0:2*50,236,339)
  lab(70,yg,groups,7.4,adj=1)
  lab(330,yb,c("lfsr ≥ 0.05","|δ| ≤ 0.25","0.25 < |δ| ≤ 0.50","|δ| > 0.50"),7.5,adj=1)
  lab(269,264,"lfsr < 0.05",7.3,muted,adj=0,bold=TRUE)
  segments(315,264,514,264,col=rule,lwd=.8)
  for (i in 1:2) {
    v <- priors[i]
    y <- yg+c(-5,5)[i]
    net <- status[[v]]-status$mix
    rect(x(0),y-3.5,x(net),y+3.5,col=model_cols[v],border=NA)
    lab(x(net)+4,y,paste0("+",nfmt(net)),7.4,model_cols[v],adj=0)
    part <- subset(coding,method==v)
    part <- part[match(c("other","small","intermediate","large"),part$band),]
    y <- yb+c(-5,5)[i]
    rect(z(0),y-3.5,z(100*part$majority/part$n),y+3.5,col=model_cols[v],border=NA)
    lab(514,y,paste0(nfmt(part$majority)," / ",nfmt(part$n)),7.4,model_cols[v],adj=1)
  }
  lab(146,361,"Slider minus MIX (CSs)",8.1)
  lab(389,361,"Majority non-additive MIX mass (%)",8.1)
}

# Coefficients, confidence limits and counts all come from the review tables.
# Count is the number of sets for a,b and the number of matched pairs for c.
forest_data <- function(rd) {
  standard <- function(row,track,mask,n,b,lo,hi)
    data.frame(row,track,mask,n,b,lo,hi,stringsAsFactors=FALSE)
  groups <- c("slider","called","other","slider_unmatched","mix_unmatched",
              "precursor","precursor_no_mix_no_call")
  a <- subset(rd("enrichment"),method=="npmle" & subset %in% groups)
  b <- subset(rd("called_difference"),method=="npmle")
  c1 <- subset(rd("matched_enrichment"),method=="npmle" & stratum=="all")
  c2 <- subset(rd("precursor_pairs"),method=="npmle" & annotation %in% tracks)
  z <- rbind(
    with(a,standard(match(subset,groups),annotation,mask,sets,estimate,lower,upper)),
    with(b,standard(match(adjustment,c("unadjusted","tissue","size"))+7L,
                    annotation,mask,n,estimate,lower,upper)),
    with(c1,standard(11,track,mask,sets,estimate_pp,low_pp,high_pp)),
    with(c2,standard(12,annotation,mask,sets,estimate_pp,low95_pp,high95_pp)))
  stopifnot(nrow(z)==48L,!anyNA(z),all(z$lo<=z$b & z$hi>=z$b),
            !anyDuplicated(z[c("row","track","mask")]),
            all(abs(a$estimate-100*(a$posterior-a$local))<1e-6))
  z
}

plot_mix18_enrichment <- function(rd) {
  z <- forest_data(rd)
  colours <- c("#046B75","#B44617")
  key(98,9,"Original",colours[1],16)
  key(173,9,"Segmental duplications excluded",colours[2],0)
  lab(514,9,"Pointwise 95% CI",7.8,muted,adj=1)
  draw <- function(tag,title,y0,rows,labels,tick1,tick2) {
    title_at(4,y0,tag,title)
    ys <- y0+34+23*seq_along(rows)-23
    top <- ys[1]-11
    bottom <- tail(ys,1)+11
    lab(4,ys,labels,7.9,adj=0)
    lab(161,y0+15,if(tag=="c")"Pairs" else "CSs",7.8,muted,adj=1,bold=TRUE)
    for(k in seq_along(tracks)) {
      bounds <- if(k==1)c(181,332) else c(359,510)
      ticks <- if(k==1)tick1 else tick2
      x <- scale_x(bounds[1],bounds[2],range(ticks))
      lab(mean(bounds),y0+15,c("DNase hypersensitivity","100-way phastCons")[k],8.1,bold=TRUE)
      x_grid(x,ticks,top,bottom)
      for(i in 1:2) {
        p <- z[z$track==tracks[k] & z$mask==masks[i],]
        p <- p[match(rows,p$row),]
        stopifnot(all(p$lo>=min(ticks) & p$hi<=max(ticks)))
        y <- ys+c(-4.6,4.6)[i]
        col <- colours[i]
        if(k==1) {
          lab(161,y,nfmt(p$n),7.6,col,adj=1)
        } else {
          den <- z[z$track==tracks[1] & z$mask==masks[i],]
          stopifnot(all(p$n==den$n[match(rows,den$row)]))
        }
        segments(x(p$lo),y,x(p$hi),y,col=col,lwd=1.25)
        for (edge in list(p$lo,p$hi))
          segments(x(edge),y-2,x(edge),y+2,col=col,lwd=.95)
        points(x(p$b),y,pch=c(21,22)[i],col=col,bg=if(i==1)col else "white",
               cex=.86,lwd=1.15)
      }
    }
  }
  draw("a","Posterior mass above the local background",29,1:7,
       c("All Slider sets","Slider, δ lfsr < 0.05","Slider, δ lfsr ≥ 0.05",
         "Slider without MIX match","MIX without Slider match",
         "Low-purity additive overlap","     No MIX match, δ lfsr ≥ 0.05"),
       c(-4,0,4,8,12,16,20,24),c(-2,0,2,4,6,8))
  draw("b","Difference in enrichment for Slider CSs with δ lfsr < 0.05 versus δ lfsr ≥ 0.05",242,8:10,
       c("Unadjusted","Within tissue","Within tissue and CS size"),
       c(-4,0,4,8,12,16),c(-4,-2,0,2,4,6))
  draw("c","Difference in posterior mass between paired signals",363,11:12,
       c("Slider δ calls minus MIX","Slider minus low-purity SuSiE"),
       c(-.5,0,.5,1,1.5),c(-.3,-.2,-.1,0,.1,.2))
  lab(345,459,"Difference in percentage points",8.1)
}

# The fixed analysis uses the same additive anchor and GWAS component.
# The broader analysis allows each model to contribute all eligible sets.
plot_mix18_coloc <- function(rd) {
  fixed <- rd("fixed_coloc")
  wider <- rd("screen_detail")
  models <- names(model_cols)
  traits <- c("ad","crohn","platelet_count","all")
  trait_names <- c("Alzheimer's disease","Crohn's disease","Platelet count","All three traits")
  stopifnot(nrow(fixed)==8L,nrow(wider)==32L,
            !anyDuplicated(wider[c("model","mask","trait")]),
            !anyDuplicated(fixed[c("mask","trait")]),
            all(abs(wider$rate-wider$supported/wider$assessable)<1e-10))
  for(i in seq_along(models))
    key(c(57,152,263,374)[i],10,model_text[i],model_cols[i],model_shapes[i])

  panel <- function(left,y0,tag,common,mask) {
    title_at(left,y0,tag,if(common)"Matched components" else "Each model's own sets")
    subtitle <- if(mask=="all") "Original H4" else if(common)
      "All four CSs clean, H4 recomputed" else "Clean CSs only, original H4"
    lab(left,y0+14,subtitle,7.9,muted,adj=0)
    x <- scale_x(left+81,left+185,c(0,5))
    y <- y0+43+46*(0:3)
    x_grid(x,0:5,y[1]-19,y[4]+19)
    lab(left+247,y0+14,"Hits / assessable",7.5,muted,adj=1)
    lab(left,y,trait_names,7.9,adj=0)
    segments(left,y[-4]+23,left+248,y[-4]+23,col=rule,lwd=.65)
    for(j in 1:4) {
      if(common) {
        p <- fixed[fixed$trait==traits[j] & fixed$mask==mask,]
        nhit <- as.numeric(unlist(p[models]))
        n <- rep(p$n,4)
      } else {
        p <- wider[wider$trait==traits[j] & wider$mask==mask,]
        p <- p[match(models,p$model),]
        nhit <- p$supported
        n <- p$assessable
      }
      stopifnot(all(nhit>=0 & 100*nhit/n<=5))
      yy <- y[j]+c(-15,-5,5,15)
      xx <- x(100*nhit/n)
      segments(x(0),yy,xx,yy,col=adjustcolor(model_cols,alpha.f=.35),lwd=1)
      points(xx,yy,col=model_cols,pch=model_shapes,cex=c(.95,.88,.91,1.06))
      lab(left+247,yy,paste0(nfmt(nhit)," / ",nfmt(n)),7.7,model_cols,adj=1)
    }
    lab(left+133,y0+222,"H4 ≥ 0.80 among assessable pairs (%)",8.1)
  }
  panel(4,30,"a",TRUE,"all")
  panel(266,30,"b",FALSE,"all")
  segments(c(4,342),269,c(176,514),269,col=rule)
  lab(259,269,"Segmental duplications excluded",8.2,muted,bold=TRUE)
  panel(4,287,"c",TRUE,"no_segdup")
  panel(266,287,"d",FALSE,"no_segdup")
}

render_mix18 <- function(input=review_dir,output=figure_dir) {
  stopifnot(capabilities("cairo"))
  rd <- function(name) read.csv(file.path(input,paste0(name,".csv")),stringsAsFactors=FALSE)
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  render <- function(name,height,fun) {
    file <- file.path(output,paste0("mix18_",name,".pdf"))
    page(file,height,function() fun(rd))
    message("Wrote ",file)
  }
  render("comparison",370,plot_mix18_comparison)
  render("enrichment",468,plot_mix18_enrichment)
  render("coloc",519,plot_mix18_coloc)
}
if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  stopifnot(length(args)<=2L)
  do.call(render_mix18,as.list(args))
}
