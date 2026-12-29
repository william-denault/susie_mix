# Source the same palette and text helper as the single-causal-SNP report.
source("script/plot/functions/k1_purity.R")
bk_plan <- function() {
  make <- function(e,study=c("original","paired"),view="magnitude",pve="pooled",rule="dosage")
    data.frame(study,rule=ifelse(study=="original","native",rule),view,effect=e,pve)
  plan <- rbind(make("0.50"),make("0.00"),make("1.00"),make("all",view="all"),
                make(c("0.05","0.10","0.20","0.35","0.75"),"paired"),make("mixed"),
                make("0.50","paired",rule="native"))
  for (p in c("10","20","30","40")) plan <- rbind(plan,make("0.50",pve=p))
  for (e in c("-1.00","-0.50","0.50","1.00")) plan <- rbind(plan,make(e,view="signed"))
  plan <- rbind(plan,make("0.50","original",pve="5"))
  data.frame(page=seq_len(nrow(plan)),plan)
}

# Common y axis within each row, including CIs. Flag small coverage denominators.
bk_ticks <- function(d) {
  low <- min(c(90,d$coverage),na.rm=TRUE)
  step <- if(low>=90) 2 else if(low>=75) 5 else if(low>=50) 10 else 20
  lim <- range(0,d$gain_lo,d$gain_hi,na.rm=TRUE)
  inc <- c(.5,1,2,5,10,15,20,25,50,100)
  inc <- min(inc[inc>=diff(lim)/6])
  list(power=seq(0,100,20),coverage=seq(floor(low/step)*step,100,step),
       power_gain=seq(floor(lim[1]/inc)*inc,ceiling(lim[2]/inc)*inc,inc))
}

bk_panel <- function(x,y,w,h,d,metric,methods,ticks) {
  gain <- metric=="power_gain"
  X <- function(t) x+5+(w-10)*(t-.5)/.49
  Y <- function(t) y+h-4-(h-8)*(t-min(ticks))/diff(range(ticks))
  stopifnot(length(ticks)>=2L,all(is.na(d[[metric]]) |
             (d[[metric]]>=min(ticks)&d[[metric]]<=max(ticks))))
  segments(x,Y(ticks),x+w,Y(ticks),col=k1_grid)
  k1_text(x-5,Y(ticks),ticks,9,k1_muted,adj=1)
  if(metric!="power") {
    a <- if(gain) 0 else 95
    segments(x,Y(a),x+w,Y(a),col=k1_muted,lty=2,lwd=1.1)
  }
  cuts <- bk_cuts/100
  segments(X(cuts),y+h+1,X(cuts),y+h+4,col=k1_muted)
  if(gain) k1_text(X(cuts),y+h+14,sub("^0","",sprintf("%.2f",cuts)),8.5,k1_muted,adj=.5)
  for(i in seq_along(methods)) {
    m <- methods[i]
    s <- d[d$method==m,]
    s <- s[order(s$cut),]
    stopifnot(identical(s$cut,cuts))
    color <- k1_cols[m]
    xx <- X(cuts)
    if(gain) {
      xx <- xx+(i-(length(methods)+1)/2)*4.2
      segments(xx,Y(s$gain_lo),xx,Y(s$gain_hi),col=color,lwd=1.15)
      for (a in list(s$gain_lo,s$gain_hi)) segments(xx-1.6,Y(a),xx+1.6,Y(a),col=color)
    }
    yy <- Y(s[[metric]])
    lines(xx,yy,col=color,lwd=1.7,lty=if(m=="uniform") "42" else 1)
    points(xx,yy,col=color,pch=k1_marks[m],cex=if(m %in% c("mix_old","mix_snp")) 1 else .82)
    if(metric=="coverage") {
      a <- s$sets<30 & s$sets>0
      points(xx[a],yy[a],col=color,pch=1,cex=1.53)
    }
  }
}

bk_page <- function(z,spec,total) {
  original <- spec$study=="original"
  methods <- if(original) c("mix_old","additive","uniform") else c("mix_snp","additive","uniform","npmle")
  sliders <- intersect(methods,c("uniform","npmle"))
  use <- z$study==spec$study & z$rule==spec$rule & z$view==spec$view &
         z$effect==spec$effect & z$pve==spec$pve & z$method %in% methods
  d <- z[use,]
  limits <- bk_ticks(d[d$method %in% sliders,])
  limits$coverage <- bk_ticks(d)$coverage
  ks <- intersect(c("1","2","3","4","pooled"),d$k)
  stopifnot(length(ks)>=4L)
  label <- if(spec$view=="all") "All simulated effects" else if(spec$effect=="mixed")
    "Mixed magnitudes" else if(spec$view=="signed")
    paste0("Common signed \u03b4 = ",k1_signed(as.numeric(spec$effect))) else
    if(spec$effect=="0.00") "Additive effects  (\u03b4 = 0)" else paste0("|\u03b4| = ",spec$effect,"   /   All sign combinations")
  par(mar=rep(0,4),family="Arial",lend="butt",xaxs="i",yaxs="i",xpd=NA)
  plot.new()
  plot.window(c(0,1110),c(770,0))
  head <- if(original) "ORIGINAL SIMULATION" else "PAIRED SIMULATION"
  k1_text(32,23,paste(head,"   /   500 DONORS    /   95% CREDIBLE SETS"),10,k1_cols["npmle"],TRUE)
  k1_text(1077,23,sprintf("%02d    /    %02d",spec$page,total),10,k1_muted,TRUE,1)
  k1_text(32,51,paste("Fine-mapping by causal count     /    ",label),20,k1_ink,TRUE)
  p <- if(spec$pve=="pooled") "PVE pooled across 10%, 20%, 30% and 40%" else paste0("PVE = ",spec$pve,"%")
  rule <- if(original) "Saved model-specific purity" else if(spec$rule=="native")
    "Fitted Slider coding, dosage for MIX" else "Common dosage LD"
  k1_text(32,77,paste(p,rule,sep="     |     "),11,k1_muted)
  leg <- c("additive",sliders,methods[1])
  for(i in seq_along(leg)) {
    m <- leg[i]
    xx <- if(original) c(615,755,915)[i] else c(525,640,778,918)[i]
    segments(xx,77,xx+22,77,col=k1_cols[m],lwd=2,lty=if(m=="uniform") "42" else 1)
    points(xx+11,77,col=k1_cols[m],pch=k1_marks[m])
    k1_text(xx+27,77,k1_labels[m],10)
  }
  span <- 1050/length(ks)
  w <- span-33
  for(i in seq_along(ks)) {
    v <- d[d$k==ks[i],]
    x <- 59+(i-1)*span
    pool <- ks[i]=="pooled"
    rect(x-7,96,x+w+7,137,col=if(pool) "#D8EEE9" else "#EBF2F6",border=NA)
    k1_text(x+w/2,108,if(pool) "Pooled" else paste("K =",ks[i]),12,k1_ink,TRUE,.5)
    k1_text(x+w/2,125,paste(format(unique(v$causal),big.mark=","),"causal SNP occurrences"),9,k1_muted,adj=.5)
    bk_panel(x,177,w,112,v,"power",methods,limits$power)
    bk_panel(x,343,w,112,v,"coverage",methods,limits$coverage)
    bk_panel(x,515,w,120,v[v$method %in% sliders,],"power_gain",sliders,limits$power_gain)
  }
  k1_text(32,157,"a    Fine-mapping power (%)",12,k1_ink,TRUE)
  k1_text(1077,157,"K is the number of causal SNPs per phenotype",9.5,k1_muted,adj=1)
  k1_text(32,323,"b    Coverage of retained credible sets (%)",12,k1_ink,TRUE)
  k1_text(1077,323,"Dashed reference at 95%    /    Rings indicate fewer than 30 sets",9.5,k1_muted,adj=1)
  k1_text(32,492,"c    Paired power gain over SuSiE 1.0 (percentage points)",12,k1_ink,TRUE)
  k1_text(1077,492,"Pointwise 95% Monte Carlo intervals",9.5,k1_muted,adj=1)
  k1_text(555,670,"Minimum absolute within-set correlation required for retention",11,k1_ink,TRUE,.5)
  segments(32,685,1078,685,col=k1_grid)
  k1_text(32,701,"Power counts each recovered causal SNP once per phenotype, divided by all causal SNPs. Coverage counts retained sets containing a causal SNP, divided by all retained sets.",10,k1_muted)
  k1_text(32,718,"Pooled estimates sum counts before division. A set must exceed the threshold. Missing coverage means no retained sets. Compare methods within each simulation.",10,k1_muted)
  k1_text(32,735,if(original) "Original MIX selects coding columns first. Large SuSiE and MIX sets use saved purity from a sample of 100 columns. Some cells have fewer than 400 phenotypes."
     else "SNP-first MIX sums coding probabilities within a component before set construction. Both Slider priors and SuSiE 1.0 use the same simulated phenotypes.",10,k1_muted)
  note <- if(spec$view=="all") "This includes the full design for the indicated PVE levels. The two experiments have different effect grids and frequencies."
    else if(spec$effect=="mixed") if(original) "Original mixed magnitudes include configurations with additive effects. Only K = 2, 3 and 4 contribute."
      else "Each causal SNP has a distinct magnitude drawn from 0.05, 0.10, 0.20, 0.35 and 0.50. Only K = 2, 3 and 4 contribute."
    else if(spec$view=="signed") "All causal SNPs in a phenotype have the indicated signed delta. In the paired experiment this selects fewer phenotypes as K increases."
    else if(spec$pve=="5") "This archived 5% PVE condition is separate from the four manuscript PVE levels."
    else if(spec$effect=="0.00") "Every simulated causal SNP is additive. Total genetic variance is held fixed at each PVE as K changes."
    else if(original) "Each allocation of the two signs is a separate configuration. Larger K contributes more configurations to the pooled estimates."
    else "The magnitude is fixed. Causal SNPs in one phenotype can have different signs. At each PVE there are 400 phenotypes per K."
  k1_text(32,752,note,10,k1_muted)
}
bk_pdf <- function(z,file) {
  plan <- bk_plan()
  cairo_pdf(file,width=1110/72,height=770/72,pointsize=10,onefile=TRUE)
  on.exit(dev.off())
  for(i in seq_len(nrow(plan))) bk_page(z,plan[i,],nrow(plan))
  plan
}
