# K=1 purity plots. Coordinates are in points from the top left of the PDF.
# Inputs are the long-form estimates made by script/analysis/credible_sets/k1_purity.R.
k1_labels <- c(additive="SuSiE 1.0",uniform="Slider uniform",npmle="Slider NPMLE",
               mix_snp="MIX SNP-first",mix_old="MIX coding-first",
               mix_coding_first_dosage="MIX coding-first, dosage LD")
k1_cols <- c(additive="#2E5A9B",uniform="#873E90",npmle="#00776B",
             mix_snp="#C05216",mix_old="#925735",mix_coding_first_dosage="#925735")
k1_marks <- c(additive=16,uniform=15,npmle=17,mix_snp=18,mix_old=18)
k1_ink <- "#132E45"
k1_muted <- "#455F78"
k1_grid <- "#D6E1E6"
k1_text <- function(x,y,s,pt=10,color=k1_ink,bold=FALSE,adj=0)
  text(x,y,s,adj=c(adj,.5),cex=pt/10,col=color,font=if (bold) 2 else 1)
k1_signed <- function(x) ifelse(x==0,"0",sprintf("%+.2f",x))

# Actual numeric x distances. The last two intervals are 0.05 and 0.04.
k1_panel <- function(x0,y0,w,h,z,metric,methods,show_x) {
  gain <- metric=="power_gain"
  if (gain) {
    # Separate ranges for gains so that changes near zero remain legible.
    r <- range(0,z$gain_lo,z$gain_hi)
    step <- if (diff(r)<=10) 2 else if (diff(r)<=28) 5 else if (diff(r)<=52) 10 else 20
    ticks <- seq(floor(r[1]/step)*step,ceiling(r[2]/step)*step,step)
    if(length(ticks)<3) ticks <- c(min(ticks)-step,ticks,max(ticks)+step)
  } else {
    ticks <- if(metric=="power") seq(0,100,20) else seq(90,100,2)
  }
  X <- function(t) x0+4+(w-8)*(t-.5)/.49
  Y <- function(v) y0+h-3-(h-6)*(v-min(ticks))/diff(range(ticks))
  stopifnot(all(z[[metric]]>=min(ticks)),all(z[[metric]]<=max(ticks)))
  segments(x0,Y(ticks),x0+w,Y(ticks),col=k1_grid)
  k1_text(x0-6,Y(ticks),ticks,9,k1_muted,adj=1)
  if(metric!="power") {
    ref <- if(gain) 0 else 95
    segments(x0,Y(ref),x0+w,Y(ref),col=k1_muted,lty=2,lwd=1.15)
  }
  cuts <- sort(unique(z$cut))
  segments(X(cuts),y0+h+1,X(cuts),y0+h+4,col=k1_muted)
  if (show_x) k1_text(X(cuts),y0+h+14,c(".50",".60",".70",".80",".90",".95",".99"),8.5,k1_muted,adj=.5)
  for (j in seq_along(methods)) {
    name <- methods[j]
    d <- z[z$method==name,]
    d <- d[order(d$cut),]
    stopifnot(nrow(d)==7,identical(d$cut,cuts))
    color <- k1_cols[name]
    x <- X(d$cut)
    if(gain) {
      x <- x+(j-(length(methods)+1)/2)*4
      segments(x,Y(d$gain_lo),x,Y(d$gain_hi),lwd=1.1,col=color)
      for (a in list(d$gain_lo,d$gain_hi)) segments(x-1.7,Y(a),x+1.7,Y(a),col=color)
    }
    y <- Y(d[[metric]])
    lines(x,y,col=color,lwd=if(gain) 1.8 else 1.55,lty=if (name=="uniform" & length(methods)>1) "42" else 1)
    points(x,y,col=color,pch=k1_marks[name],cex=if (name %in% c("mix_snp","mix_old")) 1.03 else .83)
    if(metric=="coverage" && any(d$sets<30)) {
      b <- d$sets<30
      points(x[b],y[b],pch=1,col=color,cex=1.5)
    }
  }
}

k1_page <- function(z,study,rule,pve,deltas,page,total) {
  original <- study=="original"
  methods <- if (original) c("mix_old","additive","uniform") else c("mix_snp","additive","uniform","npmle")
  sliders <- intersect(methods,c("uniform","npmle"))
  p <- z[z$study==study & z$rule==rule & z$pve==pve & z$view=="signed" &
           z$delta %in% deltas & z$method %in% methods,]
  stopifnot(length(deltas)==5,nrow(p)==5*7*length(methods))
  par(mar=rep(0,4),family="Arial",lend="butt",xaxs="i",yaxs="i",xpd=NA)
  plot.new()
  plot.window(c(0,1110),c(770,0))
  heading <- if (original) "ORIGINAL SIMULATION" else "PAIRED SIMULATION"
  pve_label <- if (pve=="pooled") "PVE pooled across 10%, 20%, 30% and 40%" else paste0("PVE = ",pve,"%")
  ld <- if(original) "Saved purity in each model's coding" else if(rule=="dosage")
    "Shared dosage LD for all four methods" else "Slider LD by fitted coding, MIX by dosage"
  k1_text(32,24,paste(heading,"   /   ONE CAUSAL SNP    /   500 DONORS"),10,k1_cols["npmle"],TRUE)
  k1_text(1077,24,sprintf("%02d    /    %02d",page,total),10,k1_muted,TRUE,1)
  k1_text(32,52,"Power and coverage across credible-set purity thresholds",21,k1_ink,TRUE)
  k1_text(32,79,paste(pve_label,ld,sep="     |     "),11,k1_muted)
  legend_methods <- c("additive",sliders,methods[1])
  x <- if (original) c(616,754,912) else c(526,642,784,934)
  for(i in seq_along(x)) {
    name <- legend_methods[i]
    color <- k1_cols[name]
    segments(x[i],79,x[i]+22,79,col=color,lwd=2,lty=if(name=="uniform") "42" else 1)
    points(x[i]+11,79,col=color,pch=k1_marks[name])
    k1_text(x[i]+28,79,k1_labels[name],10)
  }
  x <- 59+seq(0,4)*210
  w <- 177
  for(j in seq_along(deltas)) {
    d <- p[p$delta==deltas[j],]
    rect(x[j]-6,100,x[j]+w+6,132,col=if(deltas[j]==0) "#DFEFEC" else "#EEF3F6",border=NA)
    k1_text(x[j]+w/2,116,paste0("\u03b4 = ",k1_signed(deltas[j]),"    (n = ",unique(d$replicates),")"),11,k1_ink,TRUE,.5)
    k1_panel(x[j],175,w,115,d,"power",methods,FALSE)
    k1_panel(x[j],342,w,115,d,"coverage",methods,FALSE)
    k1_panel(x[j],516,w,120,d[d$method %in% sliders,],"power_gain",sliders,TRUE)
  }
  k1_text(32,154,"a    Fine-mapping power (%)",12,k1_ink,TRUE)
  k1_text(32,321,"b    Coverage of retained 95% credible sets (%)",12,k1_ink,TRUE)
  k1_text(1077,321,"Dashed reference at 95%",9.5,k1_muted,adj=1)
  k1_text(32,492,"c    Paired power gain over SuSiE 1.0 (percentage points)",12,k1_ink,TRUE)
  k1_text(1077,492,"Pointwise 95% intervals    /    Vertical scales vary by column",9.5,k1_muted,adj=1)
  k1_text(555,671,"Minimum absolute within-set correlation required for retention",11,k1_ink,TRUE,.5)
  segments(32,687,1078,687,col=k1_grid)
  k1_text(32,703,"Power counts phenotypes with the causal SNP in at least one retained set, divided by all phenotypes. Coverage divides sets containing the causal SNP by all retained sets.",10,k1_muted)
  k1_text(32,720,"Sets must exceed the threshold. A ring around a coverage point flags fewer than 30 retained sets. Gain intervals account for repeated use of seeds across PVE levels.",10,k1_muted)
  k1_text(32,737,if (original)
    "Slider uses a uniform prior on 17 grid points. MIX selects coding columns first. SuSiE and MIX used a sample of 100 columns to measure purity in larger sets." else
    "MIX sums coding probabilities within each component before constructing sets. Nonzero signs use different draws. Comparisons between methods are paired within each sign.",10,k1_muted)
  k1_text(32,754,if (pve=="5") "The original manuscript excluded this 5% PVE condition. It is included here as a sensitivity analysis." else
    "PVE is the proportion of variance explained. Negative and positive values of \u03b4 indicate recessive-like and dominant-like effects, respectively, relative to the counted allele.",10,k1_muted)
}

k1_pdf <- function(z,file) {
  common <- c(-1,-.50,0,.50,1)
  # Shared sign grid first. Extra columns use zero as a reference.
  pages <- function(p) list(
    list("original","native",p,common),
    list("paired","dosage",p,common),
    list("paired","dosage",p,c(-.10,-.05,0,.05,.10)),
    list("paired","dosage",p,c(-.35,-.20,0,.20,.35)),
    list("paired","dosage",p,c(-.75,-.50,0,.50,.75)))
  plan <- c(pages("pooled"),list(list("paired","native","pooled",common)),
            do.call(c,lapply(c("10","20","30","40"),pages)),list(list("original","native","5",common)))
  cairo_pdf(file,width=1110/72,height=770/72,pointsize=10,onefile=TRUE)
  on.exit(dev.off())
  for(j in seq_along(plan)) do.call(k1_page,c(list(z),plan[[j]],list(j,length(plan))))
  invisible(plan)
}
